"""Strict out-of-sample benchmark orchestrator (`LOCO`, `REPEATED_CV`, `HOLDOUT`) for `tme_response`.

In-sample (`train == test`) evaluation is banned at both type and runtime boundaries:
every classifier in `classifiers` is fitted exclusively on training cohorts/folds via `clf.fit(train)`
and evaluated exclusively on disjoint held-out cohorts/folds via `clf.predict(test, artifact)`.
"""

from __future__ import annotations

from pathlib import Path
from typing import Final, Mapping, Sequence, assert_never
import numpy as np
import numpy.typing as npt
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedGroupKFold  # type: ignore[import-untyped]

from ..classifiers.protocol import (
    BiomarkerClassifier,
    FittedClassifierArtifact,
    filter_cohort_to_modality_coverage,
)
from ..classifiers.published import build_comparator_classifiers
from ..classifiers.registry import collect_required_genes
from ..data.adapter import load_multi_omic_cohort
from ..data.filters import (
    StratumFilterConfig,
    concat_cohorts_with_prefix,
    slice_cohorts_by_strata,
)
from ..schemas import (
    CohortBenchmarkResult,
    MultiOmicCohort,
    PredictionResult,
    extract_canonical_patient_keys,
    extract_sample_to_patient_map,
    slice_cohort_to_samples,
)
from ..types import EvaluationMode
from ..visualization.display_labels import with_display_labels
from .metrics import evaluate_prediction, evaluate_repeated_cv_predictions
from .pooling import (
    pool_calibrated_oof_predictions,
    summarize_cross_cohort_metrics,
)
from .predictability import compute_cohort_predictability

DEFAULT_IATLAS_COHORTS: Final[tuple[str, ...]] = (
    "Hugo-iAtlas",
    "Riaz-iAtlas",
    "Liu-iAtlas",
    "Gide-iAtlas",
    "Rosenberg-iAtlas",
    "McDermott-iAtlas",
    "Padron-iAtlas",
    "Anders-iAtlas",
    "Choueiri-iAtlas",
)


class CombinedPoolSpec(BaseModel):
    """Immutable specification of a multi-cohort clinical pool."""
    model_config = ConfigDict(frozen=True)

    pool_id: str
    cancer_type: str
    member_cohort_ids: tuple[str, ...]


DEFAULT_IATLAS_COMBINED_POOLS: Final[tuple[CombinedPoolSpec, ...]] = (
    CombinedPoolSpec(
        pool_id="Melanoma-Combined",
        cancer_type="Melanoma",
        member_cohort_ids=("Hugo-iAtlas", "Riaz-iAtlas", "Liu-iAtlas", "Gide-iAtlas"),
    ),
    CombinedPoolSpec(
        pool_id="RenalCell-Combined",
        cancer_type="Renal Cell Carcinoma",
        member_cohort_ids=("McDermott-iAtlas", "Choueiri-iAtlas"),
    ),
    CombinedPoolSpec(
        pool_id="PanCancer-Combined",
        cancer_type="Pan-Cancer",
        member_cohort_ids=DEFAULT_IATLAS_COHORTS,
    ),
)


class BenchmarkConfig(BaseModel):
    """Immutable configuration for strict out-of-sample benchmark execution."""
    model_config = ConfigDict(frozen=True)

    mode: EvaluationMode = EvaluationMode.LOCO
    n_bootstrap: int = 1000
    cv_folds: int = 5
    cv_repeats: int = 5
    seed: int = 42
    enable_combined_pools: bool = True
    combined_pools: tuple[CombinedPoolSpec, ...] = DEFAULT_IATLAS_COMBINED_POOLS
    common_sample_intersection: bool = False


class StratumBenchmarkOutput(BaseModel):
    """Benchmark results and out-of-fold predictions for a single clinical stratum."""
    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    results: tuple[CohortBenchmarkResult, ...]
    out_of_fold_predictions: Mapping[str, tuple[PredictionResult, ...]]


class BenchmarkSuiteOutput(BaseModel):
    """Complete multi-stratum benchmark tables, meta-analysis summary, and out-of-fold predictions."""
    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    metrics_df: pl.DataFrame
    meta_summary_df: Maybe[pl.DataFrame] = Nothing
    predictability_df: Maybe[pl.DataFrame] = Nothing
    out_of_fold_predictions: Mapping[str, Mapping[str, tuple[PredictionResult, ...]]] = {}


def _canonical_sample_keys(cohort: MultiOmicCohort) -> set[str]:
    """Build globally unique `(cohort_id, sample_id)` keys to detect any train/test sample overlap."""
    if "_source_cohort" in cohort.clinical_annotations.columns:
        pairs = cohort.clinical_annotations.select(["sample_id", "_source_cohort"]).iter_rows()
        keys: set[str] = set()
        for sid, src in pairs:
            s_str = str(sid)
            c_str = str(src)
            clean = s_str.removeprefix(f"{c_str}::")
            keys.add(f"{c_str}::{clean}")
        return keys
    return {f"{cohort.cohort_id}::{sid}" for sid in cohort.sample_ids}


def assert_disjoint_train_test(
    train_cohorts: Sequence[MultiOmicCohort],
    test_cohort: MultiOmicCohort,
) -> Result[bool, str]:
    """Fail immediately if `train_cohorts` is empty, `test_cohort` is empty, or any sample/patient overlaps."""
    if not train_cohorts:
        return Failure("Training cohort sequence cannot be empty (in-sample / fit-free fallback is banned).")
    if not test_cohort.sample_ids:
        return Failure(f"Test cohort '{test_cohort.cohort_id}' contains zero samples.")

    train_keys: set[str] = set()
    train_patient_keys: set[str] = set()
    train_raw_sids: set[str] = set()
    for tc in train_cohorts:
        train_keys.update(_canonical_sample_keys(tc))
        train_patient_keys.update(extract_canonical_patient_keys(tc))
        train_raw_sids.update(tc.sample_ids)

    test_keys = _canonical_sample_keys(test_cohort)
    overlap_canonical = train_keys & test_keys
    if overlap_canonical:
        sample_preview = sorted(overlap_canonical)[:5]
        return Failure(
            f"Train/test sample leakage detected ({len(overlap_canonical)} overlapping samples): {sample_preview}"
        )

    test_patient_keys = set(extract_canonical_patient_keys(test_cohort))
    overlap_patients = train_patient_keys & test_patient_keys
    if overlap_patients:
        patient_preview = sorted(overlap_patients)[:5]
        return Failure(
            f"Train/test patient leakage detected ({len(overlap_patients)} overlapping patients): {patient_preview}"
        )

    # Also guard against synthetic tests reusing identical cohort sample IDs under renamed cohort_id
    overlap_raw = train_raw_sids & set(test_cohort.sample_ids)
    if any(tc.cohort_id == test_cohort.cohort_id for tc in train_cohorts) and overlap_raw:
        return Failure(
            f"Train/test overlap within cohort '{test_cohort.cohort_id}': {sorted(overlap_raw)[:5]}"
        )

    return Success(True)


def _intersect_cohorts_across_classifiers(
    cohorts: Sequence[MultiOmicCohort],
    classifiers: Sequence[BiomarkerClassifier],
) -> tuple[MultiOmicCohort, ...]:
    """Restrict each cohort to the exact sample intersection covered by all `classifiers`."""
    intersected: list[MultiOmicCohort] = []
    for cohort in cohorts:
        common_set: set[str] | None = None
        all_ok = True
        for clf in classifiers:
            match filter_cohort_to_modality_coverage(
                cohort, clf.required_modality, clf.deconv_sample_map
            ):
                case Failure(_):
                    all_ok = False
                    break
                case Success(cov):
                    s_set = set(cov.sample_ids)
                    common_set = s_set if common_set is None else (common_set & s_set)
        if all_ok and common_set:
            ordered = [sid for sid in cohort.sample_ids if sid in common_set]
            if len(ordered) >= 2:
                intersected.append(slice_cohort_to_samples(cohort, ordered))
    return tuple(intersected)


def _results_to_dataframe(results: Sequence[CohortBenchmarkResult]) -> pl.DataFrame:
    return pl.DataFrame([res.model_dump() | {"category": res.category.value} for res in results])


def _evaluate_pooled_predictions(
    cohort_map: Mapping[str, MultiOmicCohort],
    oof_preds_by_cohort: Mapping[str, Sequence[PredictionResult]],
    combined_pools: Sequence[CombinedPoolSpec],
    time_stratum: str,
    response_stratum: str,
    n_bootstrap: int,
    eval_protocol: str,
) -> list[CohortBenchmarkResult]:
    """Pool held-out cohort predictions into `*-Combined` pools using strictly training-calibrated scales."""
    pooled_results: list[CohortBenchmarkResult] = []
    primary_strategy = (
        "loco_standardized"
        if eval_protocol == EvaluationMode.LOCO.value
        else "holdout_standardized"
    )
    for pool_spec in combined_pools:
        strata_tuples: list[tuple[str, pl.DataFrame, Sequence[PredictionResult]]] = [
            (cid, cohort_map[cid].clinical_annotations, oof_preds_by_cohort[cid])
            for cid in pool_spec.member_cohort_ids
            if cid in cohort_map and cid in oof_preds_by_cohort and len(oof_preds_by_cohort[cid]) > 0
        ]
        if len(strata_tuples) < 2:
            continue

        for strategy_label, use_raw in ((primary_strategy, False), ("raw", True)):
            match pool_calibrated_oof_predictions(
                strata_tuples,
                group_id=pool_spec.pool_id,
                use_raw_score=use_raw,
            ):
                case Success((p_clin, p_preds)):
                    for p in p_preds:
                        match evaluate_prediction(
                            prediction=p,
                            clinical_df=p_clin,
                            cohort_id=pool_spec.pool_id,
                            cancer_type=pool_spec.cancer_type,
                            time_stratum=time_stratum,
                            response_stratum=response_stratum,
                            pooling_strategy=strategy_label,
                            n_bootstrap=n_bootstrap,
                            eval_protocol=eval_protocol,
                        ):
                            case Success(res):
                                pooled_results.append(res)
                            case Failure(_):
                                continue
                case Failure(_):
                    continue

    return pooled_results


def _trim_cohort_genes(cohort: MultiOmicCohort, required_genes: frozenset[str], modality: str) -> MultiOmicCohort:
    """Return a zero-copy column-subsetted MultiOmicCohort keeping only `required_genes`."""
    if not required_genes and modality != "tmb":
        return cohort
    keep_expr = ["sample_id", *(c for c in cohort.expression_tpm.columns if c in required_genes)]
    if len(keep_expr) == len(cohort.expression_tpm.columns):
        return cohort
    return MultiOmicCohort(
        cohort_id=cohort.cohort_id,
        cancer_type=cohort.cancer_type,
        sample_ids=cohort.sample_ids,
        expression_tpm=cohort.expression_tpm.select(keep_expr),
        clinical_annotations=cohort.clinical_annotations,
        tmb_scores=cohort.tmb_scores,
        driver_mutations=cohort.driver_mutations,
        cna_scores=cohort.cna_scores,
    )


def _run_loco_stratum(
    cohorts: Sequence[MultiOmicCohort],
    classifiers: Sequence[BiomarkerClassifier],
    config: BenchmarkConfig,
    time_stratum: str,
    response_stratum: str,
) -> Result[StratumBenchmarkOutput, str]:
    """Execute strict K-trial Leave-One-Cohort-Out (`LOCO`) evaluation across all `classifiers`."""
    active_cohorts: Sequence[MultiOmicCohort] = (
        _intersect_cohorts_across_classifiers(cohorts, classifiers)
        if config.common_sample_intersection
        else cohorts
    )
    if len(active_cohorts) < 2:
        return Failure(
            f"EvaluationMode.LOCO requires at least 2 cohorts so train != test; got {len(active_cohorts)}."
        )
    if not classifiers:
        return Failure("Classifier list cannot be empty.")

    cohort_map = {c.cohort_id: c for c in active_cohorts}
    if len(cohort_map) != len(active_cohorts):
        return Failure("Duplicate cohort_id entries passed to LOCO benchmark.")

    # Pre-cache modality-covered and gene-trimmed cohort slices once per (cohort_id, modality, required_genes)
    covered_cache: dict[
        tuple[str, str, frozenset[str], int], Result[MultiOmicCohort, str]
    ] = {}

    def _get_covered(c: MultiOmicCohort, clf: BiomarkerClassifier) -> Result[MultiOmicCohort, str]:
        key = (c.cohort_id, clf.required_modality, clf.required_genes, id(clf.deconv_sample_map))
        if key not in covered_cache:
            covered_cache[key] = filter_cohort_to_modality_coverage(
                _trim_cohort_genes(c, clf.required_genes, clf.required_modality),
                clf.required_modality,
                clf.deconv_sample_map,
            )
        return covered_cache[key]

    bench_results: list[CohortBenchmarkResult] = []
    oof_preds: dict[str, tuple[PredictionResult, ...]] = {}

    for held_out in active_cohorts:
        train_cohorts = tuple(c for c in active_cohorts if c.cohort_id != held_out.cohort_id)
        match assert_disjoint_train_test(train_cohorts, held_out):
            case Failure(err):
                return Failure(err)
            case Success(_):
                pass

        cohort_preds: list[PredictionResult] = []
        for clf in classifiers:
            match _get_covered(held_out, clf):
                case Failure(_):
                    continue
                case Success(covered_test):
                    pass

            covered_trains: list[MultiOmicCohort] = []
            for tc in train_cohorts:
                match _get_covered(tc, clf):
                    case Success(cov_tc):
                        covered_trains.append(cov_tc)
                    case Failure(_):
                        continue

            if not covered_trains:
                continue

            match clf.fit(covered_trains).bind(lambda art: clf.predict(covered_test, art)):
                case Failure(_):
                    continue
                case Success(pred_res):
                    cohort_preds.append(pred_res)
                    match evaluate_prediction(
                        prediction=pred_res,
                        clinical_df=covered_test.clinical_annotations,
                        cohort_id=held_out.cohort_id,
                        cancer_type=held_out.cancer_type,
                        time_stratum=time_stratum,
                        response_stratum=response_stratum,
                        pooling_strategy="cohort",
                        n_bootstrap=config.n_bootstrap,
                        eval_protocol=EvaluationMode.LOCO.value,
                    ):
                        case Success(b_res):
                            bench_results.append(b_res)
                        case Failure(_):
                            continue

        oof_preds[held_out.cohort_id] = tuple(cohort_preds)

    if config.enable_combined_pools:
        bench_results.extend(
            _evaluate_pooled_predictions(
                cohort_map=cohort_map,
                oof_preds_by_cohort=oof_preds,
                combined_pools=config.combined_pools,
                time_stratum=time_stratum,
                response_stratum=response_stratum,
                n_bootstrap=config.n_bootstrap,
                eval_protocol=EvaluationMode.LOCO.value,
            )
        )

    return (
        Failure(f"No valid LOCO benchmark evaluations produced for stratum {time_stratum}_{response_stratum}.")
        if not bench_results
        else Success(StratumBenchmarkOutput(results=tuple(bench_results), out_of_fold_predictions=oof_preds))
    )


def _build_repeated_cv_splits(
    cov_cohort: MultiOmicCohort,
    clin_aligned: pl.DataFrame,
    sids_ordered: Sequence[str],
    y_all: npt.NDArray[np.float64],
    config: BenchmarkConfig,
) -> tuple[int, list[tuple[int, list[str], list[str]]]]:
    """Build deterministic (rep_i, tr_sids, va_sids) folds, grouping by patient when multi-biopsy samples exist."""
    n_tot = len(sids_ordered)
    pat_map = extract_sample_to_patient_map(cov_cohort)
    patient_keys = [pat_map.get(sid, f"{cov_cohort.cohort_id}::{sid}") for sid in sids_ordered]
    has_repeated_patients = len(set(patient_keys)) < n_tot

    if has_repeated_patients:
        pat_to_y: dict[str, int] = {}
        for pkey, yv in zip(patient_keys, y_all.tolist()):
            pat_to_y.setdefault(pkey, int(round(yv)))
        n_pos_pat = sum(1 for v in pat_to_y.values() if v == 1)
        n_neg_pat = len(pat_to_y) - n_pos_pat
        k_eff = min(config.cv_folds, n_pos_pat, n_neg_pat)
        if k_eff < 2:
            return (0, [])
        y_int = (y_all == 1.0).astype(np.int32)
        grp_arr = np.asarray(patient_keys, dtype=np.str_)
        splits_out: list[tuple[int, list[str], list[str]]] = []
        for rep_i in range(config.cv_repeats):
            sgkf = StratifiedGroupKFold(
                n_splits=k_eff,
                shuffle=True,
                random_state=config.seed + rep_i,
            )
            for tr_idx, va_idx in sgkf.split(np.zeros(n_tot), y_int, groups=grp_arr):
                if len(va_idx) == 0 or len(tr_idx) == 0:
                    continue
                splits_out.append((
                    rep_i,
                    [sids_ordered[int(i)] for i in tr_idx],
                    [sids_ordered[int(i)] for i in va_idx],
                ))
        return (k_eff, splits_out)

    n_pos = int(np.sum(y_all == 1.0))
    n_neg = n_tot - n_pos
    k_eff = min(config.cv_folds, n_pos, n_neg)
    if k_eff < 2:
        return (0, [])

    if "_source_cohort" in clin_aligned.columns:
        joint_lbls = [
            f"{sc}__{int(round(yv))}"
            for sc, yv in zip(clin_aligned["_source_cohort"].to_list(), y_all.tolist())
        ]
        _, counts = np.unique(joint_lbls, return_counts=True)
        strat_target: npt.NDArray[np.str_] | npt.NDArray[np.int32] = (
            np.asarray(joint_lbls) if int(np.min(counts)) >= k_eff else (y_all == 1.0).astype(np.int32)
        )
    else:
        strat_target = (y_all == 1.0).astype(np.int32)

    rskf = RepeatedStratifiedKFold(
        n_splits=k_eff, n_repeats=config.cv_repeats, random_state=config.seed
    )
    splits_std: list[tuple[int, list[str], list[str]]] = []
    for split_i, (tr_idx, va_idx) in enumerate(rskf.split(np.zeros(n_tot), strat_target)):
        rep_i = split_i // k_eff
        splits_std.append((
            rep_i,
            [sids_ordered[int(i)] for i in tr_idx],
            [sids_ordered[int(i)] for i in va_idx],
        ))
    return (k_eff, splits_std)


def _evaluate_single_target_repeated_cv(
    target_cohort: MultiOmicCohort,
    classifiers: Sequence[BiomarkerClassifier],
    config: BenchmarkConfig,
    time_stratum: str,
    response_stratum: str,
    pooling_strategy: str,
) -> Result[list[CohortBenchmarkResult], str]:
    """Run strict R x K Repeated Stratified (Group) K-Fold CV across all `classifiers` on one cohort or pool."""
    records: list[CohortBenchmarkResult] = []
    split_cache: dict[tuple[str, ...], tuple[int, list[tuple[int, list[str], list[str]]]]] = {}

    if config.common_sample_intersection:
        intersected = _intersect_cohorts_across_classifiers((target_cohort,), classifiers)
        if not intersected:
            return Success([])
        base_target = intersected[0]
    else:
        base_target = target_cohort

    for clf in classifiers:
        match filter_cohort_to_modality_coverage(
            base_target, clf.required_modality, clf.deconv_sample_map
        ):
            case Failure(_):
                continue
            case Success(cov_raw):
                if clf.required_genes or clf.required_modality == "tmb":
                    keep_expr = [
                        "sample_id",
                        *(c for c in cov_raw.expression_tpm.columns if c in clf.required_genes),
                    ]
                    cov_cohort = MultiOmicCohort(
                        cohort_id=cov_raw.cohort_id,
                        cancer_type=cov_raw.cancer_type,
                        sample_ids=cov_raw.sample_ids,
                        expression_tpm=cov_raw.expression_tpm.select(keep_expr),
                        clinical_annotations=cov_raw.clinical_annotations,
                        tmb_scores=cov_raw.tmb_scores,
                        driver_mutations=cov_raw.driver_mutations,
                        cna_scores=cov_raw.cna_scores,
                    )
                else:
                    cov_cohort = cov_raw

        clin = cov_cohort.clinical_annotations.filter(pl.col("response_binary").is_finite())
        sids_ordered = [sid for sid in cov_cohort.sample_ids if sid in set(clin["sample_id"].to_list())]
        if len(sids_ordered) < 10:
            continue
        cov_cohort = slice_cohort_to_samples(cov_cohort, sids_ordered)
        clin_aligned = pl.DataFrame({"sample_id": sids_ordered}).join(clin, on="sample_id", how="inner")
        y_all = clin_aligned["response_binary"].to_numpy().astype(np.float64)
        n_tot = len(sids_ordered)

        cache_key = tuple(sids_ordered)
        if cache_key not in split_cache:
            split_cache[cache_key] = _build_repeated_cv_splits(
                cov_cohort, clin_aligned, sids_ordered, y_all, config
            )
        k_eff, fold_splits = split_cache[cache_key]
        if k_eff < 2 or not fold_splits:
            continue

        sid_to_idx = {sid: i for i, sid in enumerate(sids_ordered)}
        oof_scores = np.full((config.cv_repeats, n_tot), np.nan, dtype=np.float64)
        oof_probs = np.full((config.cv_repeats, n_tot), np.nan, dtype=np.float64)
        oof_calls = np.zeros((config.cv_repeats, n_tot), dtype=np.int32)
        oof_valid = np.zeros((config.cv_repeats, n_tot), dtype=bool)

        for rep_i, tr_sids, va_sids in fold_splits:
            tr_fold = slice_cohort_to_samples(cov_cohort, tr_sids)
            va_fold = slice_cohort_to_samples(cov_cohort, va_sids)

            match assert_disjoint_train_test((tr_fold,), va_fold):
                case Failure(err):
                    return Failure(err)
                case Success(_):
                    pass

            match clf.fit((tr_fold,)).bind(lambda art: clf.predict(va_fold, art)):
                case Failure(_):
                    continue
                case Success(va_pred):
                    p_df = va_pred.predictions
                    probs_col = (
                        p_df["probability"].fill_null(0.5).cast(pl.Float64).to_list()
                        if "probability" in p_df.columns
                        else [0.5 for _ in range(len(p_df))]
                    )
                    for sid_v, sc_v, pr_v, call_v in zip(
                        p_df["sample_id"].to_list(),
                        p_df["score"].to_list(),
                        probs_col,
                        p_df["binary_call"].to_list(),
                    ):
                        if sid_v in sid_to_idx and np.isfinite(sc_v):
                            g_i = sid_to_idx[sid_v]
                            oof_scores[rep_i, g_i] = float(sc_v)
                            oof_probs[rep_i, g_i] = float(pr_v)
                            oof_calls[rep_i, g_i] = int(call_v)
                            oof_valid[rep_i, g_i] = True

        complete_mask = np.all(oof_valid, axis=0)
        if int(np.sum(complete_mask)) < 10:
            continue
        y_complete = y_all[complete_mask]
        if len(np.unique(y_complete)) < 2:
            continue

        probs_complete: Maybe[npt.NDArray[np.float64]] = (
            Some(oof_probs[:, complete_mask])
            if bool(np.all(np.isfinite(oof_probs[:, complete_mask])))
            else Nothing
        )
        match evaluate_repeated_cv_predictions(
            predictor_name=clf.predictor_name,
            category=clf.category,
            y_true=y_complete.tolist(),
            oof_scores_matrix=oof_scores[:, complete_mask],
            oof_calls_matrix=oof_calls[:, complete_mask],
            cohort_id=target_cohort.cohort_id,
            cancer_type=target_cohort.cancer_type,
            time_stratum=time_stratum,
            response_stratum=response_stratum,
            pooling_strategy=pooling_strategy,
            eval_protocol="cv",
            n_bootstrap=config.n_bootstrap,
            seed=config.seed,
            oof_probs_matrix=probs_complete,
        ):
            case Success(cv_res):
                records.append(cv_res)
            case Failure(_):
                continue

    return Success(records)


def _run_repeated_cv_stratum(
    cohorts: Sequence[MultiOmicCohort],
    classifiers: Sequence[BiomarkerClassifier],
    config: BenchmarkConfig,
    time_stratum: str,
    response_stratum: str,
) -> Result[StratumBenchmarkOutput, str]:
    """Execute strict Repeated Stratified K-Fold CV on individual cohorts and combined pools."""
    if not cohorts:
        return Failure("Cohort sequence cannot be empty for Repeated Stratified K-Fold CV.")
    if not classifiers:
        return Failure("Classifier list cannot be empty.")

    all_records: list[CohortBenchmarkResult] = []
    cohort_map = {c.cohort_id: c for c in cohorts}

    for cohort in cohorts:
        match _evaluate_single_target_repeated_cv(
            target_cohort=cohort,
            classifiers=classifiers,
            config=config,
            time_stratum=time_stratum,
            response_stratum=response_stratum,
            pooling_strategy="cohort",
        ):
            case Failure(err):
                return Failure(err)
            case Success(recs):
                all_records.extend(recs)

    if config.enable_combined_pools:
        for pool_spec in config.combined_pools:
            members = [cohort_map[cid] for cid in pool_spec.member_cohort_ids if cid in cohort_map]
            if len(members) >= 2:
                comb_cohort = concat_cohorts_with_prefix(
                    members, combined_id=pool_spec.pool_id, cancer_type=pool_spec.cancer_type
                )
                match _evaluate_single_target_repeated_cv(
                    target_cohort=comb_cohort,
                    classifiers=classifiers,
                    config=config,
                    time_stratum=time_stratum,
                    response_stratum=response_stratum,
                    pooling_strategy="cv_pooled",
                ):
                    case Failure(err):
                        return Failure(err)
                    case Success(recs):
                        all_records.extend(recs)

    return (
        Failure(f"No valid Repeated CV evaluations produced for stratum {time_stratum}_{response_stratum}.")
        if not all_records
        else Success(StratumBenchmarkOutput(results=tuple(all_records), out_of_fold_predictions={}))
    )


def run_holdout_benchmark(
    train_cohorts: Sequence[MultiOmicCohort],
    test_cohorts: Sequence[MultiOmicCohort],
    classifiers: Sequence[BiomarkerClassifier],
    config: BenchmarkConfig = BenchmarkConfig(mode=EvaluationMode.HOLDOUT),
    time_stratum: str = "Pre",
    response_stratum: str = "Standard",
) -> Result[StratumBenchmarkOutput, str]:
    """Fit every classifier once on `train_cohorts` and evaluate strictly on disjoint `test_cohorts`."""
    if not train_cohorts:
        return Failure("Holdout benchmark requires at least 1 training cohort.")
    if not test_cohorts:
        return Failure("Holdout benchmark requires at least 1 held-out test cohort.")
    if not classifiers:
        return Failure("Classifier list cannot be empty.")

    active_trains: Sequence[MultiOmicCohort] = (
        _intersect_cohorts_across_classifiers(train_cohorts, classifiers)
        if config.common_sample_intersection
        else train_cohorts
    )
    active_tests: Sequence[MultiOmicCohort] = (
        _intersect_cohorts_across_classifiers(test_cohorts, classifiers)
        if config.common_sample_intersection
        else test_cohorts
    )
    if not active_trains:
        return Failure("Holdout benchmark requires at least 1 covered training cohort.")
    if not active_tests:
        return Failure("Holdout benchmark requires at least 1 covered held-out test cohort.")

    for tc in active_tests:
        match assert_disjoint_train_test(active_trains, tc):
            case Failure(err):
                return Failure(err)
            case Success(_):
                pass

    fitted_map: dict[str, tuple[BiomarkerClassifier, FittedClassifierArtifact]] = {}
    for clf in classifiers:
        cov_trains: list[MultiOmicCohort] = []
        for tr_c in active_trains:
            match filter_cohort_to_modality_coverage(tr_c, clf.required_modality, clf.deconv_sample_map):
                case Success(c_ok):
                    cov_trains.append(c_ok)
                case Failure(_):
                    continue
        if not cov_trains:
            continue
        match clf.fit(cov_trains):
            case Success(art):
                fitted_map[clf.predictor_name] = (clf, art)
            case Failure(_):
                continue

    if not fitted_map:
        return Failure("No classifiers could be fitted on the provided holdout train_cohorts.")

    bench_results: list[CohortBenchmarkResult] = []
    test_preds_map: dict[str, tuple[PredictionResult, ...]] = {}
    test_cohort_map = {c.cohort_id: c for c in active_tests}

    for test_c in active_tests:
        c_preds: list[PredictionResult] = []
        for clf, art in fitted_map.values():
            match filter_cohort_to_modality_coverage(test_c, clf.required_modality, clf.deconv_sample_map):
                case Failure(_):
                    continue
                case Success(cov_te):
                    pass
            match clf.predict(cov_te, art):
                case Failure(_):
                    continue
                case Success(pred_res):
                    c_preds.append(pred_res)
                    match evaluate_prediction(
                        prediction=pred_res,
                        clinical_df=cov_te.clinical_annotations,
                        cohort_id=test_c.cohort_id,
                        cancer_type=test_c.cancer_type,
                        time_stratum=time_stratum,
                        response_stratum=response_stratum,
                        pooling_strategy="cohort",
                        n_bootstrap=config.n_bootstrap,
                        eval_protocol=EvaluationMode.HOLDOUT.value,
                    ):
                        case Success(b_res):
                            bench_results.append(b_res)
                        case Failure(_):
                            continue
        test_preds_map[test_c.cohort_id] = tuple(c_preds)

    if config.enable_combined_pools and len(active_tests) >= 2:
        bench_results.extend(
            _evaluate_pooled_predictions(
                cohort_map=test_cohort_map,
                oof_preds_by_cohort=test_preds_map,
                combined_pools=config.combined_pools,
                time_stratum=time_stratum,
                response_stratum=response_stratum,
                n_bootstrap=config.n_bootstrap,
                eval_protocol=EvaluationMode.HOLDOUT.value,
            )
        )

    return (
        Failure("No valid holdout evaluations could be computed on test_cohorts.")
        if not bench_results
        else Success(StratumBenchmarkOutput(results=tuple(bench_results), out_of_fold_predictions=test_preds_map))
    )


def run_benchmark(
    cohorts: Sequence[MultiOmicCohort],
    classifiers: Sequence[BiomarkerClassifier],
    config: BenchmarkConfig = BenchmarkConfig(),
    time_stratum: str = "Pre",
    response_stratum: str = "Standard",
    holdout_test_cohorts: Maybe[Sequence[MultiOmicCohort]] = Nothing,
) -> Result[StratumBenchmarkOutput, str]:
    """Execute strict out-of-sample benchmark (`LOCO`, `REPEATED_CV`, or `HOLDOUT`) across `classifiers`."""
    match config.mode:
        case EvaluationMode.LOCO:
            return _run_loco_stratum(cohorts, classifiers, config, time_stratum, response_stratum)
        case EvaluationMode.REPEATED_CV:
            return _run_repeated_cv_stratum(cohorts, classifiers, config, time_stratum, response_stratum)
        case EvaluationMode.HOLDOUT:
            match holdout_test_cohorts:
                case Some(te_cohorts):
                    return run_holdout_benchmark(
                        train_cohorts=cohorts,
                        test_cohorts=te_cohorts,
                        classifiers=classifiers,
                        config=config,
                        time_stratum=time_stratum,
                        response_stratum=response_stratum,
                    )
                case _:
                    return Failure(
                        "EvaluationMode.HOLDOUT requires explicit `holdout_test_cohorts=Some(...)` disjoint from `cohorts`."
                    )
        case _ as unreachable:
            assert_never(unreachable)


def run_multi_stratum_benchmark(
    raw_cohorts: Sequence[MultiOmicCohort],
    classifiers: Sequence[BiomarkerClassifier],
    config: BenchmarkConfig = BenchmarkConfig(),
    stratum_config: StratumFilterConfig = StratumFilterConfig(),
    holdout_test_cohorts: Maybe[Sequence[MultiOmicCohort]] = Nothing,
    verbose: bool = False,
) -> Result[BenchmarkSuiteOutput, str]:
    """Slice cohorts per clinical stratum prior to fitting and run strict out-of-sample evaluation."""
    if not raw_cohorts:
        return Failure("No input cohorts provided to run_multi_stratum_benchmark.")
    if not classifiers:
        return Failure("No classifiers provided to run_multi_stratum_benchmark.")

    sliced_map = slice_cohorts_by_strata(raw_cohorts, config=stratum_config)
    sliced_test_map: dict[str, tuple[MultiOmicCohort, ...]] = holdout_test_cohorts.map(
        lambda te_seq: slice_cohorts_by_strata(te_seq, config=stratum_config)
    ).value_or({})

    all_results: list[CohortBenchmarkResult] = []
    oof_by_stratum: dict[str, Mapping[str, tuple[PredictionResult, ...]]] = {}

    for stratum_key, s_cohorts in sliced_map.items():
        if config.mode == EvaluationMode.LOCO and len(s_cohorts) < 2:
            continue
        t_stratum, r_stratum = stratum_key.split("_", 1)

        te_for_stratum: Maybe[Sequence[MultiOmicCohort]] = Nothing
        if config.mode == EvaluationMode.HOLDOUT:
            if stratum_key not in sliced_test_map or not sliced_test_map[stratum_key]:
                continue
            te_for_stratum = Some(sliced_test_map[stratum_key])

        if verbose:
            print(
                f"=== [{config.mode.value.upper()}] Scoring Stratum {stratum_key} "
                f"({len(s_cohorts)} cohorts x {len(classifiers)} classifiers) ===",
                flush=True,
            )

        match run_benchmark(
            cohorts=s_cohorts,
            classifiers=classifiers,
            config=config,
            time_stratum=t_stratum,
            response_stratum=r_stratum,
            holdout_test_cohorts=te_for_stratum,
        ):
            case Success(s_out):
                all_results.extend(s_out.results)
                oof_by_stratum[stratum_key] = s_out.out_of_fold_predictions
            case Failure(err):
                if config.mode == EvaluationMode.HOLDOUT or "leakage" in err.lower():
                    return Failure(err)
                continue

    if not all_results:
        return Failure(f"No benchmark results produced under mode '{config.mode.value}'.")

    metrics_df = _results_to_dataframe(all_results)

    pre_std_indiv = metrics_df.filter(
        (pl.col("time_stratum") == "Pre")
        & (pl.col("response_stratum") == "Standard")
        & (pl.col("pooling_strategy") == "cohort")
        & (~pl.col("cohort_id").str.ends_with("-Combined"))
    )
    meta_maybe: Maybe[pl.DataFrame] = Nothing
    if not pre_std_indiv.is_empty():
        match summarize_cross_cohort_metrics(with_display_labels(pre_std_indiv), method="random_effects"):
            case Success(m_df):
                meta_maybe = Some(m_df)
            case Failure(_):
                pass

    pred_maybe: Maybe[pl.DataFrame] = Nothing
    if config.mode == EvaluationMode.LOCO:
        match compute_cohort_predictability(metrics_df):
            case Success(p_df):
                pred_maybe = Some(p_df)
            case Failure(_):
                pass

    return Success(
        BenchmarkSuiteOutput(
            metrics_df=metrics_df,
            meta_summary_df=meta_maybe,
            predictability_df=pred_maybe,
            out_of_fold_predictions=oof_by_stratum,
        )
    )


def run_multi_cohort_benchmark(
    cohort_ids: Sequence[str],
    classifiers: Maybe[Sequence[BiomarkerClassifier]] = Nothing,
    config: BenchmarkConfig = BenchmarkConfig(mode=EvaluationMode.LOCO),
    stratum_config: StratumFilterConfig = StratumFilterConfig(),
    repo_root: Maybe[Path] = Nothing,
    data_dir: Maybe[Path] = Nothing,
) -> Result[pl.DataFrame, str]:
    """Load cohorts by ID, trim to required genes, and execute strict out-of-sample benchmarking."""
    clf_seq: Sequence[BiomarkerClassifier] = classifiers.value_or(build_comparator_classifiers())
    needed_genes = collect_required_genes(clf_seq)

    loaded: list[MultiOmicCohort] = []
    for cid in cohort_ids:
        load_res = (
            load_multi_omic_cohort(cid, repo_root=repo_root.unwrap(), filter_baseline=False, data_dir=data_dir)
            if isinstance(repo_root, Some)
            else load_multi_omic_cohort(cid, filter_baseline=False, data_dir=data_dir)
        )
        match load_res:
            case Success(full_c):
                if needed_genes:
                    keep_cols = ["sample_id", *(c for c in full_c.expression_tpm.columns if c in needed_genes)]
                    trimmed = MultiOmicCohort(
                        cohort_id=full_c.cohort_id,
                        cancer_type=full_c.cancer_type,
                        sample_ids=full_c.sample_ids,
                        expression_tpm=full_c.expression_tpm.select(keep_cols),
                        clinical_annotations=full_c.clinical_annotations,
                        tmb_scores=full_c.tmb_scores,
                        driver_mutations=full_c.driver_mutations,
                        cna_scores=full_c.cna_scores,
                    )
                    loaded.append(trimmed)
                else:
                    loaded.append(full_c)
            case Failure(_):
                continue

    return run_multi_stratum_benchmark(
        raw_cohorts=loaded,
        classifiers=clf_seq,
        config=config,
        stratum_config=stratum_config,
    ).map(lambda suite: suite.metrics_df)
