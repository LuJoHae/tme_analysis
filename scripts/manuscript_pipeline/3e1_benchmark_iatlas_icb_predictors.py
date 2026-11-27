#!/usr/bin/env python3
"""3e1_benchmark_iatlas_icb_predictors.py: Systematic LOCO and 5x5 Stratified CV Benchmark of 31 ICB Predictors.

Evaluates all 31 transcriptomic, systems, and multi-omic comparator predictors from `tme_response`
across the 9 CRI iAtlas cohorts and 3 combined disease/pan-cancer pools across 7 metrics:
  - ROC-AUC, PR-AUC, MCC, F2 Score, Recall, Precision, and Accuracy.

Supports dual zero-leakage evaluation protocols (`--eval-mode both` by default):
  1. `loco` (9-Trial Leave-One-Cohort-Out CV): Fits multi-sample signature parameters (`fit_signature_reference`)
     and binary decision cutoffs (`fit_binary_threshold`) strictly on the N-1 training cohorts, evaluating
     zero-shot on the held-out cohort -> `iatlas_benchmark_metrics.parquet`.
  2. `cv` (5x5 Repeated Stratified K-Fold CV): Runs 5 repeats of stratified K-fold CV (`K = min(5, n_pos, n_neg)`)
     within each of the 9 individual cohorts and across each of the 3 combined cohorts (`Melanoma-Combined`,
     `RenalCell-Combined`, `PanCancer-Combined`, stratified jointly by `cohort_id x response_binary`), fitting
     all signature parameters and binary cutoffs strictly inside each training fold -> `iatlas_benchmark_metrics_cv.parquet`.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Callable, Sequence

import numpy as np
import numpy.typing as npt
import polars as pl
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success
from sklearn.model_selection import RepeatedStratifiedKFold

from tme_datasets.genesets.collections import AYERS_T_CELL_INFLAMED_GEP
from tme_datasets.paths import find_repo_root
from tme_response import (
    CohortBenchmarkResult,
    FittedSignatureReference,
    MultiOmicCohort,
    PredictionResult,
    PredictorCategory,
    apply_antigen_presentation_gating,
    apply_binary_threshold,
    compute_ayers_ifng6_score,
    compute_cd8_duo_score,
    compute_cd8_infiltrate_predictor,
    compute_cohort_predictability,
    compute_cristescu_gep_score,
    compute_cyt_score,
    compute_davoli_cis_score,
    compute_dna_rna_composite,
    compute_fehrenbacher_teff_score,
    compute_freeman_pgm_score,
    compute_genebio_target_score,
    compute_gep_score,
    compute_huang_nrs_score,
    compute_impres_score,
    compute_ipres_score,
    compute_jiang_ctls_score,
    compute_jiang_tams_score,
    compute_jiang_texh_score,
    compute_kong_netbio_score,
    compute_messina_cks_score,
    compute_nurmik_cafs_score,
    compute_roh_is_score,
    compute_single_gene_score,
    compute_tide_score,
    compute_wu_mias_score,
    evaluate_prediction,
    evaluate_repeated_cv_predictions,
    fit_binary_threshold,
    fit_signature_reference,
    load_multi_omic_cohort,
    pool_cohort_stratum_data,
    pool_loco_predictions,
    slice_cohort_to_samples,
    summarize_cross_cohort_metrics,
    with_display_labels,
)
from tme_response.deconvolution.wrapper import MCP_MARKERS
from tme_response.models.tide import (
    CAF_EXCLUSION_GENES,
    CTL_GENES,
    MDSC_EXCLUSION_GENES,
    TAM_M2_EXCLUSION_GENES,
)
from tme_response.signatures.compass_baselines import (
    AYERS_IFNG6_GENES,
    CD8_DUO_GENES,
    CRISTESCU_GEP_WEIGHTS,
    DAVOLI_CIS_GENES,
    FEHRENBACHER_TEFF_GENES,
    FREEMAN_PGM_GENES,
    GENEBIO_TARGET_GENES,
    HUANG_NRS_GENES,
    JIANG_CTLS_GENES,
    JIANG_TAMS_GENES,
    JIANG_TEXH_GENES,
    KONG_NETBIO_PD1_GENES,
    MESSINA_CKS_GENES,
    NURMIK_CAFS_GENES,
    ROH_IS_GENES,
    WU_MIAS_GENES,
)
from tme_response.signatures.impres import IMPRES_PAIRS
from tme_response.signatures.ipres import IPRES_CORE_GENES

BENCHMARK_REQUIRED_GENES: frozenset[str] = frozenset({
    "CXCL9", "CD8A", "PDCD1", "CD274", "CTLA4", "GZMA", "PRF1", "PSMB9", "TN-C",
    *(g for pair in IMPRES_PAIRS for g in pair),
    *AYERS_T_CELL_INFLAMED_GEP.genes,
    *IPRES_CORE_GENES,
    *GENEBIO_TARGET_GENES,
    *CD8_DUO_GENES,
    *DAVOLI_CIS_GENES,
    *FEHRENBACHER_TEFF_GENES,
    *FREEMAN_PGM_GENES,
    *HUANG_NRS_GENES,
    *AYERS_IFNG6_GENES,
    *JIANG_CTLS_GENES,
    *JIANG_TAMS_GENES,
    *JIANG_TEXH_GENES,
    *MESSINA_CKS_GENES,
    *NURMIK_CAFS_GENES,
    *ROH_IS_GENES,
    *WU_MIAS_GENES,
    *CRISTESCU_GEP_WEIGHTS.keys(),
    *KONG_NETBIO_PD1_GENES,
    *CTL_GENES,
    *CAF_EXCLUSION_GENES,
    *MDSC_EXCLUSION_GENES,
    *TAM_M2_EXCLUSION_GENES,
    *(g for markers in MCP_MARKERS.values() for g in markers),
})

DEFAULT_IATLAS_COHORTS = (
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

COMBINED_COHORT_SPECS: dict[str, dict[str, object]] = {
    "Melanoma-Combined": {
        "cancer_type": "Melanoma",
        "cohort_ids": ["Hugo-iAtlas", "Riaz-iAtlas", "Liu-iAtlas", "Gide-iAtlas"],
    },
    "RenalCell-Combined": {
        "cancer_type": "Renal Cell Carcinoma",
        "cohort_ids": ["McDermott-iAtlas", "Choueiri-iAtlas"],
    },
    "PanCancer-Combined": {
        "cancer_type": "Pan-Cancer",
        "cohort_ids": list(DEFAULT_IATLAS_COHORTS),
    },
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Benchmark 31 ICB response predictors on CRI iAtlas cohorts under LOCO and 5x5 Stratified CV."
    )
    parser.add_argument(
        "--cohorts",
        type=str,
        default=",".join(DEFAULT_IATLAS_COHORTS),
        help="Comma-separated list of iAtlas cohort IDs to benchmark.",
    )
    parser.add_argument(
        "--eval-mode",
        type=str,
        choices=["both", "loco", "cv", "in_cohort"],
        default="both",
        help="Evaluation protocol: 'both' runs 9-trial LOCO and 5x5 Stratified CV (default).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("output/manuscript_pipeline/3e1_benchmark_iatlas_icb_predictors"),
        help="Output directory for tabular benchmark results (.parquet, .csv).",
    )
    parser.add_argument(
        "--n-bootstrap",
        type=int,
        default=1000,
        help="Number of bootstrap resamples for 95%% confidence intervals (default: 1000).",
    )
    parser.add_argument(
        "--cv-repeats",
        type=int,
        default=5,
        help="Number of repeats for Repeated Stratified K-Fold CV (default: 5).",
    )
    parser.add_argument(
        "--min-samples",
        type=int,
        default=10,
        help="Minimum required annotated samples per stratum (default: 10).",
    )
    parser.add_argument(
        "--min-class-samples",
        type=int,
        default=3,
        help="Minimum required samples per binary class (default: 3).",
    )
    parser.add_argument(
        "--enable-combined-pools",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Enable combined cancer-type and pan-cancer cohort pools (default: True).",
    )
    return parser.parse_args()


def generate_combinatorial_strata(
    clinical_df: pl.DataFrame,
    min_samples: int = 10,
    min_class_samples: int = 3,
) -> dict[str, pl.DataFrame]:
    """Generate all valid combinatorial strata of timepoints x response definitions."""
    strata: dict[str, pl.DataFrame] = {}

    has_tp = "biopsy_timepoint" in clinical_df.columns
    has_recist = "response_recist" in clinical_df.columns

    time_filters = {
        "Pre": (
            (pl.col("biopsy_timepoint").is_in(["Pre", "Unknown"]) | pl.col("biopsy_timepoint").is_null())
            if has_tp
            else pl.lit(True)
        ),
        "On": (
            pl.col("biopsy_timepoint") == "On-Treatment"
            if has_tp
            else pl.lit(False)
        ),
        "All": pl.lit(True),
    }

    resp_filters = {
        "Standard": pl.col("response_binary").is_finite(),
        "Extreme": (
            pl.col("response_recist").is_in(["CR", "PR", "PD"])
            if has_recist
            else pl.col("response_binary").is_finite()
        ),
    }

    for t_name, t_cond in time_filters.items():
        for r_name, r_cond in resp_filters.items():
            sub = clinical_df.filter(t_cond & r_cond)
            if sub.is_empty():
                continue

            if r_name == "Extreme" and has_recist:
                sub = sub.with_columns(
                    pl.when(pl.col("response_recist").is_in(["CR", "PR"]))
                    .then(1.0)
                    .otherwise(0.0)
                    .alias("response_binary")
                )

            n_total = len(sub)
            n_resp = int(sub["response_binary"].sum() or 0)
            n_non = n_total - n_resp

            if (
                n_total >= min_samples
                and n_resp >= min_class_samples
                and n_non >= min_class_samples
            ):
                strata[f"{t_name}_{r_name}"] = sub

    return strata


def compute_samplewise_predictors(cohort: MultiOmicCohort) -> list[PredictionResult]:
    """Compute the 22 strictly sample-wise (0-parameter, peer-invariant) predictors once per cohort."""
    predictors: list[PredictionResult] = []

    for g in ("CXCL9", "CD8A", "PDCD1", "CD274", "CTLA4"):
        match compute_single_gene_score(cohort, g):
            case Success(pred):
                predictors.append(pred)
            case Failure(_):
                pass

    samplewise_callers: tuple[Callable[[MultiOmicCohort], Result[PredictionResult, str]], ...] = (
        compute_cyt_score,
        compute_impres_score,
        compute_genebio_target_score,
        compute_cd8_duo_score,
        compute_davoli_cis_score,
        compute_fehrenbacher_teff_score,
        compute_freeman_pgm_score,
        compute_huang_nrs_score,
        compute_ayers_ifng6_score,
        compute_jiang_ctls_score,
        lambda c: compute_jiang_tams_score(c, invert_for_response=True),
        lambda c: compute_jiang_texh_score(c, invert_for_response=False),
        lambda c: compute_nurmik_cafs_score(c, invert_for_response=True),
        compute_roh_is_score,
        compute_kong_netbio_score,
        compute_cd8_infiltrate_predictor,
    )
    for caller in samplewise_callers:
        match caller(cohort):
            case Success(pred):
                predictors.append(pred)
            case Failure(_):
                pass

    match cohort.tmb_scores:
        case Some(tmb_df) if not tmb_df.is_empty():
            predictors.append(
                PredictionResult(
                    predictor_name="TMB_Genomic",
                    category=PredictorCategory.GENOMIC,
                    predictions=tmb_df.select([
                        pl.col("sample_id"),
                        pl.col("tmb_per_mb").alias("score"),
                    ]),
                )
            )
        case _:
            pass

    return predictors


def compute_reference_dependent_predictors(
    cohort: MultiOmicCohort,
    reference: Maybe[FittedSignatureReference] = Nothing,
) -> list[PredictionResult]:
    """Compute the 9 predictors that depend on multi-sample reference statistics (scalers, PCA, gating)."""
    predictors: list[PredictionResult] = []

    ref_callers: tuple[Callable[[MultiOmicCohort], Result[PredictionResult, str]], ...] = (
        lambda c: compute_gep_score(c, reference=reference),
        lambda c: compute_ipres_score(c, invert_for_response=True, reference=reference),
        lambda c: compute_messina_cks_score(c, reference=reference),
        lambda c: compute_wu_mias_score(c, reference=reference),
        lambda c: compute_cristescu_gep_score(c, reference=reference),
        lambda c: compute_tide_score(c, invert_for_response=True, reference=reference),
    )
    for caller in ref_callers:
        match caller(cohort):
            case Success(pred):
                predictors.append(pred)
            case Failure(_):
                pass

    match cohort.tmb_scores:
        case Some(tmb_df) if not tmb_df.is_empty():
            match compute_single_gene_score(cohort, "CXCL9"):
                case Success(cxcl9_pred):
                    match compute_dna_rna_composite(cohort, cxcl9_pred, reference=reference):
                        case Success(comp_pred):
                            predictors.append(comp_pred)
                        case Failure(_):
                            pass
                case Failure(_):
                    pass

            match compute_gep_score(cohort, reference=reference):
                case Success(gep_pred):
                    match compute_dna_rna_composite(cohort, gep_pred, reference=reference):
                        case Success(comp_pred):
                            predictors.append(comp_pred)
                        case Failure(_):
                            pass
                case Failure(_):
                    pass
        case _:
            pass

    match cohort.driver_mutations:
        case Some(drv_df) if not drv_df.is_empty():
            match compute_single_gene_score(cohort, "CXCL9"):
                case Success(cxcl9_pred):
                    match apply_antigen_presentation_gating(cohort, cxcl9_pred, reference=reference):
                        case Success(gated_pred):
                            predictors.append(gated_pred)
                        case Failure(_):
                            pass
                case Failure(_):
                    pass
        case _:
            pass

    return predictors


def compute_all_cohort_predictors(
    cohort: MultiOmicCohort,
    reference: Maybe[FittedSignatureReference] = Nothing,
) -> list[PredictionResult]:
    """Compute all 31 transcriptomic, systems, and multi-omic predictors for a stratum-sliced cohort."""
    return compute_samplewise_predictors(cohort) + compute_reference_dependent_predictors(cohort, reference=reference)


def _concat_cohorts(
    cohorts: Sequence[MultiOmicCohort],
    combined_id: str,
    cancer_type: str,
) -> MultiOmicCohort:
    """Pure concatenation of multiple MultiOmicCohorts with cohort-prefixed sample IDs."""
    shared_expr_cols = set(cohorts[0].expression_tpm.columns)
    for c in cohorts[1:]:
        shared_expr_cols &= set(c.expression_tpm.columns)
    ordered_expr = ["sample_id", *sorted(shared_expr_cols - {"sample_id"})]

    expr_dfs: list[pl.DataFrame] = []
    clin_dfs: list[pl.DataFrame] = []
    tmb_dfs: list[pl.DataFrame] = []
    drv_dfs: list[pl.DataFrame] = []
    cna_dfs: list[pl.DataFrame] = []
    all_sids: list[str] = []

    for c in cohorts:
        pfx = f"{c.cohort_id}::"
        sids_c = [f"{pfx}{s}" for s in c.sample_ids]
        all_sids.extend(sids_c)
        expr_dfs.append(
            c.expression_tpm.select(ordered_expr).with_columns(
                pl.concat_str([pl.lit(pfx), pl.col("sample_id")]).alias("sample_id")
            )
        )
        clin_clean = c.clinical_annotations.with_columns([
            pl.col(col).cast(pl.String)
            for col, dt in zip(c.clinical_annotations.columns, c.clinical_annotations.dtypes)
            if dt in (pl.Categorical, pl.Object)
        ]).with_columns(
            pl.concat_str([pl.lit(pfx), pl.col("sample_id")]).alias("sample_id"),
            pl.lit(c.cohort_id).alias("_source_cohort"),
        )
        clin_dfs.append(clin_clean)

        match c.tmb_scores:
            case Some(t_df) if not t_df.is_empty():
                tmb_dfs.append(
                    t_df.with_columns(pl.concat_str([pl.lit(pfx), pl.col("sample_id")]).alias("sample_id"))
                )
            case _:
                pass

        match c.driver_mutations:
            case Some(d_df) if not d_df.is_empty():
                drv_dfs.append(
                    d_df.with_columns(pl.concat_str([pl.lit(pfx), pl.col("sample_id")]).alias("sample_id"))
                )
            case _:
                pass

        match c.cna_scores:
            case Some(cn_df) if not cn_df.is_empty():
                cna_dfs.append(
                    cn_df.with_columns(pl.concat_str([pl.lit(pfx), pl.col("sample_id")]).alias("sample_id"))
                )
            case _:
                pass

    return MultiOmicCohort(
        cohort_id=combined_id,
        cancer_type=cancer_type,
        sample_ids=tuple(all_sids),
        expression_tpm=pl.concat(expr_dfs, how="vertical"),
        clinical_annotations=pl.concat(clin_dfs, how="diagonal_relaxed"),
        tmb_scores=Some(pl.concat(tmb_dfs, how="diagonal_relaxed")) if tmb_dfs else Nothing,
        driver_mutations=Some(pl.concat(drv_dfs, how="diagonal_relaxed")) if drv_dfs else Nothing,
        cna_scores=Some(pl.concat(cna_dfs, how="diagonal_relaxed")) if cna_dfs else Nothing,
    )


def _record_from_result(res: CohortBenchmarkResult) -> dict[str, object]:
    return res.model_dump() | {"category": res.category.value}


def _attach_loco_binary_calls(
    train_cohort: MultiOmicCohort,
    train_preds: Sequence[PredictionResult],
    test_preds: Sequence[PredictionResult],
) -> list[PredictionResult]:
    """Fit binary decision thresholds strictly on `train_cohort` and attach `binary_call` to `test_preds`."""
    train_clin = train_cohort.clinical_annotations.select(["sample_id", "response_binary"])
    tr_map = {p.predictor_name: p for p in train_preds}
    calibrated: list[PredictionResult] = []

    for tp in test_preds:
        s_te = tp.predictions["score"].to_numpy().astype(np.float64)
        if tp.predictor_name in tr_map:
            joined_tr = tr_map[tp.predictor_name].predictions.join(train_clin, on="sample_id", how="inner")
            if not joined_tr.is_empty():
                th_params = fit_binary_threshold(
                    joined_tr["response_binary"].to_list(),
                    joined_tr["score"].to_list(),
                )
                calls = apply_binary_threshold(s_te.tolist(), th_params)
            else:
                calls = (s_te >= float(np.nanmean(s_te))).astype(np.int32)
        else:
            calls = (s_te >= float(np.nanmean(s_te))).astype(np.int32)

        calibrated.append(
            PredictionResult(
                predictor_name=tp.predictor_name,
                category=tp.category,
                predictions=tp.predictions.with_columns(pl.Series("binary_call", calls.tolist())),
            )
        )
    return calibrated


def _concat_samplewise_predictions(
    cohort_preds: Sequence[tuple[str, Sequence[PredictionResult]]],
) -> list[PredictionResult]:
    """Pure concatenation of peer-invariant samplewise PredictionResults with `cohort_id::` sample prefixes."""
    by_name: dict[str, list[pl.DataFrame]] = {}
    cats: dict[str, PredictorCategory] = {}
    order: list[str] = []
    for cid, preds in cohort_preds:
        pfx = f"{cid}::"
        for p in preds:
            if p.predictor_name not in by_name:
                by_name[p.predictor_name] = []
                cats[p.predictor_name] = p.category
                order.append(p.predictor_name)
            by_name[p.predictor_name].append(
                p.predictions.select(["sample_id", "score"]).with_columns(
                    pl.concat_str([pl.lit(pfx), pl.col("sample_id")]).alias("sample_id")
                )
            )
    return [
        PredictionResult(
            predictor_name=nm,
            category=cats[nm],
            predictions=pl.concat(by_name[nm], how="vertical"),
        )
        for nm in order
    ]


def _evaluate_cohort_repeated_cv(
    cohort: MultiOmicCohort,
    t_stratum: str,
    r_stratum: str,
    pooling_strategy: str,
    precomputed_samplewise: Sequence[PredictionResult] | None = None,
    n_repeats: int = 5,
    n_bootstrap: int = 1000,
    seed: int = 42,
) -> list[dict[str, object]]:
    """Run 5xK Repeated Stratified K-Fold CV on a single or combined cohort with zero validation leakage."""
    clin = cohort.clinical_annotations.filter(pl.col("response_binary").is_finite())
    sids_all = clin["sample_id"].to_list()
    y_all = clin["response_binary"].to_numpy().astype(np.float64)
    n_tot = len(sids_all)
    n_pos = int(np.sum(y_all == 1.0))
    n_neg = n_tot - n_pos
    n_splits = min(5, n_pos, n_neg)
    if n_splits < 2 or n_tot < 10:
        return []

    # Joint (cohort x response) stratification for combined pools when every cell has >= n_splits samples
    if "_source_cohort" in clin.columns:
        joint_lbls = [
            f"{sc}__{int(round(yv))}"
            for sc, yv in zip(clin["_source_cohort"].to_list(), y_all.tolist())
        ]
        _, counts = np.unique(joint_lbls, return_counts=True)
        strat_target: npt.NDArray[np.str_] | npt.NDArray[np.int32] = (
            np.asarray(joint_lbls) if int(np.min(counts)) >= n_splits else (y_all == 1.0).astype(np.int32)
        )
    else:
        strat_target = (y_all == 1.0).astype(np.int32)

    rskf = RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=n_repeats, random_state=seed)
    splits = list(rskf.split(np.zeros(n_tot), strat_target))

    # 1. Sample-wise predictors (22 predictors): raw score is peer-invariant; calibrate binary cutoff & z-scale per fold!
    sw_preds = list(precomputed_samplewise) if precomputed_samplewise is not None else compute_samplewise_predictors(cohort)
    records: list[dict[str, object]] = []

    for sw_p in sw_preds:
        # Restrict strictly to samples profiled by this predictor (e.g. TMB subset in WES-incomplete cohorts)
        p_joined = clin.select(["sample_id", "response_binary"]).join(
            sw_p.predictions.select(["sample_id", "score"]),
            on="sample_id",
            how="inner",
        ).filter(pl.col("score").is_finite())
        if len(p_joined) < 10:
            continue
        y_sub = p_joined["response_binary"].to_numpy().astype(np.float64)
        s_sub = p_joined["score"].to_numpy().astype(np.float64)
        n_pos_s = int(np.sum(y_sub == 1.0))
        n_neg_s = len(y_sub) - n_pos_s
        k_sub = min(5, n_pos_s, n_neg_s)
        if k_sub < 2:
            continue

        sub_rskf = RepeatedStratifiedKFold(n_splits=k_sub, n_repeats=n_repeats, random_state=seed)
        oof_scores = np.zeros((n_repeats, len(y_sub)), dtype=np.float64)
        oof_calls = np.zeros((n_repeats, len(y_sub)), dtype=np.int32)

        for split_idx, (tr_i, va_i) in enumerate(sub_rskf.split(s_sub, (y_sub == 1.0).astype(np.int32))):
            rep_i = split_idx // k_sub
            th = fit_binary_threshold(y_sub[tr_i].tolist(), s_sub[tr_i].tolist())
            mu_f, sd_f, _ = th
            oof_scores[rep_i, va_i] = (s_sub[va_i] - mu_f) / (sd_f if sd_f > 1e-8 else 1.0)
            oof_calls[rep_i, va_i] = apply_binary_threshold(s_sub[va_i].tolist(), th)

        match evaluate_repeated_cv_predictions(
            predictor_name=sw_p.predictor_name,
            category=sw_p.category,
            y_true=y_sub.tolist(),
            oof_scores_matrix=oof_scores,
            oof_calls_matrix=oof_calls,
            cohort_id=cohort.cohort_id,
            cancer_type=cohort.cancer_type,
            time_stratum=t_stratum,
            response_stratum=r_stratum,
            pooling_strategy=pooling_strategy,
            eval_protocol="cv",
            n_bootstrap=n_bootstrap,
            seed=seed,
        ):
            case Success(bench_res):
                records.append(_record_from_result(bench_res))
            case Failure(_):
                pass

    # 2. Reference-dependent predictors (9 predictors): fit FittedSignatureReference + threshold strictly on train fold
    sid_to_pos = {sid: idx for idx, sid in enumerate(sids_all)}
    ref_oof_scores: dict[str, npt.NDArray[np.float64]] = {}
    ref_oof_calls: dict[str, npt.NDArray[np.int32]] = {}
    ref_oof_valid: dict[str, npt.NDArray[np.bool_]] = {}
    ref_cats: dict[str, PredictorCategory] = {}

    for split_idx, (tr_i, va_i) in enumerate(splits):
        rep_i = split_idx // n_splits
        tr_sids = [sids_all[i] for i in tr_i]
        va_sids = [sids_all[i] for i in va_i]
        tr_cohort = slice_cohort_to_samples(cohort, tr_sids)
        va_cohort = slice_cohort_to_samples(cohort, va_sids)

        ref_fold: Maybe[FittedSignatureReference] = Nothing
        match fit_signature_reference([tr_cohort]):
            case Success(f_ref):
                ref_fold = Some(f_ref)
            case Failure(_):
                pass

        tr_ref_preds = {
            p.predictor_name: p
            for p in compute_reference_dependent_predictors(tr_cohort, reference=ref_fold)
        }
        va_ref_preds = compute_reference_dependent_predictors(va_cohort, reference=ref_fold)
        tr_clin_sub = clin.select(["sample_id", "response_binary"]).filter(pl.col("sample_id").is_in(tr_sids))

        for vp in va_ref_preds:
            pname = vp.predictor_name
            ref_cats[pname] = vp.category
            if pname not in ref_oof_scores:
                ref_oof_scores[pname] = np.full((n_repeats, n_tot), np.nan, dtype=np.float64)
                ref_oof_calls[pname] = np.zeros((n_repeats, n_tot), dtype=np.int32)
                ref_oof_valid[pname] = np.zeros((n_repeats, n_tot), dtype=bool)

            if pname in tr_ref_preds:
                j_tr = tr_clin_sub.join(tr_ref_preds[pname].predictions, on="sample_id", how="inner")
                th_p = (
                    fit_binary_threshold(j_tr["response_binary"].to_list(), j_tr["score"].to_list())
                    if len(j_tr) >= 4
                    else (0.0, 1.0, 0.0)
                )
            else:
                th_p = (0.0, 1.0, 0.0)

            va_s_arr = vp.predictions["score"].to_numpy().astype(np.float64)
            va_c_arr = apply_binary_threshold(va_s_arr.tolist(), th_p)
            mu_f, sd_f, _ = th_p
            va_z_arr = (va_s_arr - mu_f) / (sd_f if sd_f > 1e-8 else 1.0)

            for sid_v, z_v, c_v in zip(vp.predictions["sample_id"].to_list(), va_z_arr.tolist(), va_c_arr.tolist()):
                if sid_v in sid_to_pos and np.isfinite(z_v):
                    g_idx = sid_to_pos[sid_v]
                    ref_oof_scores[pname][rep_i, g_idx] = z_v
                    ref_oof_calls[pname][rep_i, g_idx] = int(c_v)
                    ref_oof_valid[pname][rep_i, g_idx] = True

    for pname, sc_mat in ref_oof_scores.items():
        complete_cols = np.all(ref_oof_valid[pname], axis=0)
        if int(np.sum(complete_cols)) < 10:
            continue
        y_c = y_all[complete_cols]
        if len(np.unique(y_c)) < 2:
            continue
        match evaluate_repeated_cv_predictions(
            predictor_name=pname,
            category=ref_cats[pname],
            y_true=y_c.tolist(),
            oof_scores_matrix=sc_mat[:, complete_cols],
            oof_calls_matrix=ref_oof_calls[pname][:, complete_cols],
            cohort_id=cohort.cohort_id,
            cancer_type=cohort.cancer_type,
            time_stratum=t_stratum,
            response_stratum=r_stratum,
            pooling_strategy=pooling_strategy,
            eval_protocol="cv",
            n_bootstrap=n_bootstrap,
            seed=seed,
        ):
            case Success(bench_res):
                records.append(_record_from_result(bench_res))
            case Failure(_):
                pass

    return records


def _export_benchmark_bundle(
    records: list[dict[str, object]],
    output_dir: Path,
    suffix: str = "",
) -> None:
    if not records:
        return
    results_df = pl.DataFrame(records)
    pq_path = output_dir / f"iatlas_benchmark_metrics{suffix}.parquet"
    csv_path = output_dir / f"iatlas_benchmark_metrics{suffix}.csv"
    results_df.write_parquet(pq_path)
    results_df.write_csv(csv_path)
    print(f"Saved: {pq_path} ({len(results_df)} records)")

    pre_std_cohorts = results_df.filter(
        (pl.col("time_stratum") == "Pre")
        & (pl.col("response_stratum") == "Standard")
        & (pl.col("pooling_strategy") == "cohort")
        & (~pl.col("cohort_id").str.ends_with("-Combined"))
    )
    match summarize_cross_cohort_metrics(with_display_labels(pre_std_cohorts), method="random_effects"):
        case Success(meta_df):
            meta_pq = output_dir / f"iatlas_meta_analytic_summary{suffix}.parquet"
            meta_csv = output_dir / f"iatlas_meta_analytic_summary{suffix}.csv"
            meta_df.write_parquet(meta_pq)
            meta_df.write_csv(meta_csv)
            print(f"Saved: {meta_pq} ({len(meta_df)} predictors)")
        case Failure(err):
            print(f"Failed meta-analytic summary ({suffix}): {err}")

    if suffix == "":
        match compute_cohort_predictability(results_df):
            case Success(predictability_df):
                pred_pq = output_dir / "cohort_predictability_metrics.parquet"
                pred_csv = output_dir / "cohort_predictability_metrics.csv"
                predictability_df.write_parquet(pred_pq)
                predictability_df.write_csv(pred_csv)
                print(f"Saved: {pred_pq}")
            case Failure(err):
                print(f"Failed cohort predictability: {err}")


def main() -> None:
    args = parse_args()
    repo_root = find_repo_root()
    output_dir = args.output_dir if args.output_dir.is_absolute() else repo_root / args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    cohort_list = [c.strip() for c in args.cohorts.split(",") if c.strip()]
    print("=== Starting Systematic 31-Biomarker ICB Response Benchmark ===")
    print(f"Evaluation Mode: {args.eval_mode.upper()}")

    stratum_sliced_cohorts: dict[str, dict[str, MultiOmicCohort]] = {}
    for cohort_id in cohort_list:
        match load_multi_omic_cohort(cohort_id, repo_root=repo_root, filter_baseline=False):
            case Failure(err):
                print(f"  [SKIPPED] Failed to load {cohort_id}: {err}")
                continue
            case Success(full_cohort):
                keep_expr_cols = ["sample_id", *(c for c in full_cohort.expression_tpm.columns if c in BENCHMARK_REQUIRED_GENES)]
                cohort = MultiOmicCohort(
                    cohort_id=full_cohort.cohort_id,
                    cancer_type=full_cohort.cancer_type,
                    sample_ids=full_cohort.sample_ids,
                    expression_tpm=full_cohort.expression_tpm.select(keep_expr_cols),
                    clinical_annotations=full_cohort.clinical_annotations,
                    tmb_scores=full_cohort.tmb_scores,
                    driver_mutations=full_cohort.driver_mutations,
                    cna_scores=full_cohort.cna_scores,
                )
                strata_clin = generate_combinatorial_strata(
                    cohort.clinical_annotations,
                    min_samples=args.min_samples,
                    min_class_samples=args.min_class_samples,
                )
                for skey, sclin in strata_clin.items():
                    sliced = slice_cohort_to_samples(cohort, sclin["sample_id"].to_list())
                    stratum_sliced_cohorts.setdefault(skey, {})[cohort_id] = MultiOmicCohort(
                        cohort_id=sliced.cohort_id,
                        cancer_type=sliced.cancer_type,
                        sample_ids=sliced.sample_ids,
                        expression_tpm=sliced.expression_tpm,
                        clinical_annotations=sclin,
                        tmb_scores=sliced.tmb_scores,
                        driver_mutations=sliced.driver_mutations,
                        cna_scores=sliced.cna_scores,
                    )

    # Precompute peer-invariant samplewise predictors once per (stratum, cohort)
    sw_cache: dict[str, dict[str, list[PredictionResult]]] = {
        skey: {cid: compute_samplewise_predictors(scohort) for cid, scohort in s_cohorts.items()}
        for skey, s_cohorts in stratum_sliced_cohorts.items()
    }

    # 1. 9-Trial LOCO / In-Cohort Evaluation
    if args.eval_mode in ("both", "loco", "in_cohort"):
        proto = "in_cohort" if args.eval_mode == "in_cohort" else "loco"
        loco_records: list[dict[str, object]] = []
        stratum_pred_cache: dict[str, dict[str, tuple[pl.DataFrame, list[PredictionResult]]]] = {}

        for stratum_key in sorted(stratum_sliced_cohorts.keys()):
            t_stratum, r_stratum = stratum_key.split("_", 1)
            s_cohorts = stratum_sliced_cohorts[stratum_key]
            s_sw = sw_cache[stratum_key]
            stratum_pred_cache[stratum_key] = {}
            print(f"\n=== [LOCO] Scoring Stratum {stratum_key} across {len(s_cohorts)} cohorts ===", flush=True)

            for held_out_cid, held_out_cohort in s_cohorts.items():
                ref_maybe: Maybe[FittedSignatureReference] = Nothing
                calibrated_preds: list[PredictionResult]
                if proto == "loco" and len(s_cohorts) >= 2:
                    train_cohorts = [c for cid, c in s_cohorts.items() if cid != held_out_cid]
                    match fit_signature_reference(train_cohorts):
                        case Success(fitted_ref):
                            ref_maybe = Some(fitted_ref)
                        case Failure(_):
                            pass
                    comb_tr = _concat_cohorts(train_cohorts, f"LOCO_Train__{held_out_cid}", "Pan-Cancer")
                    tr_sw = _concat_samplewise_predictions(
                        [(cid, s_sw[cid]) for cid in s_cohorts if cid != held_out_cid]
                    )
                    tr_preds = tr_sw + compute_reference_dependent_predictors(comb_tr, reference=ref_maybe)
                    raw_te_preds = s_sw[held_out_cid] + compute_reference_dependent_predictors(
                        held_out_cohort, reference=ref_maybe
                    )
                    calibrated_preds = _attach_loco_binary_calls(comb_tr, tr_preds, raw_te_preds)
                else:
                    calibrated_preds = s_sw[held_out_cid] + compute_reference_dependent_predictors(
                        held_out_cohort, reference=Nothing
                    )

                stratum_pred_cache[stratum_key][held_out_cid] = (held_out_cohort.clinical_annotations, calibrated_preds)

                for pred in calibrated_preds:
                    match evaluate_prediction(
                        prediction=pred,
                        clinical_df=held_out_cohort.clinical_annotations,
                        cohort_id=held_out_cohort.cohort_id,
                        cancer_type=held_out_cohort.cancer_type,
                        time_stratum=t_stratum,
                        response_stratum=r_stratum,
                        pooling_strategy="cohort",
                        n_bootstrap=args.n_bootstrap,
                        eval_protocol=proto,
                    ):
                        case Success(res):
                            loco_records.append(_record_from_result(res))
                        case Failure(_):
                            continue

        if args.enable_combined_pools and stratum_pred_cache:
            for pool_id, pool_spec in COMBINED_COHORT_SPECS.items():
                pool_cancer_type = str(pool_spec["cancer_type"])
                spec_cids = [str(c) for c in pool_spec["cohort_ids"]]  # type: ignore[attr-defined]

                for stratum_key in sorted(stratum_pred_cache.keys()):
                    t_stratum, r_stratum = stratum_key.split("_", 1)
                    s_cache = stratum_pred_cache[stratum_key]
                    strata_tuples: list[tuple[str, pl.DataFrame, Sequence[PredictionResult]]] = [
                        (cid, s_cache[cid][0], s_cache[cid][1])
                        for cid in spec_cids
                        if cid in s_cache
                    ]
                    if len(strata_tuples) < 2:
                        continue

                    if proto == "loco":
                        match pool_loco_predictions(strata_tuples, group_id=pool_id):
                            case Success((loco_clin, loco_preds)):
                                for p in loco_preds:
                                    match evaluate_prediction(
                                        prediction=p,
                                        clinical_df=loco_clin,
                                        cohort_id=pool_id,
                                        cancer_type=pool_cancer_type,
                                        time_stratum=t_stratum,
                                        response_stratum=r_stratum,
                                        pooling_strategy="loco_standardized",
                                        n_bootstrap=args.n_bootstrap,
                                        eval_protocol=proto,
                                    ):
                                        case Success(res):
                                            loco_records.append(_record_from_result(res))
                                        case Failure(_):
                                            continue
                            case Failure(_):
                                pass

                    for strategy in ("standardized", "raw"):
                        match pool_cohort_stratum_data(
                            strata_tuples,
                            group_id=pool_id,
                            cancer_type=pool_cancer_type,
                            standardize=(strategy == "standardized"),
                        ):
                            case Success((pooled_clin, pooled_preds)):
                                for p in pooled_preds:
                                    match evaluate_prediction(
                                        prediction=p,
                                        clinical_df=pooled_clin,
                                        cohort_id=pool_id,
                                        cancer_type=pool_cancer_type,
                                        time_stratum=t_stratum,
                                        response_stratum=r_stratum,
                                        pooling_strategy=strategy,
                                        n_bootstrap=args.n_bootstrap,
                                        eval_protocol=proto,
                                    ):
                                        case Success(res):
                                            loco_records.append(_record_from_result(res))
                                        case Failure(_):
                                            continue
                            case Failure(_):
                                continue

        _export_benchmark_bundle(loco_records, output_dir, suffix="")

    # 2. 5x5 Repeated Stratified K-Fold CV Evaluation (Individual Cohorts + Combined Pools)
    if args.eval_mode in ("both", "cv"):
        cv_records: list[dict[str, object]] = []
        for stratum_key in sorted(stratum_sliced_cohorts.keys()):
            t_stratum, r_stratum = stratum_key.split("_", 1)
            s_cohorts = stratum_sliced_cohorts[stratum_key]
            s_sw = sw_cache[stratum_key]
            print(f"\n=== [5x5 Stratified CV] Scoring Stratum {stratum_key} across {len(s_cohorts)} cohorts ===", flush=True)

            for cid, scohort in s_cohorts.items():
                cv_records.extend(
                    _evaluate_cohort_repeated_cv(
                        scohort,
                        t_stratum=t_stratum,
                        r_stratum=r_stratum,
                        pooling_strategy="cohort",
                        precomputed_samplewise=s_sw[cid],
                        n_repeats=args.cv_repeats,
                        n_bootstrap=args.n_bootstrap,
                    )
                )

            if args.enable_combined_pools:
                for pool_id, pool_spec in COMBINED_COHORT_SPECS.items():
                    pool_cancer_type = str(pool_spec["cancer_type"])
                    spec_cids = [str(c) for c in pool_spec["cohort_ids"]]  # type: ignore[attr-defined]
                    member_cohorts = [s_cohorts[c] for c in spec_cids if c in s_cohorts]
                    if len(member_cohorts) >= 2:
                        comb_cohort = _concat_cohorts(member_cohorts, pool_id, pool_cancer_type)
                        comb_sw = _concat_samplewise_predictions(
                            [(c, s_sw[c]) for c in spec_cids if c in s_sw]
                        )
                        cv_records.extend(
                            _evaluate_cohort_repeated_cv(
                                comb_cohort,
                                t_stratum=t_stratum,
                                r_stratum=r_stratum,
                                pooling_strategy="cv_pooled",
                                precomputed_samplewise=comb_sw,
                                n_repeats=args.cv_repeats,
                                n_bootstrap=args.n_bootstrap,
                            )
                        )

        _export_benchmark_bundle(cv_records, output_dir, suffix="_cv")

    print("\n=== Benchmark Pipeline Finished Successfully ===")


if __name__ == "__main__":
    main()
