#!/usr/bin/env python3
"""run_classifier_benchmark.py: Standalone CLI to train and test ICB response classifiers.

Supports:
  1. Inspecting all available classifiers (`--list-classifiers`)
  2. Training & testing ALL classifiers (`--preset all_32`, `--preset all_47`, `--preset comparators`, etc.)
  3. Training & testing ONE specific classifier (`--classifier Gene_CXCL9`)
  4. Training & testing ONE (or more) classifier(s) head-to-head against the default simple
     competitor group (`--classifier Supervised_Ayers_GEP --vs-simple`)
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import Final, Literal, Mapping, Sequence, assert_never

import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success

REPO_ROOT: Final[Path] = Path(__file__).resolve().parents[2]
for _extra_path in (
    REPO_ROOT,
    REPO_ROOT / "packages" / "tme_datasets" / "src",
    REPO_ROOT / "packages" / "tme_response" / "src",
):
    if str(_extra_path) not in sys.path:
        sys.path.insert(0, str(_extra_path))

from tme_datasets.paths import find_repo_root
from tme_response import (
    DECONV_HYBRID_PREDICTOR_ID,
    DECONV_PREDICTOR_ID,
    DEFAULT_IATLAS_COHORTS,
    DEFAULT_IATLAS_COMBINED_POOLS,
    DEFAULT_SIMPLE_COMPETITORS,
    ELASTICNET_DECONV_ID,
    RF_DECONV_ID,
    BenchmarkConfig,
    BenchmarkSuiteOutput,
    BiomarkerClassifier,
    ClassifierPreset,
    DeconvClassifierResources,
    EvaluationMode,
    MultiOmicCohort,
    StratumFilterConfig,
    build_full_classifier_catalog,
    collect_required_genes,
    compute_perturbation_resilience,
    evaluate_oof_survival_and_dca,
    get_predictor_display_label,
    load_consensus_meta42_resources,
    load_multi_omic_cohort,
    resolve_classifier_selection,
    run_loco_perturbation_benchmark,
    run_multi_stratum_benchmark,
    slice_cohorts_by_strata,
    summarize_cross_cohort_metrics,
    with_display_labels,
)

CliEvalMode = Literal["both", "loco", "repeated_cv", "holdout"]
CliPresetOption = Literal[
    "auto",
    "simple_competitors",
    "simple_with_weighted",
    "comparators",
    "supervised_panels",
    "comparators_and_supervised",
    "l2_panels",
    "elasticnet_panels",
    "rf_panels",
    "all_weighted",
    "paired_weighted",
    "all_32",
    "all_47",
]


class RunBenchmarkCliConfig(BaseModel):
    """Immutable configuration for standalone classifier training and evaluation."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    preset: CliPresetOption = "auto"
    target_classifiers: tuple[str, ...] = ()
    vs_simple: bool = False
    include_weighted_variants: bool = False
    eval_mode: CliEvalMode = "both"
    cohort_ids: tuple[str, ...] = DEFAULT_IATLAS_COHORTS
    test_cohort_ids: tuple[str, ...] = ()
    selected_strata: Maybe[tuple[str, ...]] = Nothing
    meta42_deconv_dir: Maybe[Path] = Nothing
    output_dir: Path = Path("output/classifier_benchmark")
    n_bootstrap: int = 1000
    cv_folds: int = 5
    cv_repeats: int = 5
    min_samples: int = 10
    min_class_samples: int = 3
    enable_combined_pools: bool = True
    common_sample_intersection: bool = False
    include_survival_dca: bool = True
    include_perturbations: bool = False
    perturbation_bootstrap: int = 200


def resolve_meta42_deconv_dir(explicit: Maybe[Path], repo_root: Path) -> Result[Path, str]:
    """Locate Consensus-Meta42 single-cell deconvolution reference resources if available."""
    env_data = os.environ.get("TME_DATA_DIR", "").strip()
    candidates: list[Path] = []
    match explicit:
        case Some(exp_path):
            candidates.append(exp_path if exp_path.is_absolute() else repo_root / exp_path)
        case _:
            pass

    if env_data:
        candidates.append(Path(env_data) / "output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark")
    candidates.extend([
        repo_root / "output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
        repo_root / "data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
        Path("/storage/halu/data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"),
    ])

    for cand in candidates:
        phi_3b = cand.parent / "3b_pan_cohort_unified_deconv_benchmark" / "unified_reference_phi_meta.parquet"
        frac_3c = cand / "fractions" / "raw_instaprism_Consensus-Meta42_on_PanCancer-Combined.parquet"
        if phi_3b.exists() or frac_3c.exists():
            return Success(cand)
    return Failure("Consensus-Meta42 deconvolution resources were not found on disk.")


def load_optional_deconv_resources(
    explicit_meta42_deconv: Maybe[Path],
    repo_root: Path,
) -> Maybe[DeconvClassifierResources]:
    """Load DeconvClassifierResources as `Some(...)` when present on disk, or `Nothing` otherwise."""
    return (
        resolve_meta42_deconv_dir(explicit_meta42_deconv, repo_root)
        .bind(load_consensus_meta42_resources)
        .map(lambda res: Some(res))
        .value_or(Nothing)
    )


def _infer_weight_learner(predictor_name: str) -> str:
    if predictor_name.startswith("ElasticNet_"):
        return "elasticnet"
    if predictor_name.startswith("RF_"):
        return "random_forest"
    if predictor_name.startswith("Supervised_") or predictor_name in (DECONV_PREDICTOR_ID, DECONV_HYBRID_PREDICTOR_ID):
        return "l2_ridge"
    return "fixed"


def build_catalog_dataframe(
    deconv_resources: Maybe[DeconvClassifierResources] = Nothing,
) -> pl.DataFrame:
    """Build an inspectable Polars DataFrame listing all available classifiers and metadata."""
    all_clfs = build_full_classifier_catalog(deconv_resources)
    simple_set = frozenset(DEFAULT_SIMPLE_COMPETITORS)
    rows = [
        {
            "predictor_name": clf.predictor_name,
            "display_label": get_predictor_display_label(clf.predictor_name),
            "weight_learner": _infer_weight_learner(clf.predictor_name),
            "category": clf.category.value,
            "modality": clf.required_modality,
            "n_required_genes": len(clf.required_genes),
            "in_simple_competitors": clf.predictor_name in simple_set,
        }
        for clf in all_clfs
    ]
    return pl.DataFrame(rows)


def resolve_cli_classifiers(
    config: RunBenchmarkCliConfig,
    repo_root: Path,
) -> Result[tuple[BiomarkerClassifier, ...], str]:
    """Resolve the active classifier tuple from CLI flags (`--preset`, `--classifier`, `-w`, `--vs-simple`)."""
    deconv_ids = {
        DECONV_PREDICTOR_ID,
        DECONV_HYBRID_PREDICTOR_ID,
        ELASTICNET_DECONV_ID,
        RF_DECONV_ID,
    }
    deconv_presets = (
        "auto",
        "all_32",
        "all_47",
        "elasticnet_panels",
        "rf_panels",
        "all_weighted",
        "paired_weighted",
    )
    needs_deconv_attempt = (
        config.preset in deconv_presets
        or any(name in deconv_ids for name in config.target_classifiers)
    )
    deconv_maybe: Maybe[DeconvClassifierResources] = (
        load_optional_deconv_resources(config.meta42_deconv_dir, repo_root)
        if needs_deconv_attempt
        else Nothing
    )

    effective_preset: ClassifierPreset
    match config.preset:
        case "auto":
            effective_preset = "all_32" if isinstance(deconv_maybe, Some) else "comparators"
        case "simple_competitors":
            effective_preset = "simple_competitors"
        case "simple_with_weighted":
            effective_preset = "simple_with_weighted"
        case "comparators":
            effective_preset = "comparators"
        case "supervised_panels":
            effective_preset = "supervised_panels"
        case "comparators_and_supervised":
            effective_preset = "comparators_and_supervised"
        case "l2_panels":
            effective_preset = "l2_panels"
        case "elasticnet_panels":
            effective_preset = "elasticnet_panels"
        case "rf_panels":
            effective_preset = "rf_panels"
        case "all_weighted":
            effective_preset = "all_weighted"
        case "paired_weighted":
            effective_preset = "paired_weighted"
        case "all_32":
            effective_preset = "all_32"
        case "all_47":
            effective_preset = "all_47"
        case _ as unreachable:
            assert_never(unreachable)

    return resolve_classifier_selection(
        preset=effective_preset,
        target_names=config.target_classifiers,
        include_simple_competitors=config.vs_simple,
        include_weighted_variants=config.include_weighted_variants,
        deconv_resources=deconv_maybe,
    )


def load_trimmed_cohorts(
    cohort_ids: Sequence[str],
    required_genes: frozenset[str],
    repo_root: Path,
) -> tuple[MultiOmicCohort, ...]:
    """Load requested cohorts and trim expression matrices strictly to `required_genes`."""
    loaded: list[MultiOmicCohort] = []
    for cid in cohort_ids:
        match load_multi_omic_cohort(cid, repo_root=repo_root, filter_baseline=False):
            case Failure(err):
                print(f"  [SKIPPED] Could not load '{cid}': {err}", flush=True)
            case Success(full_cohort):
                keep_cols = [
                    "sample_id",
                    *(c for c in full_cohort.expression_tpm.columns if c in required_genes),
                ]
                loaded.append(
                    MultiOmicCohort(
                        cohort_id=full_cohort.cohort_id,
                        cancer_type=full_cohort.cancer_type,
                        sample_ids=full_cohort.sample_ids,
                        expression_tpm=full_cohort.expression_tpm.select(keep_cols)
                        if required_genes
                        else full_cohort.expression_tpm,
                        clinical_annotations=full_cohort.clinical_annotations,
                        tmb_scores=full_cohort.tmb_scores,
                        driver_mutations=full_cohort.driver_mutations,
                        cna_scores=full_cohort.cna_scores,
                    )
                )
    return tuple(loaded)


def format_leaderboard_summary(metrics_df: pl.DataFrame) -> Result[pl.DataFrame, str]:
    """Compute a concise ranked cross-cohort leaderboard across all 8 evaluation metrics."""
    pre_std = metrics_df.filter(
        (pl.col("time_stratum") == "Pre") & (pl.col("response_stratum") == "Standard")
    )
    source_df = pre_std if not pre_std.is_empty() else metrics_df
    return summarize_cross_cohort_metrics(with_display_labels(source_df), method="random_effects").map(
        lambda df: df.select([
            c
            for c in (
                "predictor_name",
                "predictor_display",
                "roc_mean",
                "pr_mean",
                "mcc_mean",
                "f2_mean",
                "recall_mean",
                "precision_mean",
                "accuracy_mean",
                "brier_mean",
                "n_cohorts",
            )
            if c in df.columns
        ]).with_columns([
            pl.col(col).round(3)
            for col in (
                "roc_mean",
                "pr_mean",
                "mcc_mean",
                "f2_mean",
                "recall_mean",
                "precision_mean",
                "accuracy_mean",
                "brier_mean",
            )
            if col in df.columns
        ])
    )


def _export_suite_artifacts(
    suite: BenchmarkSuiteOutput,
    raw_cohort_map: Mapping[str, MultiOmicCohort],
    output_dir: Path,
    suffix: str,
    enable_combined_pools: bool,
    include_survival_dca: bool,
) -> tuple[Path, ...]:
    """Write benchmark metrics, meta-analytic summaries, predictability, and survival/DCA tables."""
    saved: list[Path] = []
    pq_path = output_dir / f"benchmark_metrics{suffix}.parquet"
    csv_path = output_dir / f"benchmark_metrics{suffix}.csv"
    suite.metrics_df.write_parquet(pq_path)
    suite.metrics_df.write_csv(csv_path)
    saved.append(pq_path)
    print(f"Saved: {pq_path} ({len(suite.metrics_df)} evaluation rows)", flush=True)

    match suite.meta_summary_df:
        case Some(meta_df):
            meta_pq = output_dir / f"meta_analytic_summary{suffix}.parquet"
            meta_df.write_parquet(meta_pq)
            meta_df.write_csv(output_dir / f"meta_analytic_summary{suffix}.csv")
            saved.append(meta_pq)
            print(f"Saved: {meta_pq} ({len(meta_df)} predictors)", flush=True)
        case _:
            match format_leaderboard_summary(suite.metrics_df):
                case Success(fallback_meta):
                    meta_pq = output_dir / f"meta_analytic_summary{suffix}.parquet"
                    fallback_meta.write_parquet(meta_pq)
                    fallback_meta.write_csv(output_dir / f"meta_analytic_summary{suffix}.csv")
                    saved.append(meta_pq)
                case Failure(_):
                    pass

    if suffix == "":
        match suite.predictability_df:
            case Some(pred_df):
                pred_pq = output_dir / "cohort_predictability_metrics.parquet"
                pred_df.write_parquet(pred_pq)
                pred_df.write_csv(output_dir / "cohort_predictability_metrics.csv")
                saved.append(pred_pq)
                print(f"Saved: {pred_pq}", flush=True)
            case _:
                pass

    oof_pre = suite.out_of_fold_predictions.get("Pre_Standard", {})
    if include_survival_dca and oof_pre:
        pool_tuples = (
            tuple((s.pool_id, s.cancer_type, s.member_cohort_ids) for s in DEFAULT_IATLAS_COMBINED_POOLS)
            if enable_combined_pools
            else ()
        )
        surv_df, dca_df = evaluate_oof_survival_and_dca(
            raw_cohorts=raw_cohort_map,
            oof_predictions_by_cohort=oof_pre,
            combined_pools=pool_tuples,
            n_bootstrap=500,
        )
        if not surv_df.is_empty():
            surv_pq = output_dir / f"survival_benchmark_metrics{suffix}.parquet"
            surv_df.write_parquet(surv_pq)
            surv_df.write_csv(output_dir / f"survival_benchmark_metrics{suffix}.csv")
            saved.append(surv_pq)
            print(f"Saved: {surv_pq} ({len(surv_df)} survival records)", flush=True)
        if not dca_df.is_empty():
            dca_pq = output_dir / f"dca_benchmark_metrics{suffix}.parquet"
            dca_df.write_parquet(dca_pq)
            dca_df.write_csv(output_dir / f"dca_benchmark_metrics{suffix}.csv")
            saved.append(dca_pq)
            print(f"Saved: {dca_pq} ({len(dca_df)} DCA records)", flush=True)

    match format_leaderboard_summary(suite.metrics_df):
        case Success(board_df):
            label = suffix.lstrip("_").upper() if suffix else "LOCO"
            print(f"\n--- Cross-Cohort Meta-Analytic Leaderboard ({label}) ---", flush=True)
            with pl.Config(tbl_rows=60, tbl_cols=12, tbl_width_chars=140):
                print(board_df, flush=True)
        case Failure(_):
            pass

    return tuple(saved)


def execute_benchmark_cli(
    config: RunBenchmarkCliConfig,
    cohorts: Sequence[MultiOmicCohort],
    classifiers: Sequence[BiomarkerClassifier],
    holdout_test_cohorts: Maybe[Sequence[MultiOmicCohort]] = Nothing,
) -> Result[tuple[Path, ...], str]:
    """Execute the configured out-of-sample benchmark modes on pre-loaded `MultiOmicCohort` objects."""
    if not cohorts:
        return Failure("No valid training/evaluation cohorts loaded.")
    if not classifiers:
        return Failure("No classifiers selected for evaluation.")

    config.output_dir.mkdir(parents=True, exist_ok=True)
    stratum_cfg = StratumFilterConfig(
        min_samples=config.min_samples,
        min_class_samples=config.min_class_samples,
        selected_strata=config.selected_strata,
    )
    cohort_map = {c.cohort_id: c for c in cohorts}
    saved_paths: list[Path] = []

    if config.eval_mode == "holdout":
        match holdout_test_cohorts:
            case Some(te_seq) if len(te_seq) > 0:
                te_map = {c.cohort_id: c for c in te_seq}
                holdout_cfg = BenchmarkConfig(
                    mode=EvaluationMode.HOLDOUT,
                    n_bootstrap=config.n_bootstrap,
                    enable_combined_pools=config.enable_combined_pools,
                    common_sample_intersection=config.common_sample_intersection,
                )
                return run_multi_stratum_benchmark(
                    raw_cohorts=cohorts,
                    classifiers=classifiers,
                    config=holdout_cfg,
                    stratum_config=stratum_cfg,
                    holdout_test_cohorts=Some(te_seq),
                    verbose=True,
                ).map(
                    lambda suite: _export_suite_artifacts(
                        suite,
                        raw_cohort_map=te_map,
                        output_dir=config.output_dir,
                        suffix="_holdout",
                        enable_combined_pools=config.enable_combined_pools,
                        include_survival_dca=config.include_survival_dca,
                    )
                )
            case _:
                return Failure("Holdout mode requires non-empty `--test-cohorts` disjoint from `--cohorts`.")

    if config.eval_mode in ("both", "loco"):
        loco_cfg = BenchmarkConfig(
            mode=EvaluationMode.LOCO,
            n_bootstrap=config.n_bootstrap,
            enable_combined_pools=config.enable_combined_pools,
            common_sample_intersection=config.common_sample_intersection,
        )
        match run_multi_stratum_benchmark(
            raw_cohorts=cohorts,
            classifiers=classifiers,
            config=loco_cfg,
            stratum_config=stratum_cfg,
            verbose=True,
        ):
            case Failure(err):
                return Failure(f"LOCO benchmark failed: {err}")
            case Success(loco_suite):
                saved_paths.extend(
                    _export_suite_artifacts(
                        loco_suite,
                        raw_cohort_map=cohort_map,
                        output_dir=config.output_dir,
                        suffix="",
                        enable_combined_pools=config.enable_combined_pools,
                        include_survival_dca=config.include_survival_dca,
                    )
                )

    if config.eval_mode in ("both", "repeated_cv"):
        cv_cfg = BenchmarkConfig(
            mode=EvaluationMode.REPEATED_CV,
            n_bootstrap=config.n_bootstrap,
            cv_folds=config.cv_folds,
            cv_repeats=config.cv_repeats,
            enable_combined_pools=config.enable_combined_pools,
            common_sample_intersection=config.common_sample_intersection,
        )
        match run_multi_stratum_benchmark(
            raw_cohorts=cohorts,
            classifiers=classifiers,
            config=cv_cfg,
            stratum_config=stratum_cfg,
            verbose=True,
        ):
            case Failure(err):
                return Failure(f"Repeated CV benchmark failed: {err}")
            case Success(cv_suite):
                saved_paths.extend(
                    _export_suite_artifacts(
                        cv_suite,
                        raw_cohort_map=cohort_map,
                        output_dir=config.output_dir,
                        suffix="_cv",
                        enable_combined_pools=config.enable_combined_pools,
                        include_survival_dca=False,
                    )
                )

    if config.include_perturbations:
        sliced_pre = slice_cohorts_by_strata(
            cohorts,
            config=StratumFilterConfig(
                min_samples=config.min_samples,
                min_class_samples=config.min_class_samples,
                selected_strata=Some(("Pre_Standard",)),
            ),
        ).get("Pre_Standard", ())
        if len(sliced_pre) >= 2:
            match run_loco_perturbation_benchmark(
                cohorts=sliced_pre,
                classifiers=classifiers,
                sweep_config=Nothing,
                n_bootstrap=config.perturbation_bootstrap,
            ):
                case Success(pert_df):
                    pert_pq = config.output_dir / "perturbation_benchmark_metrics.parquet"
                    pert_df.write_parquet(pert_pq)
                    pert_df.write_csv(config.output_dir / "perturbation_benchmark_metrics.csv")
                    saved_paths.append(pert_pq)
                    print(f"Saved: {pert_pq} ({len(pert_df)} perturbation records)", flush=True)
                    match compute_perturbation_resilience(pert_df):
                        case Success(resil_df):
                            resil_pq = config.output_dir / "perturbation_resilience_metrics.parquet"
                            resil_df.write_parquet(resil_pq)
                            resil_df.write_csv(config.output_dir / "perturbation_resilience_metrics.csv")
                            saved_paths.append(resil_pq)
                            print(f"Saved: {resil_pq}", flush=True)
                        case Failure(_):
                            pass
                case Failure(err):
                    return Failure(f"LOCO perturbation sweep failed: {err}")

    return Success(tuple(saved_paths))


def build_arg_parser() -> argparse.ArgumentParser:
    """Build command-line argument parser for `run_classifier_benchmark.py`."""
    parser = argparse.ArgumentParser(
        description=(
            "Train and evaluate ICB response classifiers out-of-sample (all classifiers, "
            "a single classifier, or one classifier vs. the default simple competitor group)."
        )
    )
    parser.add_argument(
        "--list-classifiers",
        action="store_true",
        default=False,
        help="Print all available classifier IDs, categories, modalities, and simple-competitor membership, then exit.",
    )
    parser.add_argument(
        "--preset",
        type=str,
        choices=[
            "auto",
            "simple_competitors",
            "simple_with_weighted",
            "comparators",
            "supervised_panels",
            "comparators_and_supervised",
            "l2_panels",
            "elasticnet_panels",
            "rf_panels",
            "all_weighted",
            "paired_weighted",
            "all_32",
            "all_47",
        ],
        default="auto",
        help=(
            "Classifier family preset when --classifier is omitted (e.g. 'paired_weighted' for unweighted vs. "
            "L2/ElasticNet/RF side-by-side, or 'simple_with_weighted' for fast simple markers + weighted panels)."
        ),
    )
    parser.add_argument(
        "-c",
        "--classifier",
        type=str,
        default="",
        help="Specific predictor_name (or comma-separated list) to train and test (e.g. 'Ayers_GEP' or 'ElasticNet_IMPRES').",
    )
    parser.add_argument(
        "-w",
        "--include-weighted-variants",
        action="store_true",
        default=False,
        help="Automatically include the L2 (Supervised_*), ElasticNet (ElasticNet_*), and Random Forest (RF_*) weighted variants of --classifier.",
    )
    parser.add_argument(
        "--vs-simple",
        action="store_true",
        default=False,
        help="Include the default 8-biomarker simple competitor group (TMB, PD-L1, PD-1, CD8A, CXCL9, CYT, IFNG-6, GEP) alongside --classifier.",
    )
    parser.add_argument(
        "--eval-mode",
        type=str,
        choices=["both", "loco", "cv", "repeated_cv", "holdout"],
        default="both",
        help="Out-of-sample protocol: 'loco', 'repeated_cv' (alias 'cv'), 'both' (default), or 'holdout'.",
    )
    parser.add_argument(
        "--cohorts",
        type=str,
        default=",".join(DEFAULT_IATLAS_COHORTS),
        help="Comma-separated cohort IDs (or training cohorts when --eval-mode holdout).",
    )
    parser.add_argument(
        "--test-cohorts",
        type=str,
        default="",
        help="Comma-separated held-out test cohort IDs (required when --eval-mode holdout).",
    )
    parser.add_argument(
        "--strata",
        type=str,
        default="",
        help="Optional comma-separated clinical strata (e.g. 'Pre_Standard,Pre_Extreme'; empty = all valid strata).",
    )
    parser.add_argument(
        "--meta42-deconv-dir",
        type=Path,
        default=None,
        help="Optional Consensus-Meta42 deconvolution directory path for Deconvolution_Inference_Our resources.",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=Path("output/classifier_benchmark"),
        help="Output directory for .parquet and .csv benchmark results (default: output/classifier_benchmark).",
    )
    parser.add_argument(
        "--n-bootstrap",
        type=int,
        default=1000,
        help="Bootstrap iterations for 95%% CIs and empirical p-values (default: 1000).",
    )
    parser.add_argument(
        "--cv-folds",
        type=int,
        default=5,
        help="Folds K for Repeated Stratified K-Fold CV (default: 5).",
    )
    parser.add_argument(
        "--cv-repeats",
        type=int,
        default=5,
        help="Repeats R for Repeated Stratified K-Fold CV (default: 5).",
    )
    parser.add_argument(
        "--min-samples",
        type=int,
        default=10,
        help="Minimum annotated samples per clinical stratum (default: 10).",
    )
    parser.add_argument(
        "--min-class-samples",
        type=int,
        default=3,
        help="Minimum samples per binary response class (default: 3).",
    )
    parser.add_argument(
        "--enable-combined-pools",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Evaluate combined disease and pan-cancer cohort pools (default: True).",
    )
    parser.add_argument(
        "--common-sample-intersection",
        action="store_true",
        default=False,
        help="Restrict each cohort to samples jointly covered across every active classifier.",
    )
    parser.add_argument(
        "--include-survival-dca",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Evaluate out-of-sample OS/PFS survival (C-index, Cox HR) and DCA net benefit (default: True).",
    )
    parser.add_argument(
        "--include-perturbations",
        action="store_true",
        default=False,
        help="Also run LOCO perturbation sweeps (jitter, dropout, dilution, label_noise) and resilience index.",
    )
    parser.add_argument(
        "--perturbation-bootstrap",
        type=int,
        default=200,
        help="Bootstrap iterations per perturbation level when --include-perturbations is set (default: 200).",
    )
    return parser


def _parse_eval_mode(raw: str) -> CliEvalMode:
    if raw == "loco":
        return "loco"
    if raw in ("cv", "repeated_cv"):
        return "repeated_cv"
    if raw == "holdout":
        return "holdout"
    return "both"


def _parse_preset(raw: str) -> CliPresetOption:
    match raw:
        case "simple_competitors":
            return "simple_competitors"
        case "simple_with_weighted":
            return "simple_with_weighted"
        case "comparators":
            return "comparators"
        case "supervised_panels":
            return "supervised_panels"
        case "comparators_and_supervised":
            return "comparators_and_supervised"
        case "l2_panels":
            return "l2_panels"
        case "elasticnet_panels":
            return "elasticnet_panels"
        case "rf_panels":
            return "rf_panels"
        case "all_weighted":
            return "all_weighted"
        case "paired_weighted":
            return "paired_weighted"
        case "all_32":
            return "all_32"
        case "all_47":
            return "all_47"
        case _:
            return "auto"


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint returning POSIX exit status."""
    args = build_arg_parser().parse_args(argv)
    repo_root = find_repo_root()
    meta42_deconv_maybe: Maybe[Path] = (
        Some(args.meta42_deconv_dir) if args.meta42_deconv_dir is not None else Nothing
    )

    if args.list_classifiers:
        deconv_opt = load_optional_deconv_resources(meta42_deconv_maybe, repo_root)
        catalog_df = build_catalog_dataframe(deconv_opt)
        print("=== Registered tme_response Benchmark Classifiers ===", flush=True)
        with pl.Config(tbl_rows=140, tbl_cols=10, tbl_width_chars=150):
            print(catalog_df, flush=True)
        print(f"\nDefault Simple Competitor Group ({len(DEFAULT_SIMPLE_COMPETITORS)}):", flush=True)
        print("  " + ", ".join(DEFAULT_SIMPLE_COMPETITORS), flush=True)
        return 0

    strata_tuple = tuple(s.strip() for s in args.strata.split(",") if s.strip())
    selected_strata: Maybe[tuple[str, ...]] = Some(strata_tuple) if strata_tuple else Nothing
    out_dir = args.output_dir if args.output_dir.is_absolute() else repo_root / args.output_dir

    cfg = RunBenchmarkCliConfig(
        preset=_parse_preset(str(args.preset)),
        target_classifiers=tuple(c.strip() for c in str(args.classifier).split(",") if c.strip()),
        vs_simple=bool(args.vs_simple),
        include_weighted_variants=bool(args.include_weighted_variants),
        eval_mode=_parse_eval_mode(str(args.eval_mode)),
        cohort_ids=tuple(c.strip() for c in str(args.cohorts).split(",") if c.strip()),
        test_cohort_ids=tuple(c.strip() for c in str(args.test_cohorts).split(",") if c.strip()),
        selected_strata=selected_strata,
        meta42_deconv_dir=meta42_deconv_maybe,
        output_dir=out_dir,
        n_bootstrap=int(args.n_bootstrap),
        cv_folds=int(args.cv_folds),
        cv_repeats=int(args.cv_repeats),
        min_samples=int(args.min_samples),
        min_class_samples=int(args.min_class_samples),
        enable_combined_pools=bool(args.enable_combined_pools),
        common_sample_intersection=bool(args.common_sample_intersection),
        include_survival_dca=bool(args.include_survival_dca),
        include_perturbations=bool(args.include_perturbations),
        perturbation_bootstrap=int(args.perturbation_bootstrap),
    )

    match resolve_cli_classifiers(cfg, repo_root):
        case Failure(err):
            print(f"Classifier selection error: {err}", file=sys.stderr)
            return 1
        case Success(classifiers):
            pass

    req_genes = collect_required_genes(classifiers)
    cohorts = load_trimmed_cohorts(cfg.cohort_ids, req_genes, repo_root)
    holdout_maybe: Maybe[Sequence[MultiOmicCohort]] = (
        Some(load_trimmed_cohorts(cfg.test_cohort_ids, req_genes, repo_root))
        if cfg.eval_mode == "holdout" and cfg.test_cohort_ids
        else Nothing
    )

    names_preview = ", ".join(c.predictor_name for c in classifiers[:6])
    more_tag = f" (+{len(classifiers) - 6} more)" if len(classifiers) > 6 else ""
    print(
        f"=== Running Classifier Benchmark: {len(classifiers)} classifier(s) [{names_preview}{more_tag}] "
        f"| Mode: {cfg.eval_mode.upper()} ===",
        flush=True,
    )

    match execute_benchmark_cli(cfg, cohorts, classifiers, holdout_test_cohorts=holdout_maybe):
        case Failure(err):
            print(f"Benchmark execution failed: {err}", file=sys.stderr)
            return 1
        case Success(paths):
            print(f"\n=== Benchmark Complete ({len(paths)} primary artifacts saved to {cfg.output_dir}) ===", flush=True)
            return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
