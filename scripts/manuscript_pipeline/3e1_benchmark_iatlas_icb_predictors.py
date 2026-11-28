#!/usr/bin/env python3
"""3e1_benchmark_iatlas_icb_predictors.py: Unified Out-of-Sample Benchmark CLI for ICB Biomarkers.

Thin imperative shell delegating all cross-validation (`LOCO`, `5x5 Repeated Stratified K-Fold CV`,
or explicit `Holdout`), 7-metric evaluation, OS/PFS survival, and precalibrated Decision Curve Analysis
to `tme_response.run_multi_stratum_benchmark` and `tme_response.evaluate_oof_survival_and_dca`.
Every biomarker in the selected classifier list is fitted strictly on training splits and evaluated
strictly on disjoint held-out splits (in-sample evaluation is banned).
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import Mapping, Sequence

import polars as pl
from returns.maybe import Maybe, Some
from returns.result import Failure, Result, Success

REPO_ROOT = Path(__file__).resolve().parents[2]
for extra_path in (
    REPO_ROOT,
    REPO_ROOT / "packages" / "tme_datasets" / "src",
    REPO_ROOT / "packages" / "tme_response" / "src",
):
    if str(extra_path) not in sys.path:
        sys.path.insert(0, str(extra_path))

from tme_datasets.paths import find_repo_root
from tme_response import (
    DEFAULT_IATLAS_COHORTS,
    DEFAULT_IATLAS_COMBINED_POOLS,
    BenchmarkConfig,
    BenchmarkSuiteOutput,
    BiomarkerClassifier,
    DeconvClassifierResources,
    EvaluationMode,
    MultiOmicCohort,
    StratumFilterConfig,
    build_all_32_classifiers,
    build_all_47_classifiers,
    build_comparator_classifiers,
    build_supervised_panel_classifiers,
    collect_required_genes,
    evaluate_oof_survival_and_dca,
    generate_combinatorial_strata,
    load_consensus_meta42_resources,
    load_multi_omic_cohort,
    run_multi_stratum_benchmark,
    select_classifiers_by_name,
)

COMBINED_COHORT_SPECS: dict[str, dict[str, object]] = {
    spec.pool_id: {
        "cancer_type": spec.cancer_type,
        "cohort_ids": list(spec.member_cohort_ids),
    }
    for spec in DEFAULT_IATLAS_COMBINED_POOLS
}

__all__ = [
    "COMBINED_COHORT_SPECS",
    "DEFAULT_IATLAS_COHORTS",
    "generate_combinatorial_strata",
    "main",
    "resolve_stage3c_dir",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Benchmark ICB response classifiers via tme_response strict train/test engine."
    )
    parser.add_argument(
        "--cohorts",
        type=str,
        default=",".join(DEFAULT_IATLAS_COHORTS),
        help="Comma-separated list of cohort IDs (or training cohorts when --eval-mode holdout).",
    )
    parser.add_argument(
        "--test-cohorts",
        type=str,
        default="",
        help="Comma-separated held-out test cohort IDs (required when --eval-mode holdout).",
    )
    parser.add_argument(
        "--eval-mode",
        type=str,
        choices=["both", "loco", "cv", "repeated_cv", "holdout"],
        default="both",
        help="Out-of-sample protocol: 'both' runs 9-trial LOCO and 5x5 Stratified CV (default).",
    )
    parser.add_argument(
        "--classifier-preset",
        type=str,
        choices=[
            "comparators",
            "all_32",
            "supervised_panels",
            "comparators_and_supervised",
            "all_32_and_supervised",
        ],
        default="comparators",
        help="Classifier family preset from tme_response.classifiers (default: 31 comparators).",
    )
    parser.add_argument(
        "--stage3c-dir",
        type=Path,
        default=Path("data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"),
        help="Stage 3c directory (adjacent to Stage 3b unified_reference_phi_meta.parquet) for all_32 presets.",
    )
    parser.add_argument(
        "--predictors",
        type=str,
        default="",
        help="Optional comma-separated subset of predictor_name IDs to run.",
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
        help="Bootstrap resamples for 95%% confidence intervals (default: 1000).",
    )
    parser.add_argument(
        "--cv-repeats",
        type=int,
        default=5,
        help="Repeats for Repeated Stratified K-Fold CV (default: 5).",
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
        help="Enable combined cancer-type and pan-cancer cohort pools (default: True).",
    )
    parser.add_argument(
        "--common-sample-intersection",
        action="store_true",
        default=False,
        help="Restrict each cohort to the exact sample intersection covered across all active classifiers.",
    )
    parser.add_argument(
        "--include-survival-dca",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Export out-of-sample survival (OS/PFS) and precalibrated DCA parquets from LOCO/Holdout OOF predictions.",
    )
    return parser.parse_args()


def resolve_stage3c_dir(explicit: Path, repo_root: Path) -> Result[Path, str]:
    """Locate Stage 3c/3b deconvolution reference directory without hardcoded personal paths."""
    env_data = os.environ.get("TME_DATA_DIR", "").strip()
    candidates: list[Path] = [
        explicit if explicit.is_absolute() else repo_root / explicit,
        repo_root / "output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
        repo_root / "data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
    ]
    if env_data:
        candidates.insert(
            1, Path(env_data) / "output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"
        )
    candidates.append(Path("/storage/halu/data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"))

    for cand in candidates:
        phi_3b = cand.parent / "3b_pan_cohort_unified_deconv_benchmark" / "unified_reference_phi_meta.parquet"
        frac_3c = cand / "fractions" / "raw_instaprism_Consensus-Meta42_on_PanCancer-Combined.parquet"
        if phi_3b.exists() or frac_3c.exists():
            return Success(cand)
    return Failure(f"Could not locate Stage 3b/3c Consensus-Meta42 resources near {explicit}")


def _load_deconv_for_preset(explicit: Path, repo_root: Path) -> Result[DeconvClassifierResources, str]:
    return resolve_stage3c_dir(explicit, repo_root).bind(load_consensus_meta42_resources)


def _resolve_classifiers(
    preset: str,
    predictors_csv: str,
    stage3c_dir: Path,
    repo_root: Path,
) -> Result[tuple[BiomarkerClassifier, ...], str]:
    match preset:
        case "comparators":
            base_res: Result[tuple[BiomarkerClassifier, ...], str] = Success(build_comparator_classifiers())
        case "supervised_panels":
            base_res = Success(build_supervised_panel_classifiers())
        case "comparators_and_supervised":
            base_res = Success((*build_comparator_classifiers(), *build_supervised_panel_classifiers()))
        case "all_32":
            base_res = _load_deconv_for_preset(stage3c_dir, repo_root).map(build_all_32_classifiers)
        case "all_32_and_supervised":
            base_res = _load_deconv_for_preset(stage3c_dir, repo_root).map(build_all_47_classifiers)
        case other:
            return Failure(f"Unsupported classifier preset: '{other}'.")

    if not predictors_csv.strip():
        return base_res
    names = [p.strip() for p in predictors_csv.split(",") if p.strip()]
    return base_res.bind(lambda clfs: select_classifiers_by_name(clfs, names))


def _load_trimmed_cohorts(
    cohort_ids: Sequence[str],
    required_genes: frozenset[str],
    repo_root: Path,
) -> list[MultiOmicCohort]:
    loaded: list[MultiOmicCohort] = []
    for cid in cohort_ids:
        match load_multi_omic_cohort(cid, repo_root=repo_root, filter_baseline=False):
            case Failure(err):
                print(f"  [SKIPPED] Failed to load {cid}: {err}", flush=True)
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
    return loaded


def _export_suite_bundle(
    suite: BenchmarkSuiteOutput,
    raw_cohort_map: Mapping[str, MultiOmicCohort],
    output_dir: Path,
    suffix: str,
    enable_combined_pools: bool,
    include_survival_dca: bool,
) -> None:
    pq_path = output_dir / f"iatlas_benchmark_metrics{suffix}.parquet"
    csv_path = output_dir / f"iatlas_benchmark_metrics{suffix}.csv"
    suite.metrics_df.write_parquet(pq_path)
    suite.metrics_df.write_csv(csv_path)
    print(f"Saved: {pq_path} ({len(suite.metrics_df)} records)", flush=True)

    match suite.meta_summary_df:
        case Some(meta_df):
            meta_pq = output_dir / f"iatlas_meta_analytic_summary{suffix}.parquet"
            meta_df.write_parquet(meta_pq)
            meta_df.write_csv(output_dir / f"iatlas_meta_analytic_summary{suffix}.csv")
            print(f"Saved: {meta_pq} ({len(meta_df)} predictors)", flush=True)
        case _:
            pass

    if suffix == "":
        match suite.predictability_df:
            case Some(pred_df):
                pred_pq = output_dir / "cohort_predictability_metrics.parquet"
                pred_df.write_parquet(pred_pq)
                pred_df.write_csv(output_dir / "cohort_predictability_metrics.csv")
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
            print(f"Saved: {surv_pq} ({len(surv_df)} records)", flush=True)
        if not dca_df.is_empty():
            dca_pq = output_dir / f"dca_benchmark_metrics{suffix}.parquet"
            dca_df.write_parquet(dca_pq)
            dca_df.write_csv(output_dir / f"dca_benchmark_metrics{suffix}.csv")
            print(f"Saved: {dca_pq} ({len(dca_df)} records)", flush=True)


def main() -> None:
    args = parse_args()
    repo_root = find_repo_root()
    output_dir = args.output_dir if args.output_dir.is_absolute() else repo_root / args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    match _resolve_classifiers(args.classifier_preset, args.predictors, args.stage3c_dir, repo_root):
        case Failure(err):
            print(f"Classifier configuration error: {err}", file=sys.stderr)
            sys.exit(1)
        case Success(classifiers):
            pass

    req_genes = collect_required_genes(classifiers)
    cohort_ids = [c.strip() for c in args.cohorts.split(",") if c.strip()]
    cohorts = _load_trimmed_cohorts(cohort_ids, req_genes, repo_root)
    cohort_map = {c.cohort_id: c for c in cohorts}

    stratum_cfg = StratumFilterConfig(
        min_samples=args.min_samples,
        min_class_samples=args.min_class_samples,
    )

    print(
        f"=== Starting Unified tme_response Benchmark ({len(classifiers)} Classifiers | Mode: {args.eval_mode.upper()}) ===",
        flush=True,
    )

    if args.eval_mode == "holdout":
        test_ids = [c.strip() for c in args.test_cohorts.split(",") if c.strip()]
        loaded_tests = _load_trimmed_cohorts(test_ids, req_genes, repo_root)
        test_map = {c.cohort_id: c for c in loaded_tests}
        test_cohorts: Maybe[Sequence[MultiOmicCohort]] = Some(loaded_tests)
        holdout_cfg = BenchmarkConfig(
            mode=EvaluationMode.HOLDOUT,
            n_bootstrap=args.n_bootstrap,
            enable_combined_pools=args.enable_combined_pools,
            common_sample_intersection=bool(args.common_sample_intersection),
        )
        match run_multi_stratum_benchmark(
            raw_cohorts=cohorts,
            classifiers=classifiers,
            config=holdout_cfg,
            stratum_config=stratum_cfg,
            holdout_test_cohorts=test_cohorts,
            verbose=True,
        ):
            case Failure(err):
                print(f"Holdout benchmark failed: {err}", file=sys.stderr)
                sys.exit(1)
            case Success(suite):
                _export_suite_bundle(
                    suite,
                    raw_cohort_map=test_map,
                    output_dir=output_dir,
                    suffix="_holdout",
                    enable_combined_pools=bool(args.enable_combined_pools),
                    include_survival_dca=bool(args.include_survival_dca),
                )
        return

    if args.eval_mode in ("both", "loco"):
        loco_cfg = BenchmarkConfig(
            mode=EvaluationMode.LOCO,
            n_bootstrap=args.n_bootstrap,
            enable_combined_pools=args.enable_combined_pools,
            common_sample_intersection=bool(args.common_sample_intersection),
        )
        match run_multi_stratum_benchmark(
            raw_cohorts=cohorts,
            classifiers=classifiers,
            config=loco_cfg,
            stratum_config=stratum_cfg,
            verbose=True,
        ):
            case Failure(err):
                print(f"LOCO benchmark failed: {err}", file=sys.stderr)
                sys.exit(1)
            case Success(loco_suite):
                _export_suite_bundle(
                    loco_suite,
                    raw_cohort_map=cohort_map,
                    output_dir=output_dir,
                    suffix="",
                    enable_combined_pools=bool(args.enable_combined_pools),
                    include_survival_dca=bool(args.include_survival_dca),
                )

    if args.eval_mode in ("both", "cv", "repeated_cv"):
        cv_cfg = BenchmarkConfig(
            mode=EvaluationMode.REPEATED_CV,
            n_bootstrap=args.n_bootstrap,
            cv_repeats=args.cv_repeats,
            enable_combined_pools=args.enable_combined_pools,
            common_sample_intersection=bool(args.common_sample_intersection),
        )
        match run_multi_stratum_benchmark(
            raw_cohorts=cohorts,
            classifiers=classifiers,
            config=cv_cfg,
            stratum_config=stratum_cfg,
            verbose=True,
        ):
            case Failure(err):
                print(f"Repeated CV benchmark failed: {err}", file=sys.stderr)
                sys.exit(1)
            case Success(cv_suite):
                _export_suite_bundle(
                    cv_suite,
                    raw_cohort_map=cohort_map,
                    output_dir=output_dir,
                    suffix="_cv",
                    enable_combined_pools=bool(args.enable_combined_pools),
                    include_survival_dca=False,
                )

    print("\n=== Unified Benchmark Pipeline Finished Successfully ===", flush=True)


if __name__ == "__main__":
    main()
