#!/usr/bin/env python3
"""3e3_benchmark_survival_and_dca.py: Out-of-Sample Survival and Decision Curve Analysis Benchmark.

Executes strict Leave-One-Cohort-Out (`LOCO`) evaluation via `tme_response.run_multi_stratum_benchmark`
on deduplicated `Pre_Standard` baseline patients, then evaluates:
1. Harrell's C-index (with bootstrap 95% CIs) and Univariable Cox Proportional Hazards models
   (cohort-stratified on `*-Combined` pools) for Overall Survival (OS) and Progression-Free Survival (PFS).
2. Precalibrated Decision Curve Analysis (DCA) using strictly training-fitted out-of-sample probabilities
   (zero in-sample Platt refitting on test labels).
Exports tabular summaries (.parquet, .csv) and publication-grade Altair vector SVGs.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import Sequence

import numpy as np
import polars as pl
from returns.maybe import Maybe, Nothing, Some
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
    BiomarkerClassifier,
    EvaluationMode,
    MultiOmicCohort,
    PredictionResult,
    StratumFilterConfig,
    build_all_32_classifiers,
    build_comparator_classifiers,
    calculate_c_index_bootstrap,
    calculate_decision_curve,
    collect_required_genes,
    create_c_index_forest_plot,
    create_cox_hr_forest_plot,
    create_dca_net_benefit_chart,
    evaluate_oof_survival_and_dca,
    export_chart_svg,
    fit_univariable_cox,
    get_cohort_display_label,
    load_consensus_meta42_resources,
    load_multi_omic_cohort,
    run_multi_stratum_benchmark,
)

COMBINED_COHORT_SPECS: dict[str, dict[str, object]] = {
    spec.pool_id: {
        "cancer_type": spec.cancer_type,
        "cohort_ids": list(spec.member_cohort_ids),
    }
    for spec in DEFAULT_IATLAS_COMBINED_POOLS
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Benchmark out-of-sample Survival (C-index, Cox HR) and precalibrated DCA on iAtlas cohorts."
    )
    parser.add_argument(
        "--cohorts",
        type=str,
        default=",".join(DEFAULT_IATLAS_COHORTS),
        help="Comma-separated list of iAtlas cohort IDs.",
    )
    parser.add_argument(
        "--classifier-preset",
        type=str,
        choices=["comparators", "all_32"],
        default="comparators",
        help="Classifier family preset (default: comparators).",
    )
    parser.add_argument(
        "--stage3c-dir",
        type=Path,
        default=Path("data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"),
        help="Stage 3c directory when --classifier-preset all_32 is used.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("output/manuscript_pipeline/3e3_benchmark_survival_and_dca"),
        help="Output directory for tabular results and publication SVGs.",
    )
    parser.add_argument(
        "--n-bootstrap",
        type=int,
        default=500,
        help="Number of bootstrap resamples for C-index 95%% CI (default: 500).",
    )
    parser.add_argument(
        "--enable-combined-pools",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Enable combined cancer-type and pan-cancer cohort pools (default: True).",
    )
    return parser.parse_args()


def evaluate_cohort_survival(
    predictors: Sequence[PredictionResult],
    clinical_df: pl.DataFrame,
    cohort_id: str,
    cancer_type: str,
    n_bootstrap: int = 500,
) -> list[dict[str, object]]:
    """Evaluate Harrell's C-index and Univariable Cox Models for OS and PFS on precomputed OOF predictions."""
    records: list[dict[str, object]] = []
    endpoints = (
        ("OS", "os_months", "os_event"),
        ("PFS", "pfs_months", "pfs_event"),
    )

    for ep_name, time_col, event_col in endpoints:
        if time_col not in clinical_df.columns or event_col not in clinical_df.columns:
            continue
        clin_sub = clinical_df.filter(
            pl.col(time_col).is_not_null()
            & pl.col(time_col).cast(pl.Float64).is_finite()
            & (pl.col(time_col).cast(pl.Float64) > 0)
            & pl.col(event_col).is_not_null()
            & pl.col(event_col).cast(pl.Float64).is_finite()
        )
        if len(clin_sub) < 5 or int(clin_sub[event_col].cast(pl.Int64).sum()) < 2:
            continue

        for pred in predictors:
            merged = clin_sub.join(pred.predictions, on="sample_id", how="inner").filter(
                pl.col("score").is_not_null() & pl.col("score").is_finite()
            )
            if len(merged) < 5:
                continue

            times = merged[time_col].cast(pl.Float64).to_list()
            events = merged[event_col].cast(pl.Int64).to_list()
            scores = merged["score"].cast(pl.Float64).to_list()
            strata_maybe: Maybe[Sequence[str | int]] = (
                Some([str(v) for v in merged["_source_cohort"].to_list()])
                if "_source_cohort" in merged.columns
                else Nothing
            )

            c_res = calculate_c_index_bootstrap(times, events, scores, n_bootstrap=n_bootstrap, seed=42)
            cox_res = fit_univariable_cox(times, events, scores, standardize_score=True, strata=strata_maybe)

            c_val, ci_l, ci_u, p_c = np.nan, np.nan, np.nan, np.nan
            match c_res:
                case Success(ci_model):
                    c_val = ci_model.c_index
                    ci_l = ci_model.ci_lower
                    ci_u = ci_model.ci_upper
                    p_c = ci_model.p_value_vs_half
                case Failure(_):
                    pass

            hr_val, hr_l, hr_u, coef, bse, p_cox = np.nan, np.nan, np.nan, np.nan, np.nan, np.nan
            match cox_res:
                case Success(cox_model):
                    hr_val = cox_model.hazard_ratio
                    hr_l = cox_model.hr_ci_lower
                    hr_u = cox_model.hr_ci_upper
                    coef = cox_model.coefficient
                    bse = cox_model.se_coefficient
                    p_cox = cox_model.p_value
                case Failure(_):
                    pass

            if np.isfinite(c_val) or np.isfinite(hr_val):
                records.append({
                    "cohort_id": cohort_id,
                    "cancer_type": cancer_type,
                    "predictor_name": pred.predictor_name,
                    "category": pred.category.value,
                    "endpoint": ep_name,
                    "n_samples": len(merged),
                    "n_events": int(sum(events)),
                    "c_index": c_val,
                    "ci_lower": ci_l,
                    "ci_upper": ci_u,
                    "p_value_c_index": p_c,
                    "hazard_ratio": hr_val,
                    "hr_ci_lower": hr_l,
                    "hr_ci_upper": hr_u,
                    "coefficient": coef,
                    "se_coefficient": bse,
                    "p_value_cox": p_cox,
                })
    return records


def evaluate_cohort_dca(
    predictors: Sequence[PredictionResult],
    clinical_df: pl.DataFrame,
    cohort_id: str,
    thresholds: Sequence[float] | None = None,
) -> list[dict[str, object]]:
    """Evaluate precalibrated Decision Curve Analysis (DCA) strictly without test-label Platt refitting."""
    records: list[dict[str, object]] = []
    if "response_binary" not in clinical_df.columns:
        return records

    resp_sub = clinical_df.filter(
        pl.col("response_binary").is_not_null() & pl.col("response_binary").cast(pl.Float64).is_finite()
    )
    n_samples = len(resp_sub)
    if n_samples < 10:
        return records

    n_resp = int(resp_sub["response_binary"].cast(pl.Int64).sum())
    if n_resp < 3 or (n_samples - n_resp) < 3:
        return records

    seen_baselines = False
    for pred in predictors:
        merged = resp_sub.join(pred.predictions, on="sample_id", how="inner").filter(
            pl.col("score").is_not_null() & pl.col("score").is_finite()
        )
        if len(merged) < 10:
            continue
        prob_maybe: Maybe[Sequence[float]] = (
            Some(merged["probability"].fill_null(0.5).cast(pl.Float64).to_list())
            if "probability" in merged.columns
            else Nothing
        )
        match calculate_decision_curve(
            merged["response_binary"].cast(pl.Int64).to_list(),
            merged["score"].cast(pl.Float64).to_list(),
            predictor_name=pred.predictor_name,
            thresholds=thresholds,
            calibration="precalibrated",
            y_prob=prob_maybe,
        ):
            case Success(dca_df):
                for row in dca_df.to_dicts():
                    strat = str(row["strategy"])
                    if strat in ("Treat All", "Treat None"):
                        if not seen_baselines:
                            records.append(dict(row) | {"cohort_id": cohort_id})
                    else:
                        records.append(dict(row) | {"cohort_id": cohort_id})
                seen_baselines = True
            case Failure(_):
                pass
    return records


def _resolve_classifiers(
    preset: str,
    stage3c_dir: Path,
    repo_root: Path,
) -> Result[tuple[BiomarkerClassifier, ...], str]:
    if preset == "comparators":
        return Success(build_comparator_classifiers())

    env_data = os.environ.get("TME_DATA_DIR", "").strip()
    candidates: list[Path] = [
        stage3c_dir if stage3c_dir.is_absolute() else repo_root / stage3c_dir,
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
            return load_consensus_meta42_resources(cand).map(build_all_32_classifiers)
    return Failure(f"Could not locate Stage 3b/3c resources near {stage3c_dir}")


def run_survival_and_dca_benchmark(
    cohorts: Sequence[str] = DEFAULT_IATLAS_COHORTS,
    output_dir: Path = Path("output/manuscript_pipeline/3e3_benchmark_survival_and_dca"),
    n_bootstrap: int = 500,
    enable_combined_pools: bool = True,
    classifier_preset: str = "comparators",
    stage3c_dir: Path = Path("data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"),
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Execute strict LOCO survival (OS/PFS) and precalibrated Decision Curve Analysis across cohorts."""
    repo_root = find_repo_root()
    resolved_out = output_dir if output_dir.is_absolute() else repo_root / output_dir
    resolved_out.mkdir(parents=True, exist_ok=True)

    match _resolve_classifiers(classifier_preset, stage3c_dir, repo_root):
        case Failure(err):
            print(f"Classifier resolution failed: {err}", file=sys.stderr)
            return pl.DataFrame(), pl.DataFrame()
        case Success(classifiers):
            pass

    req_genes = collect_required_genes(classifiers)
    loaded_cohorts: list[MultiOmicCohort] = []
    raw_map: dict[str, MultiOmicCohort] = {}

    for cid in cohorts:
        match load_multi_omic_cohort(cid, repo_root=repo_root, filter_baseline=False):
            case Failure(err):
                print(f"  [SKIPPED] Failed to load {cid}: {err}", flush=True)
            case Success(full_c):
                raw_map[full_c.cohort_id] = full_c
                keep_cols = [
                    "sample_id",
                    *(c for c in full_c.expression_tpm.columns if c in req_genes),
                ]
                loaded_cohorts.append(
                    MultiOmicCohort(
                        cohort_id=full_c.cohort_id,
                        cancer_type=full_c.cancer_type,
                        sample_ids=full_c.sample_ids,
                        expression_tpm=full_c.expression_tpm.select(keep_cols)
                        if req_genes
                        else full_c.expression_tpm,
                        clinical_annotations=full_c.clinical_annotations,
                        tmb_scores=full_c.tmb_scores,
                        driver_mutations=full_c.driver_mutations,
                        cna_scores=full_c.cna_scores,
                    )
                )

    print(
        f"=== Running Strict LOCO Benchmark for Survival & DCA ({len(loaded_cohorts)} Cohorts x {len(classifiers)} Classifiers) ===",
        flush=True,
    )
    match run_multi_stratum_benchmark(
        raw_cohorts=loaded_cohorts,
        classifiers=classifiers,
        config=BenchmarkConfig(
            mode=EvaluationMode.LOCO,
            n_bootstrap=max(100, min(n_bootstrap, 500)),
            enable_combined_pools=enable_combined_pools,
        ),
        stratum_config=StratumFilterConfig(
            min_samples=10,
            min_class_samples=3,
            selected_strata=Some(("Pre_Standard",)),
        ),
        verbose=True,
    ):
        case Failure(err):
            print(f"LOCO benchmark failed during survival/DCA run: {err}", file=sys.stderr)
            return pl.DataFrame(), pl.DataFrame()
        case Success(suite):
            oof_pre = suite.out_of_fold_predictions.get("Pre_Standard", {})

    pool_tuples = (
        tuple((s.pool_id, s.cancer_type, s.member_cohort_ids) for s in DEFAULT_IATLAS_COMBINED_POOLS)
        if enable_combined_pools
        else ()
    )
    survival_df, dca_df = evaluate_oof_survival_and_dca(
        raw_cohorts=raw_map,
        oof_predictions_by_cohort=oof_pre,
        combined_pools=pool_tuples,
        n_bootstrap=n_bootstrap,
    )

    if not survival_df.is_empty():
        surv_parquet = resolved_out / "survival_benchmark_metrics.parquet"
        surv_csv = resolved_out / "survival_benchmark_metrics.csv"
        survival_df.write_parquet(surv_parquet)
        survival_df.write_csv(surv_csv)
        print(f"\nSaved Survival benchmark dataset: {surv_parquet} ({len(survival_df)} records)", flush=True)

    if not dca_df.is_empty():
        dca_parquet = resolved_out / "dca_benchmark_metrics.parquet"
        dca_csv = resolved_out / "dca_benchmark_metrics.csv"
        dca_df.write_parquet(dca_parquet)
        dca_df.write_csv(dca_csv)
        print(f"Saved DCA benchmark dataset: {dca_parquet} ({len(dca_df)} records)", flush=True)

    print("\n=== Generating Publication Vector Graphics (SVGs) ===", flush=True)
    if not survival_df.is_empty():
        primary_cohorts_surv = survival_df.filter(
            ~pl.col("cohort_id").is_in(["Melanoma-Combined", "RenalCell-Combined", "PanCancer-Combined"])
        )
        for ep in ("OS", "PFS"):
            ep_label: str = ep
            match create_c_index_forest_plot(
                primary_cohorts_surv,
                endpoint=ep_label,
                title=f"Cross-Cohort Out-of-Sample Discrimination for {ep_label} (Harrell's C-index ± 95% CI)",
            ):
                case Success(chart):
                    svg_p = resolved_out / f"fig_survival_c_index_{ep_label.lower()}_forest.svg"
                    _ = export_chart_svg(chart, svg_p)
                    print(f"Saved: {svg_p}")
                case Failure(err):
                    print(f"Failed C-index forest for {ep_label}: {err}")

            match create_cox_hr_forest_plot(
                primary_cohorts_surv,
                endpoint=ep_label,
                title=f"Out-of-Sample Hazard Ratio per 1-SD Increase for {ep_label} (Univariable Cox Model)",
            ):
                case Success(chart):
                    svg_p = resolved_out / f"fig_survival_cox_hr_{ep_label.lower()}_forest.svg"
                    _ = export_chart_svg(chart, svg_p)
                    print(f"Saved: {svg_p}")
                case Failure(err):
                    print(f"Failed Cox HR forest for {ep_label}: {err}")

    if not dca_df.is_empty():
        pan_dca = (
            dca_df.filter(
                ~pl.col("cohort_id").is_in(["Melanoma-Combined", "RenalCell-Combined", "PanCancer-Combined"])
            )
            .group_by(["threshold", "strategy"])
            .agg([
                pl.col("net_benefit").mean().alias("net_benefit"),
                pl.col("interventions_avoided_per_100").mean().alias("interventions_avoided_per_100"),
                pl.len().alias("n_cohorts"),
            ])
            .sort("threshold")
        )
        match create_dca_net_benefit_chart(
            pan_dca,
            title="Pan-Cohort Out-of-Sample Decision Curve Analysis (Mean Net Clinical Benefit)",
        ):
            case Success(chart):
                svg_p = resolved_out / "fig_dca_net_benefit_pan_cohort.svg"
                _ = export_chart_svg(chart, svg_p)
                print(f"Saved: {svg_p}")
            case Failure(err):
                print(f"Failed Pan-Cohort DCA chart: {err}")

        for cid in dca_df["cohort_id"].unique().to_list():
            cid_dca = dca_df.filter(pl.col("cohort_id") == cid)
            if not cid_dca.is_empty():
                cohort_dir = resolved_out / "cohorts" / str(cid)
                cohort_dir.mkdir(parents=True, exist_ok=True)
                clean_cid_title = get_cohort_display_label(str(cid))
                match create_dca_net_benefit_chart(
                    cid_dca,
                    title=f"Out-of-Sample Decision Curve Analysis - {clean_cid_title}",
                ):
                    case Success(chart):
                        cohort_svg = cohort_dir / "fig_dca_net_benefit.svg"
                        _ = export_chart_svg(chart, cohort_svg)
                        if str(cid) == "Gide-iAtlas":
                            _ = export_chart_svg(chart, resolved_out / "fig_dca_net_benefit_gide.svg")
                    case Failure(err):
                        print(f"Failed DCA chart for {cid}: {err}")

    print("\n=== Out-of-Sample Survival & DCA Benchmark Finished Successfully ===", flush=True)
    return survival_df, dca_df


def main() -> None:
    args = parse_args()
    cohort_list = [c.strip() for c in args.cohorts.split(",") if c.strip()]
    _ = run_survival_and_dca_benchmark(
        cohorts=cohort_list,
        output_dir=args.output_dir,
        n_bootstrap=args.n_bootstrap,
        enable_combined_pools=bool(args.enable_combined_pools),
        classifier_preset=args.classifier_preset,
        stage3c_dir=args.stage3c_dir,
    )


if __name__ == "__main__":
    main()
