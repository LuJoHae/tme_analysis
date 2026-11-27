#!/usr/bin/env python3
"""3e5_integrate_deconvolution_our.py: Unified 32-Classifier LOCO & 5x5 CV Integration and Plotting.

Executes `Deconvolution_Inference_Our` (`Consensus-Meta42`)—or all 32 classifiers jointly with `--full-32`—
through the exact same `tme_response.run_multi_stratum_benchmark` engine used by `3e1`, evaluates survival
and Decision Curve Analysis (`DCA`) on the held-out `LOCO` predictions, and renders the full 32-predictor
7-metric heatmap and DerSimonian-Laird forest figure suites for both `LOCO` and `5x5 Stratified CV`.
"""

from __future__ import annotations

import argparse
import importlib
import sys
from pathlib import Path
from typing import Final, Mapping, Sequence

import altair as alt
import polars as pl
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success

REPO_ROOT = Path(__file__).resolve().parents[2]
for extra_path in (
    REPO_ROOT,
    REPO_ROOT / "packages" / "tme_datasets" / "src",
    REPO_ROOT / "packages" / "tme_response" / "src",
    REPO_ROOT / "packages" / "plotting_utils" / "src",
):
    if str(extra_path) not in sys.path:
        sys.path.insert(0, str(extra_path))

from plotting_utils import rasterize_svg_to_png
from scripts.manuscript_pipeline._helpers.paths import resolve_upstream_artifact
from tme_datasets.paths import find_repo_root
from tme_response import (
    DECONV_PREDICTOR_ID,
    DEFAULT_IATLAS_COHORTS,
    DEFAULT_IATLAS_COMBINED_POOLS,
    BenchmarkConfig,
    BiomarkerClassifier,
    EvaluationMode,
    MultiOmicCohort,
    PredictionResult,
    PredictorCategory,
    StratumFilterConfig,
    build_all_32_classifiers,
    collect_required_genes,
    compute_cohort_predictability,
    create_auc_heatmap,
    create_benchmark_bar_chart,
    create_cohort_predictability_forest_plot,
    create_combined_summary_forest_plot,
    create_multi_metric_summary_forest_plot,
    create_summary_forest_plot,
    export_chart_svg,
    load_consensus_meta42_resources,
    load_multi_omic_cohort,
    make_consensus_meta42_classifier,
    run_multi_stratum_benchmark,
    standardize_prediction_scores,
    summarize_cross_cohort_metrics,
    with_display_labels,
)

_surv_3e3 = importlib.import_module("scripts.manuscript_pipeline.3e3_benchmark_survival_and_dca")
evaluate_cohort_survival = _surv_3e3.evaluate_cohort_survival
evaluate_cohort_dca = _surv_3e3.evaluate_cohort_dca

PREDICTOR_ID: Final[str] = DECONV_PREDICTOR_ID
DISPLAY_NAME: Final[str] = "Deconvolution Inference (Our)"
ALL_SEVEN_METRICS: Final[tuple[tuple[str, str], ...]] = (
    ("roc_auc", "ROC-AUC"),
    ("pr_auc", "PR-AUC"),
    ("mcc", "MCC"),
    ("f2_score", "F2 Score"),
    ("recall", "Recall"),
    ("precision", "Precision"),
    ("accuracy", "Accuracy"),
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Evaluate Deconvolution_Inference_Our (or all 32 classifiers) via tme_response.run_multi_stratum_benchmark."
    )
    parser.add_argument(
        "--upstream-dir",
        type=Path,
        default=Path("output/manuscript_pipeline/3e1_benchmark_iatlas_icb_predictors"),
        help="Upstream directory containing 31-predictor LOCO and CV benchmark parquets.",
    )
    parser.add_argument(
        "--stage3c-dir",
        type=Path,
        default=Path("data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"),
        help="Directory containing Stage 3c unblended Consensus-Meta42 fractions and external SC priors.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("output/manuscript_pipeline/3e5_integrate_deconvolution_our"),
        help="Dedicated output directory for 32-predictor parquets, SVGs, and 300 DPI PNGs.",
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
        "--full-32",
        action="store_true",
        help="Evaluate all 32 classifiers jointly in one unified run_multi_stratum_benchmark pass without reading 3e1.",
    )
    parser.add_argument(
        "--plot-only",
        action="store_true",
        help="Skip LOCO/CV computation and regenerate all SVGs/PNGs from existing parquets.",
    )
    return parser.parse_args()


def _resolve_stage3c_dir(explicit: Path, repo_root: Path) -> Path:
    candidates = (
        explicit if explicit.is_absolute() else repo_root / explicit,
        repo_root / "output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
        repo_root / "data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
        Path("/storage/halu/data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"),
    )
    for cand in candidates:
        if (cand / "fractions" / "raw_instaprism_Consensus-Meta42_on_PanCancer-Combined.parquet").exists():
            return cand
    raise FileNotFoundError(
        f"Could not locate raw_instaprism_Consensus-Meta42_on_PanCancer-Combined.parquet in {candidates}"
    )


def _normalize_benchmark_categories(df: pl.DataFrame) -> pl.DataFrame:
    return df.with_columns([
        pl.when(pl.col("predictor_name") == PREDICTOR_ID)
        .then(pl.lit("Cell Deconvolution"))
        .when(pl.col("predictor_name").is_in(["MCP_CD8_T_cells", "TIDE_Inverted"]))
        .then(pl.lit("Signature"))
        .otherwise(pl.col("category"))
        .alias("category"),
        pl.when(pl.col("cancer_type") == "Clear Cell Renal Cell")
        .then(pl.lit("Clear Cell Renal Cell Carcinoma"))
        .otherwise(pl.col("cancer_type"))
        .alias("cancer_type"),
    ])


def _save_protocol_tables(merged_df: pl.DataFrame, output_dir: Path, suffix: str) -> pl.DataFrame:
    norm_df = _normalize_benchmark_categories(merged_df)
    out_pq = output_dir / f"iatlas_benchmark_metrics{suffix}.parquet"
    norm_df.write_parquet(out_pq)
    norm_df.write_csv(output_dir / f"iatlas_benchmark_metrics{suffix}.csv")
    print(f"Saved: {out_pq} ({len(norm_df)} records)", flush=True)

    pre_std_indiv = norm_df.filter(
        (pl.col("time_stratum") == "Pre")
        & (pl.col("response_stratum") == "Standard")
        & (pl.col("pooling_strategy") == "cohort")
        & (~pl.col("cohort_id").str.ends_with("-Combined"))
    )
    match summarize_cross_cohort_metrics(with_display_labels(pre_std_indiv), method="random_effects"):
        case Success(meta_df):
            meta_pq = output_dir / f"iatlas_meta_analytic_summary{suffix}.parquet"
            meta_df.write_parquet(meta_pq)
            meta_df.write_csv(output_dir / f"iatlas_meta_analytic_summary{suffix}.csv")
            print(f"Saved: {meta_pq} ({len(meta_df)} predictors)", flush=True)
        case Failure(err):
            print(f"Failed meta-analytic summary ({suffix}): {err}", flush=True)
    return norm_df


def _evaluate_deconv_survival_and_dca(
    raw_cohorts: Mapping[str, MultiOmicCohort],
    oof_pre_standard: Mapping[str, Sequence[PredictionResult]],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    survival_records: list[dict[str, object]] = []
    dca_records: list[dict[str, object]] = []
    deconv_by_cid: dict[str, PredictionResult] = {}

    for cid, preds in oof_pre_standard.items():
        if cid not in raw_cohorts:
            continue
        deconv_matches = [p for p in preds if p.predictor_name == PREDICTOR_ID]
        if not deconv_matches:
            continue
        pred_obj = deconv_matches[0]
        deconv_by_cid[cid] = pred_obj
        sids_te = pred_obj.predictions["sample_id"].to_list()
        full_clin = raw_cohorts[cid].clinical_annotations.filter(pl.col("sample_id").is_in(sids_te))
        survival_records.extend(
            evaluate_cohort_survival(
                predictors=[pred_obj],
                clinical_df=full_clin,
                cohort_id=cid,
                cancer_type=raw_cohorts[cid].cancer_type,
                n_bootstrap=500,
            )
        )
        dca_records.extend(
            evaluate_cohort_dca(
                predictors=[pred_obj],
                clinical_df=full_clin,
                cohort_id=cid,
            )
        )

    for pool_spec in DEFAULT_IATLAS_COMBINED_POOLS:
        avail_members = [cid for cid in pool_spec.member_cohort_ids if cid in deconv_by_cid and cid in raw_cohorts]
        if len(avail_members) < 2:
            continue
        clin_pieces: list[pl.DataFrame] = []
        pred_pieces: list[pl.DataFrame] = []
        for cid in avail_members:
            p_obj = deconv_by_cid[cid]
            sids_c = p_obj.predictions["sample_id"].to_list()
            c_df = raw_cohorts[cid].clinical_annotations.filter(pl.col("sample_id").is_in(sids_c))
            c_clean = c_df.with_columns([
                pl.col(col).cast(pl.String)
                for col, dt in zip(c_df.columns, c_df.dtypes)
                if dt in (pl.Categorical, pl.Object)
            ]).with_columns(
                pl.concat_str([pl.lit(f"{cid}::"), pl.col("sample_id")]).alias("sample_id")
            )
            clin_pieces.append(c_clean)
            std_p = standardize_prediction_scores(p_obj).predictions.select(["sample_id", "score"]).with_columns(
                pl.concat_str([pl.lit(f"{cid}::"), pl.col("sample_id")]).alias("sample_id")
            )
            pred_pieces.append(std_p)

        pooled_surv_clin = pl.concat(clin_pieces, how="diagonal_relaxed")
        pooled_surv_pred = PredictionResult(
            predictor_name=PREDICTOR_ID,
            category=PredictorCategory.CELL_DECONVOLUTION,
            predictions=pl.concat(pred_pieces, how="vertical"),
        )
        survival_records.extend(
            evaluate_cohort_survival(
                predictors=[pooled_surv_pred],
                clinical_df=pooled_surv_clin,
                cohort_id=pool_spec.pool_id,
                cancer_type=pool_spec.cancer_type,
                n_bootstrap=500,
            )
        )
        dca_records.extend(
            evaluate_cohort_dca(
                predictors=[pooled_surv_pred],
                clinical_df=pooled_surv_clin,
                cohort_id=pool_spec.pool_id,
            )
        )

    return survival_records, dca_records


def _save_svg_and_png(
    chart_res: Result[alt.TopLevelMixin, str],
    svg_path: Path,
    *,
    target_width_mm: float | None = None,
    min_font_size: float | None = None,
    render_png: bool = True,
) -> None:
    match chart_res:
        case Success(chart):
            match export_chart_svg(chart, svg_path, target_width_mm=target_width_mm, min_font_size=min_font_size):
                case Success(saved_p):
                    if render_png:
                        _ = rasterize_svg_to_png(saved_p, saved_p.with_suffix(".png"), scale=3.125, background="white")
                case Failure(err):
                    print(f"SVG export error ({svg_path.name}): {err}")
        case Failure(err):
            print(f"Chart build error ({svg_path.name}): {err}")


def _render_3e5_protocol_figures(
    resp_df: pl.DataFrame,
    target_dir: Path,
    proto_label: str,
) -> None:
    """Render all 7-metric heatmaps and meta-analytic forest summaries for one protocol (LOCO or 5x5 CV)."""
    target_dir.mkdir(parents=True, exist_ok=True)
    strats = set(resp_df["pooling_strategy"].cast(pl.String).to_list()) if "pooling_strategy" in resp_df.columns else set()
    if "cv_pooled" in strats:
        pool_strategy = "cv_pooled"
    elif "loco_standardized" in strats:
        pool_strategy = "loco_standardized"
    else:
        pool_strategy = "standardized"

    primary_display_df = resp_df.filter(pl.col("pooling_strategy").is_in(["cohort", pool_strategy]))
    pre_std_primary = primary_display_df.filter(
        (pl.col("time_stratum") == "Pre") & (pl.col("response_stratum") == "Standard")
    )
    extreme_primary = primary_display_df.filter(
        (pl.col("time_stratum") == "Pre") & (pl.col("response_stratum") == "Extreme")
    )

    genomic_mutation_predictors = {
        "TMB_Genomic",
        "Composite_Gene_CXCL9_TMB",
        "Composite_Ayers_GEP_TMB",
        "Gene_CXCL9_AP_Gated",
    }
    pre_std_transcriptomic = pre_std_primary.filter(~pl.col("predictor_name").is_in(genomic_mutation_predictors))
    extreme_transcriptomic = extreme_primary.filter(~pl.col("predictor_name").is_in(genomic_mutation_predictors))

    for m_key, m_disp in ALL_SEVEN_METRICS:
        if m_key not in pre_std_primary.columns:
            continue
        stem = m_key if m_key != "f2_score" else "f2"
        jobs = (
            (
                pre_std_primary,
                f"Pre-Treatment Standard ICB Response — {proto_label} (Multi-Omic, {m_disp})",
                f"32 predictors across 9 clinical cohorts and 3 {proto_label} pools",
                f"fig_{stem}_heatmap_pre_standard.svg",
            ),
            (
                pre_std_transcriptomic,
                f"Pre-Treatment Standard ICB Response — {proto_label} (Transcriptomic Complete Matrix, {m_disp})",
                f"28 RNA-seq gene expression predictors evaluated across 9 clinical cohorts and 3 {proto_label} pools",
                f"fig_{stem}_heatmap_transcriptomic_pre_standard.svg",
            ),
        )
        for df_h, title, subtitle, fname in jobs:
            if not df_h.is_empty():
                _save_svg_and_png(
                    create_auc_heatmap(df_h, metric=m_key, title=title, subtitle=subtitle, show_cancer_groups=True),
                    target_dir / fname,
                    target_width_mm=180.0,
                    min_font_size=11.0,
                    render_png=True,
                )

    for m_key, m_disp in (("roc_auc", "ROC-AUC"), ("pr_auc", "PR-AUC")):
        for df_e, tag_e, sfx in (
            (extreme_primary, "32 predictors", "pre_extreme"),
            (extreme_transcriptomic, "28 RNA-seq predictors", "transcriptomic_pre_extreme"),
        ):
            if not df_e.is_empty():
                _save_svg_and_png(
                    create_auc_heatmap(
                        df_e,
                        metric=m_key,
                        title=f"Pre-Treatment Extreme ICB Response — {proto_label} ({m_disp})",
                        subtitle=f"{tag_e} evaluated across extreme responders (CR/PR vs PD)",
                        show_cancer_groups=True,
                    ),
                    target_dir / f"fig_{m_key}_heatmap_{sfx}.svg",
                    target_width_mm=180.0,
                    min_font_size=11.0,
                    render_png=False,
                )

    pre_std_indiv = resp_df.filter(
        (pl.col("time_stratum") == "Pre")
        & (pl.col("response_stratum") == "Standard")
        & (pl.col("pooling_strategy") == "cohort")
        & (~pl.col("cohort_id").str.ends_with("-Combined"))
    )
    if not pre_std_indiv.is_empty():
        avail_metrics = tuple(mk for mk, _ in ALL_SEVEN_METRICS if mk in pre_std_indiv.columns)
        _save_svg_and_png(
            create_summary_forest_plot(
                pre_std_indiv,
                metric="roc_auc",
                title=f"Pan-Cancer {proto_label} Meta-Analytic ICB Response Discrimination (ROC-AUC)",
                domain=[0.42, 0.80],
            ),
            target_dir / "fig_forest_summary_pre_standard.svg",
            render_png=True,
        )
        _save_svg_and_png(
            create_summary_forest_plot(
                pre_std_indiv,
                metric="pr_auc",
                title=f"Pan-Cancer {proto_label} Meta-Analytic ICB Response Precision (PR-AUC)",
                domain=[0.22, 0.68],
            ),
            target_dir / "fig_forest_summary_prauc_pre_standard.svg",
            render_png=True,
        )
        _save_svg_and_png(
            create_combined_summary_forest_plot(
                pre_std_indiv,
                title=f"Pan-Cancer {proto_label} Meta-Analytic ICB Response Performance Across 32 Biomarkers",
                panel_width=180,
                roc_domain=[0.42, 0.80],
                pr_domain=[0.22, 0.68],
                sort_by="roc_auc",
            ),
            target_dir / "fig_table_s2_combined_forest_summary.svg",
            render_png=True,
        )
        _save_svg_and_png(
            create_multi_metric_summary_forest_plot(
                pre_std_indiv,
                metrics=avail_metrics,
                title=f"Pan-Cancer {proto_label} Meta-Analytic Performance Across 32 Biomarkers (7 Metrics)",
                panel_width=144,
                sort_by="roc_auc",
            ),
            target_dir / "fig_multi_metric_forest_summary_pre_standard.svg",
            render_png=True,
        )

    pancan_bar_df = pre_std_primary.filter(pl.col("cohort_id") == "PanCancer-Combined")
    if not pancan_bar_df.is_empty():
        _save_svg_and_png(
            create_benchmark_bar_chart(
                pancan_bar_df,
                metric="roc_auc",
                title=f"Pan-Cancer {proto_label} ICB Response Discrimination Ranking (ROC-AUC)",
            ),
            target_dir / "fig_benchmark_bars_pre_standard.svg",
            render_png=True,
        )


def main() -> None:
    args = parse_args()
    repo_root = find_repo_root()
    output_dir = args.output_dir if args.output_dir.is_absolute() else repo_root / args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    resp_pq = output_dir / "iatlas_benchmark_metrics.parquet"
    cv_pq = output_dir / "iatlas_benchmark_metrics_cv.parquet"

    updated_cv_maybe: Maybe[pl.DataFrame] = Nothing

    if args.plot_only:
        if not resp_pq.exists():
            raise FileNotFoundError(f"--plot-only requested, but {resp_pq} does not exist.")
        updated_loco_df = pl.read_parquet(resp_pq)
        if cv_pq.exists():
            updated_cv_maybe = Some(pl.read_parquet(cv_pq))
    else:
        stage3c_dir = _resolve_stage3c_dir(args.stage3c_dir, repo_root)
        match load_consensus_meta42_resources(stage3c_dir):
            case Failure(err):
                print(f"Failed to load Stage 3c resources: {err}", file=sys.stderr)
                sys.exit(1)
            case Success(deconv_resources):
                pass

        classifiers: tuple[BiomarkerClassifier, ...] = (
            build_all_32_classifiers(deconv_resources)
            if args.full_32
            else (make_consensus_meta42_classifier(deconv_resources),)
        )
        req_genes = collect_required_genes(classifiers)

        raw_cohorts: dict[str, MultiOmicCohort] = {}
        trimmed_list: list[MultiOmicCohort] = []
        for cid in DEFAULT_IATLAS_COHORTS:
            match load_multi_omic_cohort(cid, repo_root=repo_root, filter_baseline=False):
                case Success(full_c):
                    raw_cohorts[cid] = full_c
                    keep_cols = ["sample_id", *(c for c in full_c.expression_tpm.columns if c in req_genes)]
                    trimmed_list.append(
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
                case Failure(err):
                    print(f"  [WARN] Failed to load {cid}: {err}", flush=True)

        stratum_cfg = StratumFilterConfig(min_samples=10, min_class_samples=3)
        print(
            f"=== Running Unified tme_response Benchmark ({len(classifiers)} Classifier(s) | LOCO & 5x5 CV) ===",
            flush=True,
        )

        match run_multi_stratum_benchmark(
            raw_cohorts=trimmed_list,
            classifiers=classifiers,
            config=BenchmarkConfig(mode=EvaluationMode.LOCO, n_bootstrap=args.n_bootstrap),
            stratum_config=stratum_cfg,
            verbose=True,
        ):
            case Failure(err):
                print(f"LOCO benchmark failed: {err}", file=sys.stderr)
                sys.exit(1)
            case Success(loco_suite):
                pass

        match run_multi_stratum_benchmark(
            raw_cohorts=trimmed_list,
            classifiers=classifiers,
            config=BenchmarkConfig(
                mode=EvaluationMode.REPEATED_CV,
                n_bootstrap=args.n_bootstrap,
                cv_repeats=args.cv_repeats,
            ),
            stratum_config=stratum_cfg,
            verbose=True,
        ):
            case Failure(err):
                print(f"5x5 Stratified CV benchmark failed: {err}", file=sys.stderr)
                sys.exit(1)
            case Success(cv_suite):
                pass

        if args.full_32:
            updated_loco_df = _save_protocol_tables(loco_suite.metrics_df, output_dir, suffix="")
            updated_cv_maybe = Some(_save_protocol_tables(cv_suite.metrics_df, output_dir, suffix="_cv"))
        else:
            upstream_dir = args.upstream_dir if args.upstream_dir.is_absolute() else repo_root / args.upstream_dir
            upstream_explicit = (upstream_dir, output_dir)
            fallback_dirs = (repo_root / "output/benchmarks/iatlas_roc_auc",)

            match resolve_upstream_artifact(
                "iatlas_benchmark_metrics.parquet",
                ("3e1_benchmark_iatlas_icb_predictors", "3e4_update_texh_benchmark"),
                explicit_dirs=upstream_explicit,
                fallback_dirs=fallback_dirs,
            ):
                case Some(src_loco_pq):
                    base_loco = pl.read_parquet(src_loco_pq).filter(pl.col("predictor_name") != PREDICTOR_ID)
                    merged_loco = pl.concat([base_loco, loco_suite.metrics_df], how="diagonal_relaxed")
                    updated_loco_df = _save_protocol_tables(merged_loco, output_dir, suffix="")
                case _:
                    raise FileNotFoundError(f"Upstream iatlas_benchmark_metrics.parquet not found in {upstream_explicit}")

            src_cv_pq = upstream_dir / "iatlas_benchmark_metrics_cv.parquet"
            if src_cv_pq.exists():
                base_cv = pl.read_parquet(src_cv_pq).filter(pl.col("predictor_name") != PREDICTOR_ID)
                merged_cv = pl.concat([base_cv, cv_suite.metrics_df], how="diagonal_relaxed")
                updated_cv_maybe = Some(_save_protocol_tables(merged_cv, output_dir, suffix="_cv"))

        match compute_cohort_predictability(updated_loco_df):
            case Success(pred_df):
                pred_pq = output_dir / "cohort_predictability_metrics.parquet"
                pred_df.write_parquet(pred_pq)
                pred_df.write_csv(output_dir / "cohort_predictability_metrics.csv")
            case Failure(_):
                pass

        oof_pre = loco_suite.out_of_fold_predictions.get("Pre_Standard", {})
        new_surv, new_dca = _evaluate_deconv_survival_and_dca(raw_cohorts, oof_pre)

        upstream_dir_s = args.upstream_dir if args.upstream_dir.is_absolute() else repo_root / args.upstream_dir
        upstream_exp_s = (upstream_dir_s, output_dir)
        fallback_s = (repo_root / "output/benchmarks/iatlas_roc_auc",)

        match resolve_upstream_artifact(
            "survival_benchmark_metrics.parquet",
            ("3e3_benchmark_survival_and_dca", "3e4_update_texh_benchmark", "3e1_benchmark_iatlas_icb_predictors"),
            explicit_dirs=upstream_exp_s,
            fallback_dirs=fallback_s,
        ):
            case Some(src_surv_pq) if new_surv:
                existing_surv_df = pl.read_parquet(src_surv_pq).filter(pl.col("predictor_name") != PREDICTOR_ID)
                updated_surv_df = pl.concat([existing_surv_df, pl.DataFrame(new_surv)], how="diagonal_relaxed")
                updated_surv_df.write_parquet(output_dir / "survival_benchmark_metrics.parquet")
                updated_surv_df.write_csv(output_dir / "survival_benchmark_metrics.csv")
            case _:
                pass

        match resolve_upstream_artifact(
            "dca_benchmark_metrics.parquet",
            ("3e3_benchmark_survival_and_dca", "3e4_update_texh_benchmark", "3e1_benchmark_iatlas_icb_predictors"),
            explicit_dirs=upstream_exp_s,
            fallback_dirs=fallback_s,
        ):
            case Some(src_dca_pq) if new_dca:
                existing_dca_df = pl.read_parquet(src_dca_pq).filter(pl.col("strategy") != PREDICTOR_ID)
                updated_dca_df = pl.concat([existing_dca_df, pl.DataFrame(new_dca)], how="diagonal_relaxed")
                updated_dca_df.write_parquet(output_dir / "dca_benchmark_metrics.parquet")
                updated_dca_df.write_csv(output_dir / "dca_benchmark_metrics.csv")
            case _:
                pass

    print("\n=== Regenerating Publication Altair Figures (LOCO & 5x5 Stratified CV) ===", flush=True)
    _render_3e5_protocol_figures(updated_loco_df, output_dir, proto_label="LOCO")
    match updated_cv_maybe:
        case Some(cv_df):
            _render_3e5_protocol_figures(cv_df, output_dir / "cv", proto_label="5x5 Stratified CV")
        case _:
            pass

    pred_pq_path = output_dir / "cohort_predictability_metrics.parquet"
    if pred_pq_path.exists():
        pred_df_all = pl.read_parquet(pred_pq_path)
        pre_pred_df = pred_df_all.filter(
            (pl.col("time_stratum") == "Pre")
            & (pl.col("response_stratum") == "Standard")
            & (pl.col("pooling_strategy").is_in(["cohort", "loco_standardized", "standardized"]))
        )
        _save_svg_and_png(
            create_cohort_predictability_forest_plot(pre_pred_df),
            output_dir / "fig_cohort_predictability_forest.svg",
            render_png=True,
        )

    print("\n=== Unified 32-Classifier Integration and Figure Export Completed Successfully ===", flush=True)


if __name__ == "__main__":
    main()
