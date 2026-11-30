#!/usr/bin/env python3
"""3e1c_plot_iatlas_icb_predictors.py: Plot 7-Metric LOCO and 5x5 CV Suites for All 31 Non-Deconvolution Biomarkers.

Reads `iatlas_benchmark_metrics.parquet` (LOCO) and `iatlas_benchmark_metrics_cv.parquet` (5x5 Stratified CV)
from Stage 3e1, strictly excludes `Deconvolution_Inference_Our`, and exports publication-grade SVGs + 300 DPI PNGs:
  - Per-cohort + pool heatmaps for all 7 metrics (`roc_auc`, `pr_auc`, `mcc`, `f2_score`, `recall`, `precision`, `accuracy`)
    across both Multi-Omic (31 biomarkers) and Transcriptomic Complete Matrix (27 biomarkers)
  - 7-panel side-by-side DerSimonian-Laird Meta-Analytic Forest Summary (`fig_multi_metric_forest_summary_pre_standard.svg`)
  - 2-panel `ROC-AUC + PR-AUC` and single-metric summary forest plots
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Final

import altair as alt
import polars as pl
from pydantic import BaseModel, ConfigDict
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
from tme_datasets.paths import find_repo_root
from tme_response import (
    create_auc_heatmap,
    create_combined_summary_forest_plot,
    create_multi_metric_summary_forest_plot,
    create_summary_forest_plot,
    export_chart_svg,
)

EXCLUDED_PREDICTOR: Final[str] = "Deconvolution_Inference_Our"
GENOMIC_MUTATION_PREDICTORS: Final[frozenset[str]] = frozenset({
    "TMB_Genomic",
    "Composite_Gene_CXCL9_TMB",
    "Composite_Ayers_GEP_TMB",
    "Gene_CXCL9_AP_Gated",
})
ALL_SEVEN_METRICS: Final[tuple[tuple[str, str], ...]] = (
    ("roc_auc", "ROC-AUC"),
    ("pr_auc", "PR-AUC"),
    ("mcc", "MCC"),
    ("f2_score", "F2 Score"),
    ("recall", "Recall"),
    ("precision", "Precision"),
    ("accuracy", "Accuracy"),
)


class Plot3e1Config(BaseModel):
    """Immutable configuration for Stage 3e1 non-deconvolution biomarker plotting."""

    model_config = ConfigDict(frozen=True)

    input_dir: Path
    output_dir: Path


def select_non_deconv_display_data(metrics_df: pl.DataFrame) -> tuple[pl.DataFrame, str]:
    """Pure filter isolating non-deconvolution predictors and active combined-pool strategy."""
    clean_df = metrics_df.filter(pl.col("predictor_name") != EXCLUDED_PREDICTOR).with_columns([
        pl.when(pl.col("predictor_name").is_in(["MCP_CD8_T_cells", "TIDE_Inverted"]))
        .then(pl.lit("Signature"))
        .otherwise(pl.col("category"))
        .alias("category"),
        pl.when(pl.col("cancer_type") == "Clear Cell Renal Cell")
        .then(pl.lit("Clear Cell Renal Cell Carcinoma"))
        .otherwise(pl.col("cancer_type"))
        .alias("cancer_type"),
    ])
    strats = (
        set(clean_df["pooling_strategy"].cast(pl.String).to_list())
        if "pooling_strategy" in clean_df.columns
        else set()
    )
    if "cv_pooled" in strats:
        pool_mode = "cv_pooled"
        proto_label = "5x5 Stratified CV"
    elif "loco_standardized" in strats:
        pool_mode = "loco_standardized"
        proto_label = "LOCO"
    else:
        pool_mode = "standardized"
        proto_label = "Standardized"
    return clean_df.filter(pl.col("pooling_strategy").is_in(["cohort", pool_mode])), proto_label


def export_svg_and_png(
    chart_res: Result[alt.TopLevelMixin, str],
    svg_path: Path,
    *,
    target_width_mm: float | None = None,
    min_font_size: float | None = None,
    render_png: bool = True,
) -> Result[Path, str]:
    """Export an Altair chart Result to SVG and optional 300 DPI PNG via monadic chaining."""
    def _save_svg(chart: alt.TopLevelMixin) -> Result[Path, str]:
        return export_chart_svg(
            chart,
            svg_path,
            target_width_mm=target_width_mm,
            min_font_size=min_font_size,
        )

    def _maybe_rasterize(saved_svg: Path) -> Path:
        if render_png:
            _ = rasterize_svg_to_png(
                saved_svg,
                saved_svg.with_suffix(".png"),
                scale=3.125,
                background="white",
            )
        return saved_svg

    return chart_res.bind(_save_svg).map(_maybe_rasterize)


def _render_protocol_suite(
    metrics_pq: Path,
    target_dir: Path,
) -> Result[tuple[Path, ...], str]:
    """Render all 7-metric heatmaps and meta-analytic forest plots for one evaluation protocol."""
    target_dir.mkdir(parents=True, exist_ok=True)
    raw_df = pl.read_parquet(metrics_pq)
    display_df, proto_label = select_non_deconv_display_data(raw_df)
    if display_df.is_empty():
        return Failure(f"No non-deconvolution benchmark rows available in {metrics_pq}.")

    pre_std = display_df.filter(
        (pl.col("time_stratum") == "Pre") & (pl.col("response_stratum") == "Standard")
    )
    pre_ext = display_df.filter(
        (pl.col("time_stratum") == "Pre") & (pl.col("response_stratum") == "Extreme")
    )
    pre_std_rna = pre_std.filter(~pl.col("predictor_name").is_in(list(GENOMIC_MUTATION_PREDICTORS)))
    pre_ext_rna = pre_ext.filter(~pl.col("predictor_name").is_in(list(GENOMIC_MUTATION_PREDICTORS)))

    n_multi = pre_std["predictor_name"].n_unique()
    n_rna = pre_std_rna["predictor_name"].n_unique()
    saved_paths: list[Path] = []

    # 1. All 7 metrics heatmaps (Multi-Omic 31 and Transcriptomic Complete Matrix 27)
    for m_key, m_disp in ALL_SEVEN_METRICS:
        if m_key not in pre_std.columns:
            continue
        file_stem = m_key if m_key != "f2_score" else "f2"
        std_jobs = (
            (
                pre_std,
                f"Pre-Treatment Standard ICB Response — {proto_label} (Multi-Omic, {m_disp})",
                f"{n_multi} literature, genomic, and composite biomarkers across 9 cohorts and 3 {proto_label} pools",
                f"fig_{file_stem}_heatmap_pre_standard.svg",
            ),
            (
                pre_std_rna,
                f"Pre-Treatment Standard ICB Response — {proto_label} (Transcriptomic Complete Matrix, {m_disp})",
                f"{n_rna} RNA-seq biomarkers evaluated across 9 clinical cohorts and 3 {proto_label} pools",
                f"fig_{file_stem}_heatmap_transcriptomic_pre_standard.svg",
            ),
        )
        for sub_df, title, subtitle, fname in std_jobs:
            if sub_df.is_empty():
                continue
            match export_svg_and_png(
                create_auc_heatmap(sub_df, metric=m_key, title=title, subtitle=subtitle, show_cancer_groups=True),
                target_dir / fname,
                target_width_mm=180.0,
                min_font_size=11.0,
                render_png=True,
            ):
                case Success(p):
                    saved_paths.append(p)
                    print(f"Saved: {p}")
                case Failure(err):
                    return Failure(f"Heatmap '{fname}' failed: {err}")

    # Extreme responder ROC-AUC and PR-AUC heatmaps
    for m_key, m_disp in (("roc_auc", "ROC-AUC"), ("pr_auc", "PR-AUC")):
        for sub_df, suffix_lbl, tag_lbl, n_p in (
            (pre_ext, "pre_extreme", "Multi-Omic", n_multi),
            (pre_ext_rna, "transcriptomic_pre_extreme", "Transcriptomic Complete Matrix", n_rna),
        ):
            if not sub_df.is_empty():
                fname = f"fig_{m_key}_heatmap_{suffix_lbl}.svg"
                match export_svg_and_png(
                    create_auc_heatmap(
                        sub_df,
                        metric=m_key,
                        title=f"Pre-Treatment Extreme ICB Response — {proto_label} ({tag_lbl}, {m_disp})",
                        subtitle=f"{n_p} biomarkers evaluated across extreme responders (CR/PR vs PD)",
                        show_cancer_groups=True,
                    ),
                    target_dir / fname,
                    target_width_mm=180.0,
                    min_font_size=11.0,
                    render_png=False,
                ):
                    case Success(p):
                        saved_paths.append(p)
                    case Failure(err):
                        return Failure(f"Heatmap '{fname}' failed: {err}")

    # 2. DerSimonian-Laird Meta-Analytic Forest Summaries (2-panel ROC+PR, 7-panel Multi-Metric, and single panels)
    pre_std_indiv = pre_std.filter(
        (pl.col("pooling_strategy") == "cohort")
        & (~pl.col("cohort_id").str.ends_with("-Combined"))
    )
    if not pre_std_indiv.is_empty():
        avail_metrics = tuple(m_k for m_k, _ in ALL_SEVEN_METRICS if m_k in pre_std_indiv.columns)
        forest_jobs: tuple[tuple[Result[alt.TopLevelMixin, str], str], ...] = (
            (
                create_summary_forest_plot(
                    pre_std_indiv,
                    metric="roc_auc",
                    title=f"Pan-Cancer {proto_label} Meta-Analytic Discrimination ({n_multi} Biomarkers, ROC-AUC)",
                    domain=[0.42, 0.78],
                ),
                "fig_forest_summary_pre_standard.svg",
            ),
            (
                create_summary_forest_plot(
                    pre_std_indiv,
                    metric="pr_auc",
                    title=f"Pan-Cancer {proto_label} Meta-Analytic Precision ({n_multi} Biomarkers, PR-AUC)",
                    domain=[0.22, 0.68],
                ),
                "fig_forest_summary_prauc_pre_standard.svg",
            ),
            (
                create_combined_summary_forest_plot(
                    pre_std_indiv,
                    title=f"Pan-Cancer {proto_label} Meta-Analytic Performance Across {n_multi} Comparator Biomarkers",
                    panel_width=180,
                    roc_domain=[0.42, 0.78],
                    pr_domain=[0.22, 0.68],
                    sort_by="roc_auc",
                ),
                "fig_combined_forest_summary_pre_standard.svg",
            ),
            (
                create_multi_metric_summary_forest_plot(
                    pre_std_indiv,
                    metrics=avail_metrics,
                    title=f"Pan-Cancer {proto_label} Meta-Analytic Performance Across {n_multi} Comparator Biomarkers (7 Metrics)",
                    panel_width=144,
                    sort_by="roc_auc",
                ),
                "fig_multi_metric_forest_summary_pre_standard.svg",
            ),
        )
        for chart_res, fname in forest_jobs:
            match export_svg_and_png(chart_res, target_dir / fname, render_png=True):
                case Success(p):
                    saved_paths.append(p)
                    print(f"Saved: {p}")
                case Failure(err):
                    return Failure(f"Forest plot '{fname}' failed: {err}")

    return Success(tuple(saved_paths))


def run_3e1_plotting(config: Plot3e1Config) -> Result[tuple[Path, ...], str]:
    """Generate LOCO and (if present) 5x5 CV figure suites for all 31 non-deconvolution biomarkers."""
    loco_pq = config.input_dir / "iatlas_benchmark_metrics.parquet"
    if not loco_pq.exists():
        return Failure(f"Benchmark metrics parquet not found: {loco_pq}")

    all_saved: list[Path] = []
    match _render_protocol_suite(loco_pq, config.output_dir):
        case Failure(err):
            return Failure(err)
        case Success(paths):
            all_saved.extend(paths)

    cv_pq = config.input_dir / "iatlas_benchmark_metrics_cv.parquet"
    if cv_pq.exists():
        match _render_protocol_suite(cv_pq, config.output_dir / "cv"):
            case Failure(err):
                return Failure(err)
            case Success(cv_paths):
                all_saved.extend(cv_paths)

    return Success(tuple(all_saved))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Plot 7-metric LOCO and 5x5 CV heatmaps and meta-analytic forest summaries for all 31 non-deconvolution biomarkers."
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=Path("output/manuscript_pipeline/3e1_benchmark_iatlas_icb_predictors"),
        help="Directory containing Stage 3e1 benchmark parquets.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output directory for SVGs and 300 DPI PNGs (defaults to --input-dir).",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    repo_root = find_repo_root()
    in_dir = args.input_dir if args.input_dir.is_absolute() else repo_root / args.input_dir
    out_val = args.output_dir if args.output_dir is not None else in_dir
    out_dir = out_val if out_val.is_absolute() else repo_root / out_val

    match run_3e1_plotting(Plot3e1Config(input_dir=in_dir, output_dir=out_dir)):
        case Success(paths):
            print(f"=== Stage 3e1 Non-Deconvolution Plotting Complete ({len(paths)} figures) ===")
        case Failure(err):
            print(f"Stage 3e1 plotting failed: {err}", file=sys.stderr)
            sys.exit(1)


if __name__ == "__main__":
    main()
