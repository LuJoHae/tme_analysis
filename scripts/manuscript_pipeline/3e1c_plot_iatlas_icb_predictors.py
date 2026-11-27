#!/usr/bin/env python3
"""3e1c_plot_iatlas_icb_predictors.py: Plot ROC-AUC and PR-AUC benchmarks for all 31 non-deconvolution biomarkers.

Reads `iatlas_benchmark_metrics.parquet` from Stage 3e1, strictly excludes `Deconvolution_Inference_Our`,
and generates publication-grade vector figures (SVG) and 300 DPI PNG rasters:
  - Per-cohort + LOCO-standardized pool PR-AUC and ROC-AUC heatmaps (31 multi-omic and 27 RNA-seq biomarkers)
  - Cross-cohort DerSimonian-Laird random-effects meta-analytic ROC-AUC and PR-AUC summary forest plots
  - Coupled 2-panel ROC-AUC + PR-AUC summary forest plot across all 31 comparator biomarkers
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


class Plot3e1Config(BaseModel):
    """Immutable configuration for Stage 3e1 non-deconvolution biomarker plotting."""

    model_config = ConfigDict(frozen=True)

    input_dir: Path
    output_dir: Path


def select_non_deconv_display_data(metrics_df: pl.DataFrame) -> pl.DataFrame:
    """Pure filter isolating non-deconvolution predictors and preferring LOCO-standardized combined pools."""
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
    has_loco = (
        "pooling_strategy" in clean_df.columns
        and "loco_standardized" in clean_df["pooling_strategy"].cast(pl.String).to_list()
    )
    pool_mode = "loco_standardized" if has_loco else "standardized"
    return clean_df.filter(pl.col("pooling_strategy").is_in(["cohort", pool_mode]))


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


def run_3e1_plotting(config: Plot3e1Config) -> Result[tuple[Path, ...], str]:
    """Generate all non-deconvolution ROC-AUC and PR-AUC heatmaps and meta-analytic forest plots."""
    metrics_pq = config.input_dir / "iatlas_benchmark_metrics.parquet"
    if not metrics_pq.exists():
        return Failure(f"Benchmark metrics parquet not found: {metrics_pq}")

    config.output_dir.mkdir(parents=True, exist_ok=True)
    raw_df = pl.read_parquet(metrics_pq)
    display_df = select_non_deconv_display_data(raw_df)
    if display_df.is_empty():
        return Failure("No non-deconvolution benchmark rows available after filtering.")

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

    heatmap_jobs: tuple[tuple[pl.DataFrame, str, str, str, str, bool], ...] = (
        (
            pre_std,
            "roc_auc",
            "Pre-Treatment Standard ICB Response (Multi-Omic, ROC-AUC)",
            f"{n_multi} literature, genomic, and composite biomarkers across 9 cohorts and 3 LOCO pools",
            "fig_roc_auc_heatmap_pre_standard.svg",
            True,
        ),
        (
            pre_std_rna,
            "roc_auc",
            "Pre-Treatment Standard ICB Response (Transcriptomic Complete Matrix, ROC-AUC)",
            f"{n_rna} RNA-seq biomarkers evaluated across 9 clinical cohorts and 3 LOCO pools",
            "fig_roc_auc_heatmap_transcriptomic_pre_standard.svg",
            True,
        ),
        (
            pre_std,
            "pr_auc",
            "Pre-Treatment Standard ICB Response (Multi-Omic, PR-AUC)",
            f"{n_multi} literature, genomic, and composite biomarkers across 9 cohorts and 3 LOCO pools",
            "fig_pr_auc_heatmap_pre_standard.svg",
            True,
        ),
        (
            pre_std_rna,
            "pr_auc",
            "Pre-Treatment Standard ICB Response (Transcriptomic Complete Matrix, PR-AUC)",
            f"{n_rna} RNA-seq biomarkers evaluated across 9 clinical cohorts and 3 LOCO pools",
            "fig_pr_auc_heatmap_transcriptomic_pre_standard.svg",
            True,
        ),
        (
            pre_ext,
            "roc_auc",
            "Pre-Treatment Extreme ICB Response (Multi-Omic, ROC-AUC)",
            f"{n_multi} biomarkers evaluated across extreme responders (CR/PR vs PD)",
            "fig_roc_auc_heatmap_pre_extreme.svg",
            False,
        ),
        (
            pre_ext_rna,
            "roc_auc",
            "Pre-Treatment Extreme ICB Response (Transcriptomic Complete Matrix, ROC-AUC)",
            f"{n_rna} RNA-seq biomarkers evaluated across extreme responders (CR/PR vs PD)",
            "fig_roc_auc_heatmap_transcriptomic_pre_extreme.svg",
            False,
        ),
        (
            pre_ext,
            "pr_auc",
            "Pre-Treatment Extreme ICB Response (Multi-Omic, PR-AUC)",
            f"{n_multi} biomarkers evaluated across extreme responders (CR/PR vs PD)",
            "fig_pr_auc_heatmap_pre_extreme.svg",
            False,
        ),
        (
            pre_ext_rna,
            "pr_auc",
            "Pre-Treatment Extreme ICB Response (Transcriptomic Complete Matrix, PR-AUC)",
            f"{n_rna} RNA-seq biomarkers evaluated across extreme responders (CR/PR vs PD)",
            "fig_pr_auc_heatmap_transcriptomic_pre_extreme.svg",
            False,
        ),
    )

    saved_paths: list[Path] = []
    for sub_df, metric, title, subtitle, fname, render_png in heatmap_jobs:
        if sub_df.is_empty():
            continue
        res = export_svg_and_png(
            create_auc_heatmap(
                sub_df,
                metric=metric,
                title=title,
                subtitle=subtitle,
                show_cancer_groups=True,
            ),
            config.output_dir / fname,
            target_width_mm=180.0,
            min_font_size=11.0,
            render_png=render_png,
        )
        match res:
            case Success(p):
                saved_paths.append(p)
                print(f"Saved: {p}")
            case Failure(err):
                return Failure(f"Heatmap '{fname}' failed: {err}")

    pre_std_indiv = pre_std.filter(
        (pl.col("pooling_strategy") == "cohort")
        & (~pl.col("cohort_id").str.ends_with("-Combined"))
    )
    if not pre_std_indiv.is_empty():
        forest_jobs = (
            (
                create_summary_forest_plot(
                    pre_std_indiv,
                    metric="roc_auc",
                    title=f"Pan-Cancer LOCO Meta-Analytic ICB Response Discrimination ({n_multi} Biomarkers, ROC-AUC)",
                    domain=[0.42, 0.78],
                ),
                "fig_forest_summary_pre_standard.svg",
            ),
            (
                create_summary_forest_plot(
                    pre_std_indiv,
                    metric="pr_auc",
                    title=f"Pan-Cancer LOCO Meta-Analytic ICB Response Precision ({n_multi} Biomarkers, PR-AUC)",
                    domain=[0.22, 0.68],
                ),
                "fig_forest_summary_prauc_pre_standard.svg",
            ),
            (
                create_combined_summary_forest_plot(
                    pre_std_indiv,
                    title=f"Pan-Cancer LOCO Meta-Analytic ICB Response Performance Across {n_multi} Comparator Biomarkers",
                    panel_width=180,
                    roc_domain=[0.42, 0.78],
                    pr_domain=[0.22, 0.68],
                    sort_by="roc_auc",
                ),
                "fig_combined_forest_summary_pre_standard.svg",
            ),
        )
        for chart_res, fname in forest_jobs:
            match export_svg_and_png(chart_res, config.output_dir / fname, render_png=True):
                case Success(p):
                    saved_paths.append(p)
                    print(f"Saved: {p}")
                case Failure(err):
                    return Failure(f"Forest plot '{fname}' failed: {err}")

    return Success(tuple(saved_paths))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Plot ROC-AUC and PR-AUC heatmaps and meta-analytic forest summaries for all 31 non-deconvolution biomarkers."
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=Path("output/manuscript_pipeline/3e1_benchmark_iatlas_icb_predictors"),
        help="Directory containing Stage 3e1 iatlas_benchmark_metrics.parquet.",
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
