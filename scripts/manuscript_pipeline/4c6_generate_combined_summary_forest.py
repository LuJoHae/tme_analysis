#!/usr/bin/env python3
"""Generate publication-grade 2-panel (ROC+PR) and 7-panel multi-metric meta-analytic forest summary plots.

Supports both 9-Trial LOCO (`iatlas_benchmark_metrics.parquet`) and 5x5 Stratified CV (`iatlas_benchmark_metrics_cv.parquet`).
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

import altair as alt
import polars as pl
from returns.maybe import Nothing, Some
from returns.result import Failure, Result, Success

REPO_ROOT = Path(__file__).resolve().parents[2]
for extra_path in (
    REPO_ROOT,
    REPO_ROOT / "packages" / "tme_response" / "src",
    REPO_ROOT / "packages" / "plotting_utils" / "src",
):
    if str(extra_path) not in sys.path:
        sys.path.insert(0, str(extra_path))

from plotting_utils import rasterize_svg_to_png  # noqa: E402
from scripts.manuscript_pipeline._helpers.paths import resolve_upstream_artifact  # noqa: E402
from tme_response.visualization import (  # noqa: E402
    create_combined_summary_forest_plot,
    create_multi_metric_summary_forest_plot,
    export_chart_svg,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate 2-panel and 7-panel meta-analytic summary forest plots (LOCO and 5x5 CV)."
    )
    parser.add_argument(
        "--parquet",
        type=Path,
        default=Path(
            "output/manuscript_pipeline/3e5_integrate_deconvolution_our/iatlas_benchmark_metrics.parquet"
        ),
        help="Path to iAtlas 32-biomarker LOCO benchmark metrics parquet file.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("output/manuscript_pipeline/4c6_generate_combined_summary_forest"),
        help="Directory to save the generated SVGs and 300 DPI PNGs.",
    )
    parser.add_argument(
        "--sort",
        type=str,
        default="roc_auc",
        choices=["roc_auc", "pr_auc", "mcc", "f2_score", "alphabetical"],
        help="Ordering strategy for predictors along the shared y-axis.",
    )
    parser.add_argument(
        "--panel-width",
        type=int,
        default=180,
        help="Width in pixels for each panel in the 2-panel ROC+PR plot.",
    )
    parser.add_argument(
        "--filename",
        type=str,
        default="fig_table_s2_combined_forest_summary.svg",
        help="Base filename for the 2-panel LOCO output SVG.",
    )
    return parser.parse_args()


def _export_chart(chart_res: Result[alt.TopLevelMixin, str], svg_path: Path) -> None:
    match chart_res:
        case Failure(err):
            print(f"Plot generation failed ({svg_path.name}): {err}", file=sys.stderr)
            sys.exit(1)
        case Success(chart):
            svg_path.parent.mkdir(parents=True, exist_ok=True)
            match export_chart_svg(chart, svg_path):
                case Failure(err):
                    print(f"Failed to export SVG ({svg_path.name}): {err}", file=sys.stderr)
                    sys.exit(1)
                case Success(saved_path):
                    print(f"Successfully saved SVG: {saved_path}")
            _ = rasterize_svg_to_png(svg_path, svg_path.with_suffix(".png"), scale=3.125, background="white")


def _extract_indiv_pre_standard(raw_df: pl.DataFrame) -> pl.DataFrame:
    indiv_df = raw_df.filter(
        (pl.col("time_stratum") == "Pre")
        & (pl.col("response_stratum") == "Standard")
        & (pl.col("pooling_strategy") == "cohort")
        & (~pl.col("cohort_id").str.ends_with("-Combined"))
    )
    return (
        indiv_df
        if not indiv_df.is_empty()
        else raw_df.filter(
            (pl.col("cohort_id") == "PanCancer-Combined")
            & (pl.col("time_stratum") == "Pre")
            & (pl.col("response_stratum") == "Standard")
            & (pl.col("pooling_strategy").is_in(["loco_standardized", "standardized"]))
        )
    )


def main() -> None:
    args = parse_args()

    parquet_path = args.parquet
    if not parquet_path.exists():
        match resolve_upstream_artifact(
            "iatlas_benchmark_metrics.parquet",
            ("3e5_integrate_deconvolution_our", "3e4_update_texh_benchmark", "3e1_benchmark_iatlas_icb_predictors"),
            fallback_dirs=(Path("output/benchmarks/iatlas_roc_auc"),),
        ):
            case Some(found):
                parquet_path = found
            case Nothing:
                print(f"Error: Parquet file not found at {args.parquet}", file=sys.stderr)
                sys.exit(1)

    raw_df = pl.read_parquet(parquet_path)
    loco_indiv = _extract_indiv_pre_standard(raw_df)
    if loco_indiv.is_empty():
        print("Error: No Pre_Standard benchmark records found.", file=sys.stderr)
        sys.exit(1)

    _export_chart(
        create_combined_summary_forest_plot(
            loco_indiv,
            title="Pan-Cancer LOCO Meta-Analytic ICB Response Performance Across 32 Biomarkers",
            panel_width=args.panel_width,
            roc_domain=[0.42, 0.80],
            pr_domain=[0.22, 0.68],
            sort_by=args.sort,
            spacing=15,
        ),
        args.output_dir / args.filename,
    )

    avail_metrics = tuple(
        m for m in ("roc_auc", "pr_auc", "mcc", "f2_score", "recall", "precision", "accuracy")
        if m in loco_indiv.columns
    )
    _export_chart(
        create_multi_metric_summary_forest_plot(
            loco_indiv,
            metrics=avail_metrics,
            title="Pan-Cancer LOCO Meta-Analytic ICB Response Performance Across 32 Biomarkers (7 Metrics)",
            panel_width=144,
            sort_by=args.sort,
        ),
        args.output_dir / "fig_multi_metric_forest_summary.svg",
    )

    cv_pq = parquet_path.with_name("iatlas_benchmark_metrics_cv.parquet")
    if cv_pq.exists():
        cv_indiv = _extract_indiv_pre_standard(pl.read_parquet(cv_pq))
        if not cv_indiv.is_empty():
            cv_metrics = tuple(
                m for m in ("roc_auc", "pr_auc", "mcc", "f2_score", "recall", "precision", "accuracy")
                if m in cv_indiv.columns
            )
            _export_chart(
                create_multi_metric_summary_forest_plot(
                    cv_indiv,
                    metrics=cv_metrics,
                    title="Pan-Cancer 5x5 Stratified CV Meta-Analytic Performance Across 32 Biomarkers (7 Metrics)",
                    panel_width=144,
                    sort_by=args.sort,
                ),
                args.output_dir / "fig_multi_metric_forest_summary_cv.svg",
            )


if __name__ == "__main__":
    main()
