"""Altair cross-cohort summary forest and error-bar visualizations with SVG export."""

from __future__ import annotations

import altair as alt
import polars as pl
from returns.result import Failure, Result, Success


from ..evaluation.pooling import MetaAggregationMethod, summarize_cross_cohort_metrics
from .display_labels import with_display_labels


def create_summary_forest_plot(
    benchmark_df: pl.DataFrame,
    metric: str = "roc_auc",
    title: str | None = None,
    width: int | None = None,
    domain: list[float] | None = None,
    method: MetaAggregationMethod = "random_effects",
) -> Result[alt.Chart, str]:
    """Create a publication-grade Altair forest plot showing DerSimonian-Laird meta-analytic metric and 95% CI."""
    try:
        metric_spec_map: dict[str, tuple[str, str, str, str, list[float], str]] = {
            "roc_auc": ("roc_mean", "roc_lower", "roc_upper", "Mean ROC-AUC (95% CI)", [0.44, 0.80], "fixed_0.5"),
            "pr_auc": ("pr_mean", "pr_lower", "pr_upper", "Mean PR-AUC (95% CI)", [0.25, 0.60], "prev"),
            "mcc": ("mcc_mean", "mcc_lower", "mcc_upper", "Mean MCC (95% CI)", [-0.15, 0.45], "fixed_0.0"),
            "f2_score": ("f2_mean", "f2_lower", "f2_upper", "Mean F2 Score (95% CI)", [0.20, 0.72], "f2_prev"),
            "recall": ("recall_mean", "recall_lower", "recall_upper", "Mean Recall (95% CI)", [0.25, 0.85], "fixed_0.5"),
            "precision": ("precision_mean", "precision_lower", "precision_upper", "Mean Precision (95% CI)", [0.20, 0.68], "prev"),
            "accuracy": ("accuracy_mean", "accuracy_lower", "accuracy_upper", "Mean Accuracy (95% CI)", [0.38, 0.78], "fixed_0.5"),
            "brier_score": ("brier_mean", "brier_lower", "brier_upper", "Mean Brier Score (95% CI)", [0.12, 0.34], "fixed_0.25"),
        }
        if metric not in metric_spec_map:
            return Failure(f"Unsupported summary forest metric: '{metric}'.")

        m_mean_col, m_lo_col, m_hi_col, x_title, default_domain, ref_kind = metric_spec_map[metric]
        default_title = f"Cross-Cohort Summary Predictor Performance ({x_title})"
        plot_title = title or default_title

        match summarize_cross_cohort_metrics(with_display_labels(benchmark_df), method=method):
            case Failure(err):
                return Failure(err)
            case Success(meta_df):
                pass

        pred_label_col = "predictor_display"
        lower_is_better = metric == "brier_score"
        summary_df = (
            meta_df.with_columns([
                pl.col(m_mean_col).alias("mean_metric"),
                pl.col(m_lo_col).alias("mean_ci_lower"),
                pl.col(m_hi_col).alias("mean_ci_upper"),
            ])
            .sort("mean_metric", descending=not lower_is_better)
        )

        plot_domain = domain if domain is not None else default_domain
        base_prev_val = (
            float(summary_df["baseline_prevalence"].to_numpy().mean())
            if "baseline_prevalence" in summary_df.columns and not summary_df.is_empty()
            else 0.314
        )
        if ref_kind == "prev":
            ref_val = base_prev_val
        elif ref_kind == "f2_prev":
            ref_val = (5.0 * base_prev_val) / (8.0 * base_prev_val + 1.0)
        elif ref_kind == "fixed_0.0":
            ref_val = 0.0
        elif ref_kind == "fixed_0.25":
            ref_val = 0.25
        else:
            ref_val = 0.50

        base = alt.Chart(summary_df).encode(
            y=alt.Y(
                f"{pred_label_col}:N",
                title="Predictor / Biomarker",
                sort="x" if lower_is_better else "-x",
                axis=alt.Axis(labelLimit=380, labelFontSize=10, titlePadding=15),
            ),
            color=alt.Color("category:N", title="Category"),
        )

        error_bars = base.mark_rule(strokeWidth=2).encode(
            x=alt.X(
                "mean_ci_lower:Q",
                title=x_title,
                scale=alt.Scale(domain=plot_domain),
                axis=alt.Axis(tickCount=4, format=".2f"),
            ),
            x2="mean_ci_upper:Q",
        )

        points = base.mark_point(filled=True, size=70).encode(
            x="mean_metric:Q",
            tooltip=[
                pred_label_col,
                "category",
                alt.Tooltip("mean_metric:Q", format=".3f", title="Mean Metric"),
                alt.Tooltip("mean_ci_lower:Q", format=".3f", title="CI Lower"),
                alt.Tooltip("mean_ci_upper:Q", format=".3f", title="CI Upper"),
                "n_cohorts",
            ],
        )

        ref_line = (
            alt.Chart(pl.DataFrame({"x": [ref_val]}))
            .mark_rule(strokeDash=[4, 4], color="darkgray", strokeWidth=1.5)
            .encode(x="x:Q")
        )

        chart = (error_bars + points + ref_line).properties(
            title=alt.TitleParams(text=plot_title, fontSize=13, anchor="start"),
            width=width if width is not None else 260,
            height=alt.Step(26),
        )

        return Success(chart)
    except Exception as exc:
        return Failure(f"Failed to create summary forest plot: {exc}")


def create_cohort_predictability_forest_plot(
    predictability_df: pl.DataFrame,
    title: str = "Cohort Predictability Index (Mean RNA Biomarker ROC-AUC ± SD)",
    width: int | None = None,
    domain: list[float] | None = None,
    show_y_title: bool = False,
) -> Result[alt.Chart, str]:
    """Create a publication-grade Altair horizontal forest plot ranking cohorts by predictability."""
    try:
        if predictability_df.is_empty():
            return Failure("Predictability DataFrame is empty.")

        # Enrich with human-readable display labels
        df_enriched = with_display_labels(predictability_df)
        cohort_label_col = "cohort_display" if "cohort_display" in df_enriched.columns else "cohort_id"

        # Compute lower and upper error bounds
        annotated = df_enriched.with_columns([
            pl.max_horizontal([pl.col("mean_roc_auc_rna") - pl.col("std_roc_auc_rna"), pl.lit(0.20)]).alias("ci_lower"),
            pl.min_horizontal([pl.col("mean_roc_auc_rna") + pl.col("std_roc_auc_rna"), pl.lit(1.00)]).alias("ci_upper"),
            pl.format("{} (AUC: {}, prev: {}%)", pl.col(cohort_label_col), pl.col("mean_roc_auc_rna").round(2), (pl.col("baseline_prevalence") * 100).round(0)).alias("label"),
        ])

        base = alt.Chart(annotated).encode(
            y=alt.Y(
                f"{cohort_label_col}:N",
                title="Cohort / Clinical Pool" if show_y_title else None,
                sort=alt.EncodingSortField(field="mean_roc_auc_rna", order="descending"),
                axis=alt.Axis(labelLimit=380, labelFontSize=10, titlePadding=110 if show_y_title else 0),
            ),
            color=alt.Color("cancer_type:N", title="Cancer Type"),
        )

        plot_domain = domain if domain is not None else [0.38, 0.88]
        plot_width = width if width is not None else 280

        error_bars = base.mark_rule(strokeWidth=2.2).encode(
            x=alt.X("ci_lower:Q", title="Mean RNA-Seq ROC-AUC (± 1 SD)", scale=alt.Scale(domain=plot_domain)),
            x2="ci_upper:Q",
        )

        points = base.mark_point(filled=True, size=85).encode(
            x="mean_roc_auc_rna:Q",
            tooltip=[
                "cohort_id",
                "cancer_type",
                "pooling_strategy",
                "n_samples",
                "n_responders",
                alt.Tooltip("baseline_prevalence:Q", format=".1%", title="Prevalence"),
                alt.Tooltip("mean_roc_auc_rna:Q", format=".3f", title="Mean RNA AUC"),
                alt.Tooltip("std_roc_auc_rna:Q", format=".3f", title="SD RNA AUC"),
                alt.Tooltip("mean_pr_auc_rna:Q", format=".3f", title="Mean RNA PR-AUC"),
                alt.Tooltip("mean_delta_pr_auc_rna:Q", format=".3f", title="Mean ΔPR-AUC"),
                "best_predictor_rna",
                alt.Tooltip("max_roc_auc_rna:Q", format=".3f", title="Max RNA AUC"),
            ],
        )

        ref_line = (
            alt.Chart(pl.DataFrame({"x": [0.50]}))
            .mark_rule(strokeDash=[4, 4], color="darkgray", strokeWidth=1.5)
            .encode(x="x:Q")
        )

        chart = (error_bars + points + ref_line).properties(
            title=title,
            width=plot_width,
            height=alt.Step(26),
        )

        return Success(chart)
    except Exception as exc:
        return Failure(f"Failed to create cohort predictability forest plot: {exc}")


def create_pooling_comparison_chart(
    benchmark_df: pl.DataFrame,
    title: str = "Impact of Score Standardization on Pooled ROC-AUC",
) -> Result[alt.Chart, str]:
    """Create a publication-grade grouped comparison chart evaluating raw vs training-standardized pooling."""
    try:
        std_candidates = ("loco_standardized", "holdout_standardized", "standardized")
        present_strats = (
            set(benchmark_df["pooling_strategy"].cast(pl.String).to_list())
            if "pooling_strategy" in benchmark_df.columns
            else set()
        )
        std_key = next((s for s in std_candidates if s in present_strats), "loco_standardized")
        pool_df = benchmark_df.filter(pl.col("pooling_strategy").is_in(["raw", std_key]))
        if pool_df.is_empty():
            return Failure(
                f"No pooled cohort records with pooling_strategy in ['raw', '{std_key}']."
            )

        # Enrich with human-readable display labels
        pool_enriched = with_display_labels(pool_df)
        c_label = "cohort_display" if "cohort_display" in pool_enriched.columns else "cohort_id"

        # Aggregate mean ROC-AUC and average confidence bounds across predictors per pool and strategy
        summary_df = (
            pool_enriched.group_by([c_label, "cohort_id", "pooling_strategy"])
            .agg([
                pl.col("roc_auc").mean().alias("mean_auc"),
                pl.col("roc_auc_ci_lower").mean().alias("ci_lower"),
                pl.col("roc_auc_ci_upper").mean().alias("ci_upper"),
                pl.col("pr_auc").mean().alias("mean_pr"),
                pl.col("delta_pr_auc").mean().alias("mean_delta_pr"),
                pl.len().alias("n_predictors"),
            ])
            .with_columns(
                pl.format("{}", pl.col("mean_auc").round(3)).alias("display_text")
            )
            .sort(c_label)
        )

        base = alt.Chart(summary_df).encode(
            x=alt.X(
                f"{c_label}:N",
                title="Combined Cohort Pool",
                axis=alt.Axis(labelAngle=0, titleFontSize=12, labelFontSize=11),
            ),
            xOffset=alt.XOffset("pooling_strategy:N", sort=["raw", std_key]),
            color=alt.Color(
                "pooling_strategy:N",
                title="Pooling Strategy",
                scale=alt.Scale(
                    domain=["raw", std_key],
                    range=["#8c96c6", "#2b8cbe"],
                ),
                legend=alt.Legend(titleFontSize=11, labelFontSize=10),
            ),
        )

        bars = base.mark_bar(width=28, cornerRadiusTopLeft=3, cornerRadiusTopRight=3).encode(
            y=alt.Y(
                "mean_auc:Q",
                title="Mean ROC-AUC across Predictors",
                scale=alt.Scale(domain=[0.50, 0.65], zero=False, clamp=True),
                axis=alt.Axis(titleFontSize=12, labelFontSize=11),
            ),
            tooltip=[
                "cohort_id",
                "pooling_strategy",
                alt.Tooltip("mean_auc:Q", format=".3f", title="Mean ROC-AUC"),
                alt.Tooltip("ci_lower:Q", format=".3f", title="CI Lower"),
                alt.Tooltip("ci_upper:Q", format=".3f", title="CI Upper"),
                alt.Tooltip("mean_pr:Q", format=".3f", title="Mean PR-AUC"),
                alt.Tooltip("mean_delta_pr:Q", format=".3f", title="Mean ΔPR-AUC"),
                "n_predictors",
            ],
        )

        error_bars = base.mark_rule(strokeWidth=1.8, color="#252525").encode(
            y="ci_lower:Q",
            y2="ci_upper:Q",
        )

        text = base.mark_text(
            baseline="bottom",
            dy=-5,
            fontSize=11,
            fontWeight="bold",
        ).encode(
            y="mean_auc:Q",
            text="display_text:N",
        )

        ref_line = (
            alt.Chart(pl.DataFrame({"y": [0.50]}))
            .mark_rule(strokeDash=[4, 4], color="darkgray", strokeWidth=1.5)
            .encode(y="y:Q")
        )

        chart = (
            (bars + error_bars + text + ref_line)
            .properties(
                title=title,
                width=360,
                height=260,
            )
        )

        return Success(chart)
    except Exception as exc:
        return Failure(f"Failed to create pooling comparison chart: {exc}")


def create_combined_summary_forest_plot(
    benchmark_df: pl.DataFrame,
    title: str | None = "Pan-Cancer Meta-Analytic ICB Response Performance Across 32 Biomarkers",
    panel_width: int = 180,
    roc_domain: list[float] | None = None,
    pr_domain: list[float] | None = None,
    sort_by: str = "roc_auc",
    spacing: int = 15,
    method: MetaAggregationMethod = "random_effects",
) -> Result[alt.HConcatChart, str]:
    """Create a publication-grade two-panel forest plot (ROC-AUC and PR-AUC) with a single shared y-axis.

    Panel A (Left): Discrimination (ROC-AUC) with complete predictor y-axis labels.
    Panel B (Right): Precision (PR-AUC) with y-axis labels and ticks suppressed.
    """
    try:
        match summarize_cross_cohort_metrics(with_display_labels(benchmark_df), method=method):
            case Failure(err):
                return Failure(err)
            case Success(summary_df):
                pass

        pred_label_col = "predictor_display"

        # Determine predictor ordering for y-axis (top-to-bottom in Altair domain)
        match sort_by:
            case "roc_auc":
                sorted_df = summary_df.sort("roc_mean", descending=True)
            case "pr_auc":
                sorted_df = summary_df.sort("pr_mean", descending=True)
            case "alphabetical":
                sorted_df = summary_df.sort(pred_label_col, descending=False)
            case _:
                sorted_df = summary_df.sort("roc_mean", descending=True)

        predictor_order = sorted_df[pred_label_col].to_list()

        # Scale domains and reference lines
        roc_plot_domain = roc_domain if roc_domain is not None else [0.45, 0.80]
        pr_plot_domain = pr_domain if pr_domain is not None else [0.25, 0.60]

        ref_val_roc = 0.50
        ref_val_pr = (
            float(sorted_df["baseline_prevalence"].mean())
            if "baseline_prevalence" in sorted_df.columns
            else 0.314
        )

        legend = alt.Legend(
            orient="bottom",
            direction="horizontal",
            title="Category",
            titleOrient="left",
            titleFontSize=12.5,
            titleFontWeight="bold",
            labelFontSize=11.5,
            symbolSize=100,
            padding=12,
            columnPadding=16,
        )

        # Panel A: ROC-AUC (Left Panel, with Y-axis labels)
        base_roc = alt.Chart(sorted_df).encode(
            y=alt.Y(
                f"{pred_label_col}:N",
                title="Predictor / Biomarker",
                scale=alt.Scale(domain=predictor_order),
                axis=alt.Axis(
                    labelLimit=380,
                    labelFontSize=11.5,
                    titleFontSize=13,
                    titleFontWeight="bold",
                    titlePadding=15,
                ),
            ),
            color=alt.Color("category:N", title="Category", legend=legend),
        )

        error_bars_roc = base_roc.mark_rule(strokeWidth=2).encode(
            x=alt.X(
                "roc_lower:Q",
                title="Mean ROC-AUC (95% CI)",
                scale=alt.Scale(domain=roc_plot_domain),
                axis=alt.Axis(
                    tickCount=4,
                    format=".2f",
                    labelFontSize=11,
                    titleFontSize=12.5,
                    titleFontWeight="bold",
                    titlePadding=10,
                ),
            ),
            x2="roc_upper:Q",
        )

        points_roc = base_roc.mark_point(filled=True, size=75).encode(
            x="roc_mean:Q",
            tooltip=[
                pred_label_col,
                "category",
                alt.Tooltip("roc_mean:Q", format=".3f", title="Mean ROC-AUC"),
                alt.Tooltip("roc_lower:Q", format=".3f", title="ROC-AUC CI Lower"),
                alt.Tooltip("roc_upper:Q", format=".3f", title="ROC-AUC CI Upper"),
                "n_cohorts",
            ],
        )

        ref_line_roc = (
            alt.Chart(pl.DataFrame({"x": [ref_val_roc]}))
            .mark_rule(strokeDash=[4, 4], color="darkgray", strokeWidth=1.5)
            .encode(x="x:Q")
        )

        panel_roc = (error_bars_roc + points_roc + ref_line_roc).properties(
            width=panel_width,
            height=alt.Step(26),
        )

        # Panel B: PR-AUC (Right Panel, Y-axis labels and ticks suppressed)
        base_pr = alt.Chart(sorted_df).encode(
            y=alt.Y(
                f"{pred_label_col}:N",
                title=None,
                scale=alt.Scale(domain=predictor_order),
                axis=alt.Axis(labels=False, ticks=False, domain=False),
            ),
            color=alt.Color("category:N", title="Category", legend=legend),
        )

        error_bars_pr = base_pr.mark_rule(strokeWidth=2).encode(
            x=alt.X(
                "pr_lower:Q",
                title="Mean PR-AUC (95% CI)",
                scale=alt.Scale(domain=pr_plot_domain),
                axis=alt.Axis(
                    tickCount=4,
                    format=".2f",
                    labelFontSize=11,
                    titleFontSize=12.5,
                    titleFontWeight="bold",
                    titlePadding=10,
                ),
            ),
            x2="pr_upper:Q",
        )

        points_pr = base_pr.mark_point(filled=True, size=75).encode(
            x="pr_mean:Q",
            tooltip=[
                pred_label_col,
                "category",
                alt.Tooltip("pr_mean:Q", format=".3f", title="Mean PR-AUC"),
                alt.Tooltip("pr_lower:Q", format=".3f", title="PR-AUC CI Lower"),
                alt.Tooltip("pr_upper:Q", format=".3f", title="PR-AUC CI Upper"),
                "n_cohorts",
            ],
        )

        ref_line_pr = (
            alt.Chart(pl.DataFrame({"x": [ref_val_pr]}))
            .mark_rule(strokeDash=[4, 4], color="darkgray", strokeWidth=1.5)
            .encode(x="x:Q")
        )

        panel_pr = (error_bars_pr + points_pr + ref_line_pr).properties(
            width=panel_width,
            height=alt.Step(26),
        )

        combined = (
            alt.hconcat(panel_roc, panel_pr, spacing=spacing)
            .resolve_scale(y="shared")
            .resolve_legend(color="shared")
        )

        if title:
            combined = combined.properties(
                title=alt.TitleParams(text=title, fontSize=15, fontWeight="bold", anchor="start")
            )

        return Success(combined)
    except Exception as exc:
        return Failure(f"Failed to create combined summary forest plot: {exc}")


def create_multi_metric_summary_forest_plot(
    benchmark_df: pl.DataFrame,
    metrics: tuple[str, ...] = (
        "roc_auc",
        "pr_auc",
        "mcc",
        "f2_score",
        "recall",
        "precision",
        "accuracy",
    ),
    title: str | None = "Pan-Cancer Meta-Analytic ICB Response Performance Across 7 Metrics",
    panel_width: int = 144,
    sort_by: str = "roc_auc",
    spacing: int = 14,
    method: MetaAggregationMethod = "random_effects",
) -> Result[alt.HConcatChart, str]:
    """Create a multi-panel side-by-side meta-analytic forest plot across all requested metrics."""
    try:
        if not metrics:
            return Failure("At least one metric must be specified.")

        match summarize_cross_cohort_metrics(with_display_labels(benchmark_df), method=method):
            case Failure(err):
                return Failure(err)
            case Success(summary_df):
                pass

        panel_specs: dict[str, tuple[str, str, str, str, list[float], str]] = {
            "roc_auc": ("roc_mean", "roc_lower", "roc_upper", "ROC-AUC (95% CI)", [0.42, 0.78], "fixed_0.5"),
            "pr_auc": ("pr_mean", "pr_lower", "pr_upper", "PR-AUC (95% CI)", [0.20, 0.68], "prev"),
            "mcc": ("mcc_mean", "mcc_lower", "mcc_upper", "MCC (95% CI)", [-0.15, 0.45], "fixed_0.0"),
            "f2_score": ("f2_mean", "f2_lower", "f2_upper", "F2 Score (95% CI)", [0.20, 0.72], "f2_prev"),
            "recall": ("recall_mean", "recall_lower", "recall_upper", "Recall (95% CI)", [0.22, 0.86], "fixed_0.5"),
            "precision": ("precision_mean", "precision_lower", "precision_upper", "Precision (95% CI)", [0.20, 0.68], "prev"),
            "accuracy": ("accuracy_mean", "accuracy_lower", "accuracy_upper", "Accuracy (95% CI)", [0.38, 0.78], "fixed_0.5"),
            "brier_score": ("brier_mean", "brier_lower", "brier_upper", "Brier (95% CI)", [0.14, 0.34], "fixed_0.25"),
        }

        for m_name in metrics:
            if m_name not in panel_specs:
                return Failure(f"Unsupported metric '{m_name}' in create_multi_metric_summary_forest_plot.")

        pred_label_col = "predictor_display"
        sort_col_map = {k: v[0] for k, v in panel_specs.items()}
        if sort_by == "alphabetical":
            sorted_df = summary_df.sort(pred_label_col, descending=False)
        else:
            s_col = sort_col_map.get(sort_by, "roc_mean")
            sorted_df = summary_df.sort(s_col, descending=True)

        predictor_order = sorted_df[pred_label_col].to_list()
        full_cov = sorted_df.filter(pl.col("n_cohorts") == sorted_df["n_cohorts"].max())
        base_prev = float(
            full_cov["baseline_prevalence"].mean()
            if not full_cov.is_empty() and "baseline_prevalence" in full_cov.columns
            else (sorted_df["baseline_prevalence"].mean() if "baseline_prevalence" in sorted_df.columns else 0.314)
        )
        f2_prev = (5.0 * base_prev) / (8.0 * base_prev + 1.0)

        legend = alt.Legend(
            orient="bottom",
            direction="horizontal",
            title="Biomarker Category",
            titleOrient="left",
            titleFontSize=12.5,
            titleFontWeight="bold",
            labelFontSize=11.5,
            symbolSize=95,
            padding=12,
            columnPadding=18,
        )

        is_our_pred = alt.datum[pred_label_col] == "Deconvolution Inference (Our)"
        is_our_tick = alt.datum.value == "Deconvolution Inference (Our)"

        panels: list[alt.LayerChart] = []
        for idx, m_key in enumerate(metrics):
            mean_c, lo_c, hi_c, x_lbl, dom_default, ref_kind = panel_specs[m_key]
            # Expand domain smoothly if any empirical mean or CI exceeds default bounds
            emp_lo = float(min(sorted_df[lo_c].min() or dom_default[0], sorted_df[mean_c].min() or dom_default[0]))
            emp_hi = float(max(sorted_df[hi_c].max() or dom_default[1], sorted_df[mean_c].max() or dom_default[1]))
            d_lo = round(min(dom_default[0], emp_lo - 0.02), 2)
            d_hi = round(max(dom_default[1], emp_hi + 0.02), 2)
            dom = [d_lo, d_hi]
            tick_vals = [d_lo, round(0.5 * (d_lo + d_hi), 2), d_hi]

            if ref_kind == "prev":
                ref_x = base_prev
            elif ref_kind == "f2_prev":
                ref_x = f2_prev
            elif ref_kind == "fixed_0.0":
                ref_x = 0.0
            elif ref_kind == "fixed_0.25":
                ref_x = 0.25
            else:
                ref_x = 0.50

            y_enc = (
                alt.Y(
                    f"{pred_label_col}:N",
                    title="Predictor / Biomarker",
                    scale=alt.Scale(domain=predictor_order),
                    axis=alt.Axis(
                        labelLimit=380,
                        minExtent=255,
                        maxExtent=320,
                        labelFontSize=11.5,
                        labelFontWeight=alt.condition(is_our_tick, alt.value("bold"), alt.value("normal")),
                        titleFontSize=13,
                        titleFontWeight="bold",
                        titlePadding=14,
                    ),
                )
                if idx == 0
                else alt.Y(
                    f"{pred_label_col}:N",
                    title=None,
                    scale=alt.Scale(domain=predictor_order),
                    axis=alt.Axis(labels=False, ticks=False, domain=False),
                )
            )

            x_scale = alt.Scale(domain=dom, clamp=True, nice=False)
            base_p = alt.Chart(sorted_df).encode(
                y=y_enc,
                color=alt.Color("category:N", title="Biomarker Category", legend=legend),
            )

            rules = base_p.mark_rule(clip=True).encode(
                x=alt.X(
                    f"{lo_c}:Q",
                    title=x_lbl,
                    scale=x_scale,
                    axis=alt.Axis(
                        values=tick_vals,
                        format=".2f",
                        labelFlush=False,
                        labelFontSize=10.5,
                        titleFontSize=11.5,
                        titleFontWeight="bold",
                        titlePadding=8,
                    ),
                ),
                x2=f"{hi_c}:Q",
                strokeWidth=alt.condition(is_our_pred, alt.value(2.8), alt.value(1.9)),
            )

            pts = base_p.mark_point(filled=True, opacity=1.0, clip=True).encode(
                x=alt.X(f"{mean_c}:Q", scale=x_scale),
                size=alt.condition(is_our_pred, alt.value(105), alt.value(65)),
                stroke=alt.condition(is_our_pred, alt.value("#0F172A"), alt.value("transparent")),
                strokeWidth=alt.condition(is_our_pred, alt.value(1.1), alt.value(0.0)),
                tooltip=[
                    pred_label_col,
                    "category",
                    alt.Tooltip(f"{mean_c}:Q", format=".3f", title=x_lbl),
                    alt.Tooltip(f"{lo_c}:Q", format=".3f", title="95% CI Lower"),
                    alt.Tooltip(f"{hi_c}:Q", format=".3f", title="95% CI Upper"),
                    "n_cohorts",
                ],
            )

            ref_rule = (
                alt.Chart(pl.DataFrame({"x": [ref_x]}))
                .mark_rule(strokeDash=[4, 4], color="#64748B", strokeWidth=1.4, clip=True)
                .encode(x=alt.X("x:Q", scale=x_scale))
            )

            panels.append(
                (ref_rule + rules + pts).properties(
                    width=panel_width,
                    height=alt.Step(25),
                )
            )

        combined = (
            alt.hconcat(*panels, spacing=spacing)
            .resolve_scale(y="shared")
            .resolve_legend(color="shared")
        )
        if title:
            combined = combined.properties(
                title=alt.TitleParams(text=title, fontSize=15, fontWeight="bold", anchor="start")
            )

        return Success(combined)
    except Exception as exc:
        return Failure(f"Failed to create multi-metric summary forest plot: {exc}")
