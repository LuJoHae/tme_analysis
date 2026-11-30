"""Altair publication-grade ROC-AUC heatmap visualizations with SVG export."""

from __future__ import annotations

from typing import Literal, Sequence
import altair as alt
import polars as pl
from returns.result import Failure, Result, Success


from ..evaluation.pooling import summarize_cross_cohort_metrics
from .display_labels import (
    CANONICAL_CANCER_ORDER,
    COHORT_METADATA_MAP,
    get_canonical_cohort_order,
    get_compact_cohort_display_label,
    normalize_cancer_type,
    with_display_labels,
)


def create_cancer_group_track(
    cohort_order: Sequence[str],
    df: pl.DataFrame,
    x_col: str = "cohort_display",
    col_width: float = 68.0,
    track_height: float = 40.0,
) -> alt.TopLevelMixin:
    """Create a publication-grade spanning cancer type grouping track to place above an AUC heatmap.

    Groups consecutive cohorts sharing the same cancer type (or pooled category) into
    labeled rectangular wireframe boxes aligned with the heatmap columns.
    """
    cohort_to_group: dict[str, str] = {}
    cols_to_select = [
        c for c in [x_col, "cohort_id", "cancer_type", "pooling_strategy"] if c in df.columns
    ]
    sub_df = df.select(cols_to_select).unique()

    strat_vals = (
        set(sub_df["pooling_strategy"].cast(pl.String).to_list())
        if "pooling_strategy" in sub_df.columns
        else set()
    )
    has_loco_pool = "loco_standardized" in strat_vals
    has_cv_pool = "cv_pooled" in strat_vals

    for row in sub_df.iter_rows(named=True):
        label = str(row.get(x_col) or row.get("cohort_id") or "")
        cid = str(row.get("cohort_id") or "")
        strat = str(row.get("pooling_strategy") or "")
        ctype = str(row.get("cancer_type") or "")
        meta = COHORT_METADATA_MAP.get(cid, {})

        if (
            strat in ("standardized", "loco_standardized", "holdout_standardized", "cv_pooled")
            or "Combined" in label
            or "Combined" in cid
            or "prefix" in meta
        ):
            group = "Combined Pools"
        elif ctype:
            group = normalize_cancer_type(ctype)
        elif "cancer" in meta:
            group = normalize_cancer_type(str(meta["cancer"]))
        else:
            group = "Other"

        cohort_to_group[label] = group
        if cid:
            cohort_to_group[cid] = group

    def _lookup_group(cohort_str: str) -> str:
        if cohort_str in cohort_to_group:
            return cohort_to_group[cohort_str]
        if "Combined" in cohort_str:
            return "Combined Pools"
        for cid, meta in COHORT_METADATA_MAP.items():
            if cid in cohort_str or str(meta.get("author", "___")) in cohort_str:
                return normalize_cancer_type(str(meta.get("cancer", "Other")))
        for canonical in CANONICAL_CANCER_ORDER:
            if canonical.lower() in cohort_str.lower():
                return canonical
        return "Other"

    # Find contiguous runs of the same cancer group in cohort_order
    runs: list[tuple[str, int, int]] = []
    for idx, c in enumerate(cohort_order):
        grp = _lookup_group(c)
        if not runs or runs[-1][0] != grp:
            runs.append((grp, idx, idx + 1))
        else:
            prev_grp, start_idx, _ = runs[-1]
            runs[-1] = (prev_grp, start_idx, idx + 1)

    total_width = float(len(cohort_order) * col_width)

    line1_list: list[str] = []
    line2_list: list[str] = []
    x_start_list: list[float] = []
    x_end_list: list[float] = []
    x_mid_list: list[float] = []
    fill_list: list[str] = []

    for i, (grp, start_idx, end_idx) in enumerate(runs):
        xs = float(start_idx * col_width)
        xe = float(end_idx * col_width)
        xm = (xs + xe) / 2.0

        match grp:
            case "Clear Cell Renal Cell Carcinoma" | "Clear Cell Renal Cell":
                l1, l2 = "Clear Cell Renal", "Cell Carcinoma"
            case "Melanoma":
                l1, l2 = "Melanoma", ""
            case "Pancreatic Ductal":
                l1, l2 = "Pancreatic", "Ductal"
            case "Triple Negative Breast":
                l1, l2 = "Triple-Neg.", "Breast"
            case "Urothelial Bladder":
                l1, l2 = "Urothelial", "Bladder"
            case "Combined Pools":
                l1, l2 = (
                    ("Combined CV", "Cohort Pools")
                    if has_cv_pool
                    else (
                        ("Combined LOCO", "Cohort Pools")
                        if has_loco_pool
                        else ("Combined Standardized", "Cohort Pools")
                    )
                )
            case _ if " " in grp:
                parts = grp.split(" ", 1)
                l1, l2 = parts[0], parts[1]
            case _:
                l1, l2 = grp, ""

        fill = (
            "#E2E8F0"
            if grp == "Combined Pools"
            else ("#F1F5F9" if i % 2 == 0 else "#FFFFFF")
        )

        line1_list.append(l1)
        line2_list.append(l2)
        x_start_list.append(xs)
        x_end_list.append(xe)
        x_mid_list.append(xm)
        fill_list.append(fill)

    groups_data = pl.DataFrame({
        "line1": line1_list,
        "line2": line2_list,
        "x_start": x_start_list,
        "x_end": x_end_list,
        "x_mid": x_mid_list,
        "fill_color": fill_list,
    })

    base_track = alt.Chart(groups_data).encode(
        x=alt.X("x_start:Q", scale=alt.Scale(domain=[0.0, total_width]), axis=None),
        x2="x_end:Q",
    )
    rect = base_track.mark_rect(stroke="#94A3B8", strokeWidth=0.75).encode(
        color=alt.Color("fill_color:N", scale=None),
    )

    layers: list[alt.Chart] = [rect]

    single_line_data = groups_data.filter(pl.col("line2") == "")
    if not single_line_data.is_empty():
        t_single = alt.Chart(single_line_data).mark_text(
            baseline="middle",
            fontSize=12.0,
            fontWeight="bold",
            color="#0F172A",
            dy=0,
        ).encode(
            x=alt.X("x_mid:Q", scale=alt.Scale(domain=[0.0, total_width]), axis=None),
            text="line1:N",
        )
        layers.append(t_single)

    two_lines_data = groups_data.filter(pl.col("line2") != "")
    if not two_lines_data.is_empty():
        t1 = alt.Chart(two_lines_data).mark_text(
            baseline="middle",
            fontSize=11.0,
            fontWeight="bold",
            color="#0F172A",
            dy=-7.5,
        ).encode(
            x=alt.X("x_mid:Q", scale=alt.Scale(domain=[0.0, total_width]), axis=None),
            text="line1:N",
        )
        t2 = alt.Chart(two_lines_data).mark_text(
            baseline="middle",
            fontSize=11.0,
            fontWeight="bold",
            color="#0F172A",
            dy=7.5,
        ).encode(
            x=alt.X("x_mid:Q", scale=alt.Scale(domain=[0.0, total_width]), axis=None),
            text="line2:N",
        )
        layers.extend([t1, t2])

    track_chart = alt.layer(*layers).properties(
        width=total_width,
        height=track_height,
        title=alt.TitleParams(
            text="Cancer Type Grouping",
            fontSize=12.5,
            fontWeight="bold",
            color="#475569",
            anchor="start",
        ),
    )
    return track_chart


def create_auc_heatmap(
    benchmark_df: pl.DataFrame,
    metric: str = "roc_auc",
    title: str | None = "Immunotherapy Response Predictor Performance",
    subtitle: str | None = None,
    cohort_sort: Sequence[str] | Literal["auto"] | None = "auto",
    show_cancer_groups: bool = False,
) -> Result[alt.TopLevelMixin, str]:
    """Create a publication-grade Altair heatmap displaying discrimination metrics across predictors and cohorts.

    Supports metric="roc_auc", metric="pr_auc" (cell text = exact PR-AUC, cell fill = prevalence-calibrated
    excess precision ΔPR-AUC = PR-AUC − ORR), or metric="delta_pr_auc".
    Orders predictor rows by the 9-cohort DerSimonian-Laird random-effects meta-analytic mean when CI columns
    are available, ensuring exact consistency with summary forest plots.
    """
    try:
        if metric not in benchmark_df.columns:
            return Failure(f"Metric '{metric}' not found in benchmark data.")

        # Enrich with human-readable display labels
        df_enriched = with_display_labels(benchmark_df)

        p_col_map = {
            "roc_auc": "p_value_vs_half",
            "pr_auc": "p_value_prauc",
            "delta_pr_auc": "p_value_prauc",
            "mcc": "p_value_mcc",
            "f2_score": "p_value_f2",
            "recall": "p_value_recall",
            "precision": "p_value_precision",
            "accuracy": "p_value_accuracy",
        }
        cand_p = p_col_map.get(metric, "")
        p_col = cand_p if cand_p and cand_p in df_enriched.columns else ""
        has_p = bool(p_col)

        formatted_val = pl.col(metric).map_elements(
            lambda v: f"{float(v):.2f}", return_dtype=pl.String
        )
        if has_p:
            df_annotated = df_enriched.with_columns(
                pl.when(pl.col(p_col) < 0.01)
                .then(pl.concat_str([formatted_val, pl.lit("**")]))
                .when(pl.col(p_col) < 0.05)
                .then(pl.concat_str([formatted_val, pl.lit("*")]))
                .otherwise(formatted_val)
                .alias("display_text")
            )
        else:
            df_annotated = df_enriched.with_columns(formatted_val.alias("display_text"))

        # Concise 1-to-1 per-cohort x-axis labels (using max-coverage n & ORR per cohort_id so multi-omic TMB subsets never split columns)
        if show_cancer_groups and "cohort_id" in df_annotated.columns:
            show_orr = metric in ("pr_auc", "delta_pr_auc", "precision", "f2_score")
            cid_to_axis_label: dict[str, str] = {}
            sort_cols = ["cohort_id"] + (["n_samples"] if "n_samples" in df_annotated.columns else [])
            cohort_ref_df = (
                df_annotated.sort(sort_cols, descending=[False, True] if len(sort_cols) == 2 else [False])
                .unique(subset=["cohort_id"], maintain_order=True)
            )
            for r in cohort_ref_df.iter_rows(named=True):
                cid_r = str(r["cohort_id"])
                ct_r = str(r["cancer_type"]) if r.get("cancer_type") is not None else None
                ns_r = int(str(r["n_samples"])) if r.get("n_samples") is not None else None
                bp_r = float(str(r["baseline_prevalence"])) if r.get("baseline_prevalence") is not None else None
                cid_to_axis_label[cid_r] = get_compact_cohort_display_label(
                    cid_r, ct_r, ns_r, bp_r, show_orr=show_orr
                )

            df_annotated = df_annotated.with_columns(
                pl.col("cohort_id")
                .map_elements(lambda c: cid_to_axis_label.get(str(c), str(c)), return_dtype=pl.String)
                .alias("cohort_axis_label")
            )
            x_col = "cohort_axis_label"
        else:
            x_col = "cohort_display" if "cohort_display" in df_annotated.columns else "cohort_id"

        y_col = "predictor_display" if "predictor_display" in df_annotated.columns else "predictor_name"
        prev_expr = (
            pl.col("baseline_prevalence").cast(pl.Float64)
            if "baseline_prevalence" in df_annotated.columns
            else pl.lit(0.314286)
        )

        match metric:
            case "roc_auc":
                df_annotated = df_annotated.with_columns(pl.col("roc_auc").cast(pl.Float64).alias("_color_val"))
                color_field = "_color_val"
                color_scale = alt.Scale(scheme="redblue", domain=[0.35, 0.85], domainMid=0.50, clamp=True)
                color_title = "ROC-AUC"
                text_color_cond = (alt.datum["_color_val"] > 0.70) | (alt.datum["_color_val"] < 0.40)
            case "pr_auc":
                df_annotated = (
                    df_annotated.with_columns(pl.col("delta_pr_auc").cast(pl.Float64).alias("_color_val"))
                    if "delta_pr_auc" in df_annotated.columns
                    else df_annotated.with_columns((pl.col("pr_auc").cast(pl.Float64) - prev_expr).alias("_color_val"))
                )
                color_field = "_color_val"
                color_scale = alt.Scale(scheme="redblue", domain=[-0.22, 0.28], domainMid=0.0, clamp=True)
                color_title = "ΔPR-AUC"
                text_color_cond = (alt.datum["_color_val"] > 0.16) | (alt.datum["_color_val"] < -0.13)
            case "delta_pr_auc":
                df_annotated = df_annotated.with_columns(pl.col("delta_pr_auc").cast(pl.Float64).alias("_color_val"))
                color_field = "_color_val"
                color_scale = alt.Scale(scheme="redblue", domain=[-0.25, 0.35], domainMid=0.0, clamp=True)
                color_title = "ΔPR-AUC"
                text_color_cond = (alt.datum["_color_val"] > 0.18) | (alt.datum["_color_val"] < -0.13)
            case "mcc":
                df_annotated = df_annotated.with_columns(pl.col("mcc").cast(pl.Float64).alias("_color_val"))
                color_field = "_color_val"
                color_scale = alt.Scale(scheme="redblue", domain=[-0.35, 0.50], domainMid=0.0, clamp=True)
                color_title = "MCC"
                text_color_cond = (alt.datum["_color_val"] > 0.30) | (alt.datum["_color_val"] < -0.20)
            case "f2_score":
                f2_null_expr = (5.0 * prev_expr) / (8.0 * prev_expr + 1.0)
                df_annotated = (
                    df_annotated.with_columns(pl.col("delta_f2_score").cast(pl.Float64).alias("_color_val"))
                    if "delta_f2_score" in df_annotated.columns
                    else df_annotated.with_columns((pl.col("f2_score").cast(pl.Float64) - f2_null_expr).alias("_color_val"))
                )
                color_field = "_color_val"
                color_scale = alt.Scale(scheme="redblue", domain=[-0.25, 0.25], domainMid=0.0, clamp=True)
                color_title = "ΔF2 Score"
                text_color_cond = (alt.datum["_color_val"] > 0.15) | (alt.datum["_color_val"] < -0.15)
            case "recall":
                df_annotated = df_annotated.with_columns(pl.col("recall").cast(pl.Float64).alias("_color_val"))
                color_field = "_color_val"
                color_scale = alt.Scale(scheme="redblue", domain=[0.15, 0.90], domainMid=0.50, clamp=True)
                color_title = "Recall"
                text_color_cond = (alt.datum["_color_val"] > 0.72) | (alt.datum["_color_val"] < 0.28)
            case "precision":
                df_annotated = (
                    df_annotated.with_columns(pl.col("delta_precision").cast(pl.Float64).alias("_color_val"))
                    if "delta_precision" in df_annotated.columns
                    else df_annotated.with_columns((pl.col("precision").cast(pl.Float64) - prev_expr).alias("_color_val"))
                )
                color_field = "_color_val"
                color_scale = alt.Scale(scheme="redblue", domain=[-0.22, 0.28], domainMid=0.0, clamp=True)
                color_title = "ΔPrecision"
                text_color_cond = (alt.datum["_color_val"] > 0.16) | (alt.datum["_color_val"] < -0.13)
            case "accuracy":
                df_annotated = df_annotated.with_columns(pl.col("accuracy").cast(pl.Float64).alias("_color_val"))
                color_field = "_color_val"
                color_scale = alt.Scale(scheme="redblue", domain=[0.30, 0.85], domainMid=0.50, clamp=True)
                color_title = "Accuracy"
                text_color_cond = (alt.datum["_color_val"] > 0.70) | (alt.datum["_color_val"] < 0.38)
            case "brier_score":
                df_annotated = df_annotated.with_columns(pl.col("brier_score").cast(pl.Float64).alias("_color_val"))
                color_field = "_color_val"
                color_scale = alt.Scale(scheme="redblue", domain=[0.12, 0.38], domainMid=0.25, reverse=True, clamp=True)
                color_title = "Brier Score"
                text_color_cond = (alt.datum["_color_val"] < 0.16) | (alt.datum["_color_val"] > 0.34)
            case _:
                df_annotated = df_annotated.with_columns(pl.col(metric).cast(pl.Float64).alias("_color_val"))
                color_field = "_color_val"
                color_scale = alt.Scale(scheme="blues", clamp=True)
                color_title = metric
                text_color_cond = alt.datum["_color_val"] > 0.5

        x_sort: list[str] | None
        match cohort_sort:
            case "auto":
                x_sort = get_canonical_cohort_order(df_annotated, x_col=x_col)
            case seq if isinstance(seq, (list, tuple)):
                x_sort = list(seq)
            case _:
                x_sort = None

        req_ci = {"roc_auc_ci_lower", "roc_auc_ci_upper", "pr_auc_ci_lower", "pr_auc_ci_upper"}
        meta_col_lookup = {
            "roc_auc": "roc_mean",
            "pr_auc": "pr_mean",
            "delta_pr_auc": "pr_mean",
            "mcc": "mcc_mean",
            "f2_score": "f2_mean",
            "recall": "recall_mean",
            "precision": "precision_mean",
            "accuracy": "accuracy_mean",
            "brier_score": "brier_mean",
        }
        lower_is_better = metric == "brier_score"
        sort_order_str: Literal["ascending", "descending"] = "ascending" if lower_is_better else "descending"
        y_sort: list[str] | alt.EncodingSortField
        if req_ci.issubset(set(df_annotated.columns)):
            match summarize_cross_cohort_metrics(df_annotated, method="random_effects"):
                case Success(meta_df) if not meta_df.is_empty():
                    meta_sort_col = meta_col_lookup.get(metric, "roc_mean")
                    meta_order = meta_df.sort(meta_sort_col, descending=not lower_is_better)[y_col].to_list()
                    present = set(meta_order)
                    extras = [
                        p
                        for p in (
                            df_annotated.group_by(y_col)
                            .agg(pl.col(metric).mean().alias("_m"))
                            .sort("_m", descending=not lower_is_better)[y_col]
                            .to_list()
                        )
                        if p not in present
                    ]
                    y_sort = meta_order + extras
                case _:
                    y_sort = alt.EncodingSortField(field=metric, op="mean", order=sort_order_str)
        else:
            y_sort = alt.EncodingSortField(field=metric, op="mean", order=sort_order_str)

        base = alt.Chart(df_annotated).encode(
            x=alt.X(
                f"{x_col}:N",
                title="Cohort",
                sort=x_sort,
                axis=alt.Axis(labelAngle=-40, labelLimit=420, labelFontSize=12.0, titleFontSize=13.5),
            ),
            y=alt.Y(
                f"{y_col}:N",
                title="Predictor / Biomarker",
                sort=y_sort,
                axis=alt.Axis(
                    labelLimit=380,
                    minExtent=255,
                    maxExtent=320,
                    labelFontSize=12.0,
                    labelFontWeight=alt.condition(
                        alt.datum.value == "Deconvolution Inference (Our)",
                        alt.value("bold"),
                        alt.value("normal"),
                    ),
                    titleFontSize=13.5,
                    titlePadding=14,
                ),
            ),
        )

        tooltip_candidates = [
            "predictor_display",
            "cohort_display",
            "predictor_name",
            "cohort_id",
            "cancer_type",
            "category",
            "time_stratum",
            "response_stratum",
            "pooling_strategy",
            "roc_auc",
            "roc_auc_ci_lower",
            "roc_auc_ci_upper",
            "pr_auc",
            "pr_auc_ci_lower",
            "pr_auc_ci_upper",
            "delta_pr_auc",
            "baseline_prevalence",
            "n_samples",
            "n_responders",
        ]
        active_tooltips = [c for c in tooltip_candidates if c in df_annotated.columns]

        heatmap = base.mark_rect().encode(
            color=alt.Color(
                f"{color_field}:Q",
                title=color_title,
                scale=color_scale,
                legend=alt.Legend(titleFontSize=13.5, labelFontSize=12.0),
            ),
            tooltip=active_tooltips,
        )

        text = base.mark_text(baseline="middle", fontSize=11.5, fontWeight="bold").encode(
            text="display_text:N",
            color=alt.condition(
                text_color_cond,
                alt.value("white"),
                alt.value("black"),
            ),
        )

        title_params: alt.TitleParams | str = (
            ""
            if title is None or title == ""
            else (
                alt.TitleParams(
                    text=title,
                    subtitle=subtitle,
                    fontSize=15.0,
                    subtitleFontSize=12.5,
                    subtitleColor="#555555",
                    anchor="start",
                )
                if subtitle
                else alt.TitleParams(text=title, fontSize=15.0, anchor="start")
            )
        )

        if show_cancer_groups and x_sort:
            main_heat = (heatmap + text).properties(
                width=alt.Step(68),
                height=alt.Step(27),
            )
            track = create_cancer_group_track(
                cohort_order=x_sort,
                df=df_annotated,
                x_col=x_col,
                col_width=68.0,
                track_height=40.0,
            )
            vcat: alt.TopLevelMixin = alt.vconcat(track, main_heat, spacing=4)  # type: ignore[arg-type]
            chart: alt.TopLevelMixin = vcat.properties(title=title_params) if title_params != "" else vcat
        else:
            layered: alt.TopLevelMixin = (heatmap + text).properties(
                width=alt.Step(68),
                height=alt.Step(27),
            )
            chart = layered.properties(title=title_params) if title_params != "" else layered

        return Success(chart)
    except Exception as exc:
        return Failure(f"Failed to create AUC heatmap: {exc}")

