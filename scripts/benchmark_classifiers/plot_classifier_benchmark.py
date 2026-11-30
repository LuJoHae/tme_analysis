#!/usr/bin/env python3
"""plot_classifier_benchmark.py: Standalone CLI to plot all benchmark, survival, DCA, and perturbation metrics.

Reads `.parquet` outputs produced by `run_classifier_benchmark.py` (or `3e1`/`3e5`) and exports
publication-grade Altair vector graphics (`.svg` and optional 300 DPI `.png` rasters) across:
  - All 8 classification/calibration metrics (`roc_auc`, `pr_auc`, `mcc`, `f2_score`,
    `recall`, `precision`, `accuracy`, `brier_score`): per-cohort heatmaps, 8-panel and single-metric
    DerSimonian-Laird forest plots, and grouped cohort comparison bar charts
  - Cohort predictability & score-standardization pooling comparisons (when present)
  - OS / PFS survival (Harrell's C-index & Cox HR forest plots) and Decision Curve Analysis (`DCA`)
  - LOCO perturbation decay curves and Perturbation Resilience Index (`PRI`) heatmaps (when present)
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Final, Sequence

import altair as alt
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success

REPO_ROOT: Final[Path] = Path(__file__).resolve().parents[2]
for _extra_path in (
    REPO_ROOT,
    REPO_ROOT / "packages" / "tme_datasets" / "src",
    REPO_ROOT / "packages" / "tme_response" / "src",
    REPO_ROOT / "packages" / "plotting_utils" / "src",
):
    if str(_extra_path) not in sys.path:
        sys.path.insert(0, str(_extra_path))

from plotting_utils import rasterize_svg_to_png
from tme_datasets.paths import find_repo_root
from tme_response import (
    create_auc_heatmap,
    create_benchmark_bar_chart,
    create_c_index_forest_plot,
    create_cohort_predictability_forest_plot,
    create_combined_summary_forest_plot,
    create_cox_hr_forest_plot,
    create_cross_cohort_resilience_heatmap,
    create_dca_net_benefit_chart,
    create_meta_analytic_decay_chart,
    create_multi_metric_summary_forest_plot,
    create_pan_cohort_faceted_decay_chart,
    create_pooling_comparison_chart,
    create_summary_forest_plot,
    export_chart_svg,
    get_cohort_display_label,
)

ALL_EIGHT_METRICS: Final[tuple[tuple[str, str], ...]] = (
    ("roc_auc", "ROC-AUC"),
    ("pr_auc", "PR-AUC"),
    ("mcc", "MCC"),
    ("f2_score", "F2 Score"),
    ("recall", "Recall"),
    ("precision", "Precision"),
    ("accuracy", "Accuracy"),
    ("brier_score", "Brier Score"),
)

GENOMIC_MUTATION_PREDICTORS: Final[frozenset[str]] = frozenset({
    "TMB_Genomic",
    "Composite_Gene_CXCL9_TMB",
    "Composite_Ayers_GEP_TMB",
    "Gene_CXCL9_AP_Gated",
    "Supervised_Ayers_GEP_TMB",
    "ElasticNet_Ayers_GEP_TMB",
    "RF_Ayers_GEP_TMB",
    "Supervised_CXCL9_TMB",
    "ElasticNet_CXCL9_TMB",
    "RF_CXCL9_TMB",
    "Supervised_CXCL9_AP_Gated",
    "ElasticNet_CXCL9_AP_Gated",
    "RF_CXCL9_AP_Gated",
    "Supervised_Simple_MultiOmic_Panel",
    "ElasticNet_Simple_MultiOmic_Panel",
    "RF_Simple_MultiOmic_Panel",
})

PERTURBATION_TYPES: Final[tuple[str, ...]] = ("jitter", "dropout", "dilution", "label_noise")


class PlotBenchmarkCliConfig(BaseModel):
    """Immutable configuration for standalone multi-metric benchmark plotting."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    input_dir: Path
    output_dir: Path
    metrics: tuple[str, ...] = tuple(k for k, _ in ALL_EIGHT_METRICS)
    strata: tuple[str, ...] = ("Pre_Standard", "Pre_Extreme")
    predictor_filter: Maybe[tuple[str, ...]] = Nothing
    render_png: bool = False


def _save_svg_and_optional_png(
    chart_res: Result[alt.TopLevelMixin, str],
    svg_path: Path,
    render_png: bool,
    target_width_mm: Maybe[float] = Nothing,
    min_font_size: Maybe[float] = Nothing,
) -> Result[Path, str]:
    """Export an Altair chart Result to SVG and optional 300 DPI PNG."""
    width_opt: float | None = None
    match target_width_mm:
        case Some(w_val):
            width_opt = w_val
        case _:
            width_opt = None

    font_opt: float | None = None
    match min_font_size:
        case Some(f_val):
            font_opt = f_val
        case _:
            font_opt = None

    def _export(chart: alt.TopLevelMixin) -> Result[Path, str]:
        return export_chart_svg(
            chart,
            svg_path,
            target_width_mm=width_opt,
            min_font_size=font_opt,
        )

    def _rasterize(saved_svg: Path) -> Path:
        if render_png:
            _ = rasterize_svg_to_png(
                saved_svg,
                saved_svg.with_suffix(".png"),
                scale=3.125,
                background="white",
            )
        return saved_svg

    return chart_res.bind(_export).map(_rasterize)


def _discover_parquet(input_dir: Path, candidates: Sequence[str]) -> Maybe[Path]:
    """Return `Some(path)` for the first existing filename in `candidates`, else `Nothing`."""
    for name in candidates:
        cand = input_dir / name
        if cand.exists():
            return Some(cand)
    return Nothing


def _apply_predictor_filter(df: pl.DataFrame, pred_filter: Maybe[tuple[str, ...]], col: str = "predictor_name") -> pl.DataFrame:
    match pred_filter:
        case Some(names) if len(names) > 0 and col in df.columns:
            return df.filter(pl.col(col).is_in(list(names)))
        case _:
            return df


def _resolve_primary_pool_strategy(df: pl.DataFrame) -> tuple[str, str]:
    """Identify the active combined-pool strategy and human-readable protocol label."""
    strats = (
        set(df["pooling_strategy"].cast(pl.String).to_list())
        if "pooling_strategy" in df.columns
        else set()
    )
    if "cv_pooled" in strats:
        return ("cv_pooled", "5x5 Stratified CV")
    if "holdout_standardized" in strats:
        return ("holdout_standardized", "Holdout")
    if "loco_standardized" in strats:
        return ("loco_standardized", "LOCO")
    if "standardized" in strats:
        return ("standardized", "Standardized")
    eval_protos = (
        set(df["eval_protocol"].cast(pl.String).to_list())
        if "eval_protocol" in df.columns
        else set()
    )
    if "cv" in eval_protos:
        return ("cv_pooled", "5x5 Stratified CV")
    if "holdout" in eval_protos:
        return ("holdout_standardized", "Holdout")
    return ("loco_standardized", "LOCO")


def _slugify(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_")


def render_metrics_suite(
    metrics_pq: Path,
    target_dir: Path,
    config: PlotBenchmarkCliConfig,
) -> Result[tuple[Path, ...], str]:
    """Render heatmaps, multi-metric and single-metric forest plots, and cohort bar charts for one protocol."""
    target_dir.mkdir(parents=True, exist_ok=True)
    raw_df = _apply_predictor_filter(pl.read_parquet(metrics_pq), config.predictor_filter)
    if raw_df.is_empty():
        return Failure(f"No rows remain in {metrics_pq} after filtering.")

    pool_mode, proto_label = _resolve_primary_pool_strategy(raw_df)
    display_df = (
        raw_df.filter(pl.col("pooling_strategy").is_in(["cohort", pool_mode]))
        if "pooling_strategy" in raw_df.columns
        else raw_df
    )
    if display_df.is_empty():
        display_df = raw_df

    metric_label_lookup = dict(ALL_EIGHT_METRICS)
    saved_paths: list[Path] = []

    for stratum_key in config.strata:
        if "_" not in stratum_key:
            continue
        t_stratum, r_stratum = stratum_key.split("_", 1)
        sub_stratum = display_df.filter(
            (pl.col("time_stratum") == t_stratum) & (pl.col("response_stratum") == r_stratum)
        )
        if sub_stratum.is_empty():
            continue

        s_slug = _slugify(stratum_key)
        n_preds = int(sub_stratum["predictor_name"].n_unique())
        n_cohorts_all = int(sub_stratum["cohort_id"].n_unique())
        rna_only_df = sub_stratum.filter(~pl.col("predictor_name").is_in(list(GENOMIC_MUTATION_PREDICTORS)))
        n_rna = int(rna_only_df["predictor_name"].n_unique()) if not rna_only_df.is_empty() else 0
        has_distinct_rna_subset = (0 < n_rna < n_preds) and (s_slug == "pre_standard")

        # 1. Per-cohort + combined-pool Heatmaps & Grouped Cohort Bar Charts across all requested metrics
        for m_key in config.metrics:
            if m_key not in sub_stratum.columns:
                continue
            m_disp = metric_label_lookup.get(m_key, m_key)
            f_stem = "f2" if m_key == "f2_score" else ("brier" if m_key == "brier_score" else m_key)

            heat_res = _save_svg_and_optional_png(
                create_auc_heatmap(
                    sub_stratum,
                    metric=m_key,
                    title=f"{t_stratum} {r_stratum} ICB Response — {proto_label} ({m_disp})",
                    subtitle=f"{n_preds} classifier(s) evaluated across {n_cohorts_all} cohort/pool column(s)",
                    show_cancer_groups=True,
                ),
                target_dir / f"fig_{f_stem}_heatmap_{s_slug}.svg",
                render_png=config.render_png,
                target_width_mm=Some(180.0),
                min_font_size=Some(11.0),
            )
            match heat_res:
                case Success(hp):
                    saved_paths.append(hp)
                    print(f"Saved: {hp}", flush=True)
                case Failure(err):
                    return Failure(f"Heatmap ({m_key}, {stratum_key}) failed: {err}")

            if has_distinct_rna_subset:
                rna_heat_res = _save_svg_and_optional_png(
                    create_auc_heatmap(
                        rna_only_df,
                        metric=m_key,
                        title=f"{t_stratum} {r_stratum} ICB Response — {proto_label} (Transcriptomic Complete Matrix, {m_disp})",
                        subtitle=f"{n_rna} RNA-only classifier(s) evaluated across {n_cohorts_all} cohort/pool column(s)",
                        show_cancer_groups=True,
                    ),
                    target_dir / f"fig_{f_stem}_heatmap_transcriptomic_{s_slug}.svg",
                    render_png=config.render_png,
                    target_width_mm=Some(180.0),
                    min_font_size=Some(11.0),
                )
                match rna_heat_res:
                    case Success(rhp):
                        saved_paths.append(rhp)
                        print(f"Saved: {rhp}", flush=True)
                    case Failure(_):
                        pass

            # Cohort-faceted comparison bar chart (ideal for 1 classifier or 1 vs. simple competitors)
            if n_preds <= 16:
                bar_res = _save_svg_and_optional_png(
                    create_benchmark_bar_chart(
                        sub_stratum,
                        metric=m_key,
                        title=f"Cross-Cohort {m_disp} Comparison — {proto_label} ({t_stratum} {r_stratum})",
                    ),
                    target_dir / f"fig_{f_stem}_bars_{s_slug}.svg",
                    render_png=config.render_png,
                )
                match bar_res:
                    case Success(bp):
                        saved_paths.append(bp)
                        print(f"Saved: {bp}", flush=True)
                    case Failure(_):
                        pass

        # 2. DerSimonian-Laird Meta-Analytic Forest Plots across individual non-overlapping cohorts
        indiv_cohorts = sub_stratum.filter(
            (pl.col("pooling_strategy") == "cohort")
            & (~pl.col("cohort_id").cast(pl.String).str.ends_with("-Combined"))
        )
        forest_source = indiv_cohorts if not indiv_cohorts.is_empty() else sub_stratum
        avail_forest_metrics = tuple(m for m in config.metrics if m in forest_source.columns)

        if not forest_source.is_empty() and avail_forest_metrics:
            for m_key in avail_forest_metrics:
                m_disp = metric_label_lookup.get(m_key, m_key)
                f_stem = "f2" if m_key == "f2_score" else ("brier" if m_key == "brier_score" else m_key)
                single_forest_res = _save_svg_and_optional_png(
                    create_summary_forest_plot(
                        forest_source,
                        metric=m_key,
                        title=f"Pan-Cancer {proto_label} Meta-Analytic {m_disp} ({n_preds} Classifier(s), {t_stratum} {r_stratum})",
                    ),
                    target_dir / f"fig_forest_{f_stem}_{s_slug}.svg",
                    render_png=config.render_png,
                )
                match single_forest_res:
                    case Success(sfp):
                        saved_paths.append(sfp)
                        print(f"Saved: {sfp}", flush=True)
                    case Failure(err):
                        return Failure(f"Summary forest ({m_key}, {stratum_key}) failed: {err}")

            if "roc_auc" in avail_forest_metrics and "pr_auc" in avail_forest_metrics:
                comb_res = _save_svg_and_optional_png(
                    create_combined_summary_forest_plot(
                        forest_source,
                        title=f"Pan-Cancer {proto_label} Meta-Analytic ROC-AUC & PR-AUC ({n_preds} Classifier(s))",
                        panel_width=180,
                        sort_by="roc_auc",
                    ),
                    target_dir / f"fig_combined_forest_summary_{s_slug}.svg",
                    render_png=config.render_png,
                )
                match comb_res:
                    case Success(cfp):
                        saved_paths.append(cfp)
                        print(f"Saved: {cfp}", flush=True)
                    case Failure(_):
                        pass

            if len(avail_forest_metrics) >= 2:
                multi_res = _save_svg_and_optional_png(
                    create_multi_metric_summary_forest_plot(
                        forest_source,
                        metrics=avail_forest_metrics,
                        title=(
                            f"Pan-Cancer {proto_label} Meta-Analytic Summary Across "
                            f"{len(avail_forest_metrics)} Metrics ({n_preds} Classifier(s))"
                        ),
                        panel_width=144,
                        sort_by="roc_auc" if "roc_auc" in avail_forest_metrics else avail_forest_metrics[0],
                    ),
                    target_dir / f"fig_multi_metric_forest_summary_{s_slug}.svg",
                    render_png=config.render_png,
                )
                match multi_res:
                    case Success(mfp):
                        saved_paths.append(mfp)
                        print(f"Saved: {mfp}", flush=True)
                    case Failure(err):
                        return Failure(f"Multi-metric forest ({stratum_key}) failed: {err}")

    # 3. Pooling Strategy Comparison (Raw vs. Training-Standardized Combined Pools)
    if "pooling_strategy" in raw_df.columns:
        pool_cmp_df = raw_df.filter(
            (pl.col("time_stratum") == "Pre")
            & (pl.col("response_stratum") == "Standard")
            & (
                pl.col("pooling_strategy").is_in([
                    "raw",
                    "loco_standardized",
                    "holdout_standardized",
                    "standardized",
                ])
            )
        )
        if not pool_cmp_df.is_empty() and pool_cmp_df["pooling_strategy"].n_unique() >= 2:
            match _save_svg_and_optional_png(
                create_pooling_comparison_chart(
                    pool_cmp_df,
                    title=f"Raw vs. Training-Calibrated Score Pooling ({proto_label})",
                ),
                target_dir / "fig_pooling_comparison_pre_standard.svg",
                render_png=config.render_png,
            ):
                case Success(pp):
                    saved_paths.append(pp)
                    print(f"Saved: {pp}", flush=True)
                case Failure(_):
                    pass

    return Success(tuple(saved_paths))


def render_survival_and_dca_suite(
    surv_maybe: Maybe[Path],
    dca_maybe: Maybe[Path],
    target_dir: Path,
    config: PlotBenchmarkCliConfig,
) -> tuple[Path, ...]:
    """Render OS/PFS Harrell's C-index, Cox HR forest plots, and DCA net benefit curves when available."""
    saved: list[Path] = []
    match surv_maybe:
        case Some(surv_pq):
            surv_df = _apply_predictor_filter(pl.read_parquet(surv_pq), config.predictor_filter)
            if not surv_df.is_empty() and "endpoint" in surv_df.columns:
                endpoints = sorted(str(e) for e in surv_df["endpoint"].unique().to_list())
                for ep in endpoints:
                    ep_slug = _slugify(ep)
                    if {"c_index", "ci_lower", "ci_upper"}.issubset(set(surv_df.columns)):
                        match _save_svg_and_optional_png(
                            create_c_index_forest_plot(
                                surv_df,
                                endpoint=ep,
                                title=f"Out-of-Sample {ep} Discrimination (Harrell's C-index ± 95% CI)",
                            ),
                            target_dir / f"fig_survival_c_index_{ep_slug}.svg",
                            render_png=config.render_png,
                        ):
                            case Success(cp):
                                saved.append(cp)
                                print(f"Saved: {cp}", flush=True)
                            case Failure(_):
                                pass

                    if {"hazard_ratio", "hr_ci_lower", "hr_ci_upper"}.issubset(set(surv_df.columns)):
                        match _save_svg_and_optional_png(
                            create_cox_hr_forest_plot(
                                surv_df,
                                endpoint=ep,
                                title=f"Out-of-Sample Univariable Cox Hazard Ratio per 1-SD ({ep})",
                            ),
                            target_dir / f"fig_survival_cox_hr_{ep_slug}.svg",
                            render_png=config.render_png,
                        ):
                            case Success(hp):
                                saved.append(hp)
                                print(f"Saved: {hp}", flush=True)
                            case Failure(_):
                                pass
        case _:
            pass

    match dca_maybe:
        case Some(dca_pq):
            raw_dca = pl.read_parquet(dca_pq)
            dca_df = (
                raw_dca.filter(
                    pl.col("strategy").is_in(["Treat All", "Treat None", *config.predictor_filter.unwrap()])
                )
                if isinstance(config.predictor_filter, Some) and "strategy" in raw_dca.columns
                else raw_dca
            )
            if not dca_df.is_empty():
                if "cohort_id" in dca_df.columns:
                    cids = [str(c) for c in dca_df["cohort_id"].unique(maintain_order=True).to_list()]
                    preferred = [c for c in cids if c.endswith("-Combined")] or cids[:3]
                    for cid in preferred:
                        sub_dca = dca_df.filter(pl.col("cohort_id") == cid)
                        c_disp = get_cohort_display_label(cid)
                        match _save_svg_and_optional_png(
                            create_dca_net_benefit_chart(
                                sub_dca,
                                title=f"Precalibrated Out-of-Sample Decision Curve Analysis — {c_disp}",
                            ),
                            target_dir / f"fig_dca_net_benefit_{_slugify(cid)}.svg",
                            render_png=config.render_png,
                        ):
                            case Success(dp):
                                saved.append(dp)
                                print(f"Saved: {dp}", flush=True)
                            case Failure(_):
                                pass
                else:
                    match _save_svg_and_optional_png(
                        create_dca_net_benefit_chart(dca_df),
                        target_dir / "fig_dca_net_benefit.svg",
                        render_png=config.render_png,
                    ):
                        case Success(dp):
                            saved.append(dp)
                            print(f"Saved: {dp}", flush=True)
                        case Failure(_):
                            pass
        case _:
            pass

    return tuple(saved)


def render_perturbation_suite(
    pert_pq: Path,
    resil_maybe: Maybe[Path],
    target_dir: Path,
    config: PlotBenchmarkCliConfig,
) -> tuple[Path, ...]:
    """Render perturbation resilience heatmaps and decay curves across all active perturbation types."""
    saved: list[Path] = []
    pert_df = _apply_predictor_filter(pl.read_parquet(pert_pq), config.predictor_filter)
    if pert_df.is_empty():
        return ()

    match resil_maybe:
        case Some(resil_pq):
            resil_df = _apply_predictor_filter(pl.read_parquet(resil_pq), config.predictor_filter)
            if not resil_df.is_empty():
                match _save_svg_and_optional_png(
                    create_cross_cohort_resilience_heatmap(resil_df),
                    target_dir / "fig_perturbation_resilience_cross_cohort_heatmap.svg",
                    render_png=config.render_png,
                ):
                    case Success(rp):
                        saved.append(rp)
                        print(f"Saved: {rp}", flush=True)
                    case Failure(_):
                        pass
        case _:
            pass

    active_types = (
        [p for p in PERTURBATION_TYPES if p in set(pert_df["perturbation_type"].cast(pl.String).to_list())]
        if "perturbation_type" in pert_df.columns
        else []
    )
    for p_type in active_types:
        match _save_svg_and_optional_png(
            create_meta_analytic_decay_chart(pert_df, perturbation_type=p_type, uncertainty="shaded"),
            target_dir / f"fig_perturbation_decay_meta_{p_type}.svg",
            render_png=config.render_png,
        ):
            case Success(mp):
                saved.append(mp)
                print(f"Saved: {mp}", flush=True)
            case Failure(_):
                pass

        match _save_svg_and_optional_png(
            create_pan_cohort_faceted_decay_chart(
                pert_df, perturbation_type=p_type, columns=3, uncertainty="shaded"
            ),
            target_dir / f"fig_perturbation_decay_all_cohorts_{p_type}.svg",
            render_png=config.render_png,
        ):
            case Success(fp):
                saved.append(fp)
                print(f"Saved: {fp}", flush=True)
            case Failure(_):
                pass

    return tuple(saved)


def execute_plotting_cli(config: PlotBenchmarkCliConfig) -> Result[tuple[Path, ...], str]:
    """Discover all benchmark parquets in `config.input_dir` and render the complete SVG/PNG suite."""
    loco_maybe = _discover_parquet(
        config.input_dir,
        ("benchmark_metrics.parquet", "iatlas_benchmark_metrics.parquet"),
    )
    cv_maybe = _discover_parquet(
        config.input_dir,
        ("benchmark_metrics_cv.parquet", "iatlas_benchmark_metrics_cv.parquet"),
    )
    holdout_maybe = _discover_parquet(
        config.input_dir,
        ("benchmark_metrics_holdout.parquet", "iatlas_benchmark_metrics_holdout.parquet"),
    )

    if loco_maybe == Nothing and cv_maybe == Nothing and holdout_maybe == Nothing:
        return Failure(
            f"No benchmark metrics `.parquet` files found in {config.input_dir}. "
            "Run `run_classifier_benchmark.py` first."
        )

    config.output_dir.mkdir(parents=True, exist_ok=True)
    all_saved: list[Path] = []

    match loco_maybe:
        case Some(loco_pq):
            match render_metrics_suite(loco_pq, config.output_dir, config):
                case Failure(err):
                    return Failure(err)
                case Success(paths):
                    all_saved.extend(paths)
        case _:
            pass

    match cv_maybe:
        case Some(cv_pq):
            cv_out = config.output_dir / "cv" if loco_maybe != Nothing else config.output_dir
            match render_metrics_suite(cv_pq, cv_out, config):
                case Failure(err):
                    return Failure(err)
                case Success(cv_paths):
                    all_saved.extend(cv_paths)
        case _:
            pass

    match holdout_maybe:
        case Some(ho_pq):
            ho_out = (
                config.output_dir / "holdout"
                if (loco_maybe != Nothing or cv_maybe != Nothing)
                else config.output_dir
            )
            match render_metrics_suite(ho_pq, ho_out, config):
                case Failure(err):
                    return Failure(err)
                case Success(ho_paths):
                    all_saved.extend(ho_paths)
        case _:
            pass

    # Cohort Predictability Forest Plot
    match _discover_parquet(config.input_dir, ("cohort_predictability_metrics.parquet",)):
        case Some(pred_pq):
            pred_df = pl.read_parquet(pred_pq)
            pred_pre = pred_df.filter(
                (pl.col("time_stratum") == "Pre") & (pl.col("response_stratum") == "Standard")
            )
            if not pred_pre.is_empty():
                match _save_svg_and_optional_png(
                    create_cohort_predictability_forest_plot(pred_pre),
                    config.output_dir / "fig_cohort_predictability_forest.svg",
                    render_png=config.render_png,
                ):
                    case Success(pp):
                        all_saved.append(pp)
                        print(f"Saved: {pp}", flush=True)
                    case Failure(_):
                        pass
        case _:
            pass

    # Out-of-Sample Survival & Decision Curve Analysis (LOCO or Holdout)
    surv_maybe = _discover_parquet(
        config.input_dir,
        ("survival_benchmark_metrics.parquet", "survival_benchmark_metrics_holdout.parquet"),
    )
    dca_maybe = _discover_parquet(
        config.input_dir,
        ("dca_benchmark_metrics.parquet", "dca_benchmark_metrics_holdout.parquet"),
    )
    all_saved.extend(render_survival_and_dca_suite(surv_maybe, dca_maybe, config.output_dir, config))

    # Perturbation & Resilience Figures
    match _discover_parquet(config.input_dir, ("perturbation_benchmark_metrics.parquet",)):
        case Some(pert_pq):
            resil_maybe = _discover_parquet(config.input_dir, ("perturbation_resilience_metrics.parquet",))
            all_saved.extend(render_perturbation_suite(pert_pq, resil_maybe, config.output_dir, config))
        case _:
            pass

    return (
        Failure(f"Zero plots could be rendered from {config.input_dir}.")
        if not all_saved
        else Success(tuple(all_saved))
    )


def build_arg_parser() -> argparse.ArgumentParser:
    """Build command-line argument parser for `plot_classifier_benchmark.py`."""
    parser = argparse.ArgumentParser(
        description=(
            "Plot all 8 classification/calibration metrics, meta-analytic forests, cohort bar charts, "
            "OS/PFS survival, DCA, and perturbation resilience from a benchmark output folder."
        )
    )
    parser.add_argument(
        "-i",
        "--input-dir",
        type=Path,
        default=Path("output/classifier_benchmark"),
        help="Input directory containing benchmark `.parquet` files (default: output/classifier_benchmark).",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=None,
        help="Output directory for generated `.svg` (and `.png`) figures (defaults to --input-dir/figures).",
    )
    parser.add_argument(
        "--metrics",
        type=str,
        default="all",
        help=(
            "Comma-separated metric keys to plot, or 'all' for all 8 metrics: "
            "roc_auc,pr_auc,mcc,f2_score,recall,precision,accuracy,brier_score (default: all)."
        ),
    )
    parser.add_argument(
        "--strata",
        type=str,
        default="Pre_Standard,Pre_Extreme",
        help="Comma-separated clinical strata to plot (default: Pre_Standard,Pre_Extreme).",
    )
    parser.add_argument(
        "--predictors",
        type=str,
        default="",
        help="Optional comma-separated subset of predictor_name IDs to include in plots.",
    )
    parser.add_argument(
        "--render-png",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="Also rasterize every SVG to a 300 DPI PNG via rsvg-convert (default: False).",
    )
    return parser


def _parse_metrics(raw: str) -> Result[tuple[str, ...], str]:
    valid_keys = {k for k, _ in ALL_EIGHT_METRICS}
    if raw.strip().lower() in ("", "all"):
        return Success(tuple(k for k, _ in ALL_EIGHT_METRICS))
    items = tuple(dict.fromkeys(m.strip() for m in raw.split(",") if m.strip()))
    unknown = [m for m in items if m not in valid_keys]
    if unknown:
        return Failure(f"Unsupported metric(s): {unknown}. Supported: {sorted(valid_keys)}")
    return Success(items)


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint returning POSIX exit status."""
    args = build_arg_parser().parse_args(argv)
    repo_root = find_repo_root()
    in_dir = args.input_dir if args.input_dir.is_absolute() else repo_root / args.input_dir
    out_raw = args.output_dir if args.output_dir is not None else (in_dir / "figures")
    out_dir = out_raw if out_raw.is_absolute() else repo_root / out_raw

    match _parse_metrics(str(args.metrics)):
        case Failure(m_err):
            print(f"Metric configuration error: {m_err}", file=sys.stderr)
            return 1
        case Success(metric_tuple):
            pass

    strata_tuple = tuple(s.strip() for s in str(args.strata).split(",") if s.strip())
    preds_raw = tuple(p.strip() for p in str(args.predictors).split(",") if p.strip())
    pred_filter: Maybe[tuple[str, ...]] = Some(preds_raw) if preds_raw else Nothing

    cfg = PlotBenchmarkCliConfig(
        input_dir=in_dir,
        output_dir=out_dir,
        metrics=metric_tuple,
        strata=strata_tuple if strata_tuple else ("Pre_Standard",),
        predictor_filter=pred_filter,
        render_png=bool(args.render_png),
    )

    match execute_plotting_cli(cfg):
        case Failure(err):
            print(f"Plotting failed: {err}", file=sys.stderr)
            return 1
        case Success(paths):
            print(f"\n=== Plotting Complete ({len(paths)} vector figures saved to {cfg.output_dir}) ===", flush=True)
            return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
