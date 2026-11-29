"""Property-based (`hypothesis`) and integration tests for simple competitors and standalone benchmark CLIs."""

from __future__ import annotations

from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import polars as pl
from hypothesis import given, settings, strategies as st
from returns.maybe import Nothing, Some
from returns.result import Failure, Success

from scripts.benchmark_classifiers.plot_classifier_benchmark import (
    ALL_EIGHT_METRICS,
    PlotBenchmarkCliConfig,
    execute_plotting_cli,
)
from scripts.benchmark_classifiers.run_classifier_benchmark import (
    RunBenchmarkCliConfig,
    build_catalog_dataframe,
    execute_benchmark_cli,
    format_leaderboard_summary,
)
from tme_response import (
    DEFAULT_SIMPLE_COMPETITORS,
    BiomarkerClassifier,
    MultiOmicCohort,
    build_comparator_classifiers,
    build_simple_competitor_classifiers,
    build_supervised_panel_classifiers,
    collect_required_genes,
    create_auc_heatmap,
    create_multi_metric_summary_forest_plot,
    create_summary_forest_plot,
    resolve_classifier_selection,
    summarize_cross_cohort_metrics,
)


def _make_synthetic_cohorts() -> tuple[MultiOmicCohort, MultiOmicCohort, MultiOmicCohort]:
    """Construct 3 disjoint synthetic multi-omic cohorts covering simple competitors + Supervised_Ayers_GEP."""
    clfs = (
        *build_simple_competitor_classifiers(),
        *tuple(c for c in build_supervised_panel_classifiers() if c.predictor_name == "Supervised_Ayers_GEP"),
    )
    genes = tuple(sorted(collect_required_genes(clfs) | {"GZMA", "PRF1", "CXCL9", "CD8A", "CD274", "PDCD1"}))
    cohorts: list[MultiOmicCohort] = []

    for idx, (cid, cancer) in enumerate((
        ("Hugo-iAtlas", "Melanoma"),
        ("Riaz-iAtlas", "Melanoma"),
        ("McDermott-iAtlas", "Clear Cell Renal Cell Carcinoma"),
    )):
        rng = np.random.default_rng(900 + idx)
        n = 18
        sids = tuple(f"{cid}_S{i}" for i in range(n))
        pats = [f"{cid}_P{i}" for i in range(n)]
        y_bin = [float(1 if i % 2 == 0 else 0) for i in range(n)]
        y_arr = np.asarray(y_bin, dtype=np.float64)

        expr_cols: dict[str, object] = {"sample_id": list(sids)}
        for g_i, g_name in enumerate(genes):
            signal = y_arr * (35.0 if g_i % 2 == 0 else 15.0)
            raw_vals = rng.uniform(5.0, 40.0, size=n) + signal
            expr_cols[g_name] = raw_vals.tolist()

        clin_df = pl.DataFrame({
            "sample_id": list(sids),
            "patient_id": pats,
            "response_binary": y_bin,
            "response_recist": ["PR" if y == 1.0 else "PD" for y in y_bin],
            "biopsy_timepoint": ["Pre" for _ in range(n)],
            "os_months": (10.0 + y_arr * 12.0 + rng.uniform(1.0, 6.0, size=n)).tolist(),
            "os_event": [1 if y == 0.0 else (0 if i % 4 == 0 else 1) for i, y in enumerate(y_bin)],
        })
        tmb_df = pl.DataFrame({
            "sample_id": list(sids),
            "tmb_per_mb": (rng.uniform(1.5, 12.0, size=n) + y_arr * 5.0).tolist(),
        })
        cohorts.append(
            MultiOmicCohort(
                cohort_id=cid,
                cancer_type=cancer,
                sample_ids=sids,
                expression_tpm=pl.DataFrame(expr_cols),
                clinical_annotations=clin_df,
                tmb_scores=Some(tmb_df),
                driver_mutations=Nothing,
                cna_scores=Nothing,
            )
        )
    return (cohorts[0], cohorts[1], cohorts[2])


_ALL_NON_DECONV_CLFS: tuple[BiomarkerClassifier, ...] = (
    *build_comparator_classifiers(),
    *build_supervised_panel_classifiers(),
)
ALL_NON_DECONV_NAMES: tuple[str, ...] = tuple(c.predictor_name for c in _ALL_NON_DECONV_CLFS)


@settings(max_examples=35, deadline=None)
@given(
    chosen=st.lists(
        st.sampled_from(ALL_NON_DECONV_NAMES),
        min_size=1,
        max_size=5,
        unique=True,
    ),
    vs_simple=st.booleans(),
)
def test_property_resolve_classifier_selection_ordering_and_deduplication(
    chosen: list[str],
    vs_simple: bool,
) -> None:
    """Target classifiers always appear first, preserve order, and deduplicate against DEFAULT_SIMPLE_COMPETITORS."""
    res = resolve_classifier_selection(
        preset="comparators",
        target_names=chosen,
        include_simple_competitors=vs_simple,
    )
    assert isinstance(res, Success)
    resolved = res.unwrap()
    resolved_names = tuple(c.predictor_name for c in resolved)

    assert len(resolved_names) == len(set(resolved_names))
    assert resolved_names[: len(chosen)] == tuple(chosen)
    if vs_simple:
        for comp_name in DEFAULT_SIMPLE_COMPETITORS:
            assert comp_name in resolved_names
        expected_len = len(dict.fromkeys([*chosen, *DEFAULT_SIMPLE_COMPETITORS]))
        assert len(resolved_names) == expected_len
    else:
        assert resolved_names == tuple(chosen)


@settings(max_examples=25, deadline=None)
@given(
    brier_vals=st.lists(
        st.floats(min_value=0.01, max_value=0.60, allow_nan=False, allow_infinity=False),
        min_size=1,
        max_size=8,
    ),
    n_samples=st.integers(min_value=10, max_value=300),
)
def test_property_brier_meta_analysis_bounds(
    brier_vals: list[float],
    n_samples: int,
) -> None:
    """Meta-analytic Brier score summary stays strictly inside [0, 1] with lower <= mean <= upper."""
    rows = [
        {
            "cohort_id": f"C{i}",
            "predictor_name": "Gene_CXCL9",
            "category": "signature",
            "pooling_strategy": "cohort",
            "n_samples": n_samples,
            "baseline_prevalence": 0.30,
            "roc_auc": 0.65,
            "roc_auc_ci_lower": 0.52,
            "roc_auc_ci_upper": 0.78,
            "pr_auc": 0.45,
            "pr_auc_ci_lower": 0.30,
            "pr_auc_ci_upper": 0.60,
            "brier_score": bv,
        }
        for i, bv in enumerate(brier_vals)
    ]
    summary_res = summarize_cross_cohort_metrics(pl.DataFrame(rows))
    assert isinstance(summary_res, Success)
    df = summary_res.unwrap()
    b_mean = float(df["brier_mean"][0])
    b_lo = float(df["brier_lower"][0])
    b_hi = float(df["brier_upper"][0])
    assert 0.0 <= b_lo <= b_mean <= b_hi <= 1.0


def test_unknown_classifier_and_missing_deconv_fail_cleanly() -> None:
    """Unknown classifier IDs and missing DeconvClassifierResources return Failure without raising."""
    bad_res = resolve_classifier_selection(target_names=("NonExistent_Biomarker_XYZ",))
    assert isinstance(bad_res, Failure)
    assert "NonExistent_Biomarker_XYZ" in bad_res.failure()

    deconv_missing = resolve_classifier_selection(
        target_names=("Deconvolution_Inference_Our",),
        deconv_resources=Nothing,
    )
    assert isinstance(deconv_missing, Failure)

    preset_missing = resolve_classifier_selection(preset="all_32", deconv_resources=Nothing)
    assert isinstance(preset_missing, Failure)

    cat_df = build_catalog_dataframe(Nothing)
    assert cat_df.height == 46
    assert int(cat_df["in_simple_competitors"].sum()) == len(DEFAULT_SIMPLE_COMPETITORS)


def test_single_classifier_cli_and_all_eight_metrics_plotting(tmp_path: Path) -> None:
    """Train & test ONE specific classifier and plot all 8 metrics + survival + DCA to valid SVGs."""
    cohorts = _make_synthetic_cohorts()
    single_clf = resolve_classifier_selection(target_names=("Gene_CXCL9",)).unwrap()
    assert len(single_clf) == 1

    bench_dir = tmp_path / "single_bench"
    run_cfg = RunBenchmarkCliConfig(
        target_classifiers=("Gene_CXCL9",),
        vs_simple=False,
        eval_mode="both",
        selected_strata=Some(("Pre_Standard",)),
        output_dir=bench_dir,
        n_bootstrap=40,
        cv_folds=3,
        cv_repeats=2,
    )
    exec_res = execute_benchmark_cli(run_cfg, cohorts, single_clf)
    assert isinstance(exec_res, Success)
    assert (bench_dir / "benchmark_metrics.parquet").exists()
    assert (bench_dir / "benchmark_metrics_cv.parquet").exists()
    assert (bench_dir / "survival_benchmark_metrics.parquet").exists()
    assert (bench_dir / "dca_benchmark_metrics.parquet").exists()

    fig_dir = bench_dir / "figures"
    plot_cfg = PlotBenchmarkCliConfig(
        input_dir=bench_dir,
        output_dir=fig_dir,
        strata=("Pre_Standard",),
        render_png=False,
    )
    plot_res = execute_plotting_cli(plot_cfg)
    assert isinstance(plot_res, Success)
    svg_paths = plot_res.unwrap()
    assert len(svg_paths) >= 20

    # Verify Brier score and 8-panel multi-metric forest SVGs exist and parse as valid XML
    assert (fig_dir / "fig_brier_heatmap_pre_standard.svg").exists()
    assert (fig_dir / "fig_forest_brier_pre_standard.svg").exists()
    assert (fig_dir / "fig_multi_metric_forest_summary_pre_standard.svg").exists()
    assert (fig_dir / "cv" / "fig_multi_metric_forest_summary_pre_standard.svg").exists()

    for svg_file in svg_paths[:10]:
        root = ET.fromstring(svg_file.read_text(encoding="utf-8"))
        assert root.tag.endswith("svg")


def test_one_vs_simple_competitors_and_holdout_cli(tmp_path: Path) -> None:
    """Train & test a supervised classifier head-to-head against DEFAULT_SIMPLE_COMPETITORS + Holdout."""
    cohorts = _make_synthetic_cohorts()
    vs_clfs = resolve_classifier_selection(
        target_names=("Supervised_Ayers_GEP",),
        include_simple_competitors=True,
    ).unwrap()
    assert len(vs_clfs) == 1 + len(DEFAULT_SIMPLE_COMPETITORS)
    assert vs_clfs[0].predictor_name == "Supervised_Ayers_GEP"

    bench_dir = tmp_path / "vs_simple_bench"
    run_cfg = RunBenchmarkCliConfig(
        target_classifiers=("Supervised_Ayers_GEP",),
        vs_simple=True,
        eval_mode="loco",
        selected_strata=Some(("Pre_Standard",)),
        output_dir=bench_dir,
        n_bootstrap=30,
        include_perturbations=True,
        perturbation_bootstrap=20,
    )
    exec_res = execute_benchmark_cli(run_cfg, cohorts, vs_clfs)
    assert isinstance(exec_res, Success)

    loco_df = pl.read_parquet(bench_dir / "benchmark_metrics.parquet")
    assert set(loco_df["predictor_name"].unique().to_list()) == {
        "Supervised_Ayers_GEP",
        *DEFAULT_SIMPLE_COMPETITORS,
    }
    board_res = format_leaderboard_summary(loco_df)
    assert isinstance(board_res, Success)
    assert "brier_mean" in board_res.unwrap().columns

    # Verify Brier chart builders directly as well
    assert isinstance(create_auc_heatmap(loco_df, metric="brier_score"), Success)
    assert isinstance(create_summary_forest_plot(loco_df, metric="brier_score"), Success)
    assert isinstance(
        create_multi_metric_summary_forest_plot(loco_df, metrics=tuple(k for k, _ in ALL_EIGHT_METRICS)),
        Success,
    )

    plot_res = execute_plotting_cli(
        PlotBenchmarkCliConfig(
            input_dir=bench_dir,
            output_dir=bench_dir / "figures",
            strata=("Pre_Standard",),
        )
    )
    assert isinstance(plot_res, Success)
    assert (bench_dir / "figures" / "fig_perturbation_resilience_cross_cohort_heatmap.svg").exists()

    # Also verify Holdout mode on disjoint 2-train -> 1-test split
    ho_dir = tmp_path / "holdout_bench"
    ho_cfg = RunBenchmarkCliConfig(
        preset="simple_competitors",
        eval_mode="holdout",
        selected_strata=Some(("Pre_Standard",)),
        output_dir=ho_dir,
        n_bootstrap=25,
    )
    ho_res = execute_benchmark_cli(
        ho_cfg,
        cohorts[:2],
        build_simple_competitor_classifiers(),
        holdout_test_cohorts=Some((cohorts[2],)),
    )
    assert isinstance(ho_res, Success)
    assert (ho_dir / "benchmark_metrics_holdout.parquet").exists()
