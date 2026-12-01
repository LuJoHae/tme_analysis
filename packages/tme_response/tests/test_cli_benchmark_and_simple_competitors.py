"""Property-based (`hypothesis`) and integration tests for simple competitors and standalone benchmark CLIs."""

from __future__ import annotations

from pathlib import Path
import subprocess
from typing import get_args
import xml.etree.ElementTree as ET
import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import pytest
from hypothesis import given, settings, strategies as st
from returns.maybe import Nothing, Some
from returns.result import Failure, Success

from scripts.benchmark_classifiers.plot_classifier_benchmark import (
    ALL_EIGHT_METRICS,
    PlotBenchmarkCliConfig,
    execute_plotting_cli,
)
from scripts.benchmark_classifiers.run_classifier_benchmark import (
    REPO_ROOT,
    RunBenchmarkCliConfig,
    build_arg_parser,
    build_catalog_dataframe,
    execute_benchmark_cli,
    format_leaderboard_summary,
    main as run_benchmark_main,
    parse_eval_mode,
    parse_preset,
    resolve_benchmark_output_dir,
    resolve_cli_classifiers,
    validate_cscs_slurm_execution,
)
from tme_response import (
    CLASSIFIER_PRESETS,
    DEFAULT_SIMPLE_COMPETITORS,
    EXAMPLE_PYTORCH_GENES,
    EXAMPLE_PYTORCH_PREDICTOR_ID,
    META42_STATE_COLS,
    BiomarkerClassifier,
    ClassifierPreset,
    DeconvClassifierResources,
    FittedClassifierArtifact,
    FittedElasticNetPanelModel,
    FittedExamplePyTorchModel,
    FittedPyTorchState,
    FittedRandomForestPanelModel,
    FittedRandomGeneMLModel,
    MultiOmicCohort,
    SingleCellReferenceMatrix,
    build_comparator_classifiers,
    build_full_classifier_catalog,
    build_random_gene_ml_classifiers,
    build_simple_competitor_classifiers,
    build_supervised_panel_classifiers,
    collect_required_genes,
    create_auc_heatmap,
    create_multi_metric_summary_forest_plot,
    create_summary_forest_plot,
    expand_with_weighted_variant_names,
    get_predictor_display_label,
    make_elasticnet_meta42_classifier,
    make_rf_meta42_classifier,
    resolve_classifier_selection,
    slice_cohort_to_samples,
    summarize_cross_cohort_metrics,
)


def _make_synthetic_cohorts() -> tuple[MultiOmicCohort, MultiOmicCohort, MultiOmicCohort]:
    """Construct 3 disjoint synthetic multi-omic cohorts covering simple competitors, IMPRES, AP_Gated, and GEP."""
    clfs = resolve_classifier_selection(
        target_names=("Ayers_GEP", "IMPRES", "Gene_CXCL9_AP_Gated", "Simple_MultiOmic_Panel"),
        include_weighted_variants=True,
        include_simple_competitors=True,
    ).unwrap()
    genes = tuple(
        sorted(
            collect_required_genes((*clfs, *build_random_gene_ml_classifiers()))
            | set(EXAMPLE_PYTORCH_GENES)
            | {"GZMA", "PRF1", "CXCL9", "CD8A", "CD274", "PDCD1", "B2M"}
        )
    )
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
        drv_df = pl.DataFrame({
            "sample_id": [sids[1], sids[3]],
            "gene": ["B2M", "JAK1"],
            "variant_classification": ["Nonsense_Mutation", "Frame_Shift_Del"],
            "is_inactivating": [True, True],
        })
        cohorts.append(
            MultiOmicCohort(
                cohort_id=cid,
                cancer_type=cancer,
                sample_ids=sids,
                expression_tpm=pl.DataFrame(expr_cols),
                clinical_annotations=clin_df,
                tmb_scores=Some(tmb_df),
                driver_mutations=Some(drv_df),
                cna_scores=Nothing,
            )
        )
    return (cohorts[0], cohorts[1], cohorts[2])


_ALL_NON_DECONV_CLFS: tuple[BiomarkerClassifier, ...] = (
    *build_comparator_classifiers(),
    *build_random_gene_ml_classifiers(),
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
    assert cat_df.height == 118  # 31 comparators + 5 random-gene ML + 1 example PyTorch + 27 L2 + 27 ElasticNet + 27 RF
    assert int(cat_df["in_simple_competitors"].sum()) == len(DEFAULT_SIMPLE_COMPETITORS)
    assert "weight_learner" not in cat_df.columns
    assert cat_df.columns == [
        "predictor_name",
        "display_label",
        "category",
        "modality",
        "n_required_genes",
        "in_simple_competitors",
    ]
    # Every single display label across all 112 classifiers must have zero underscores
    for clf in build_full_classifier_catalog(Nothing):
        lbl = get_predictor_display_label(clf.predictor_name)
        assert "_" not in lbl, f"Underscore leaked into display label for {clf.predictor_name}: {lbl}"


def test_weighted_learners_l2_elasticnet_rf_have_zero_test_peer_leakage() -> None:
    """Verify L2, ElasticNet, and RandomForest biomarker & Meta42 classifiers are strictly pointwise at test time."""
    c1, c2, c3_te = _make_synthetic_cohorts()
    all_genes = tuple(c for c in c1.expression_tpm.columns if c != "sample_id")
    rng = np.random.default_rng(77)
    phi_raw = rng.gamma(shape=1.5, scale=2.0, size=(len(META42_STATE_COLS), len(all_genes)))
    phi_norm = phi_raw / np.sum(phi_raw, axis=1, keepdims=True)
    deconv_res = DeconvClassifierResources(
        sc_weights=tuple(0.5 if i % 2 == 0 else -0.5 for i in range(len(META42_STATE_COLS))),
        reference_matrix=Some(
            SingleCellReferenceMatrix(
                state_cols=META42_STATE_COLS,
                gene_names=all_genes,
                phi_matrix=phi_norm,
                deconv_iters=20,
            )
        ),
    )

    expanded = resolve_classifier_selection(
        target_names=("Ayers_GEP", "IMPRES", "Gene_CXCL9_AP_Gated", "Simple_MultiOmic_Panel"),
        include_weighted_variants=True,
        deconv_resources=Some(deconv_res),
    ).unwrap()
    assert set(expand_with_weighted_variant_names(("Ayers_GEP",))) == {
        "Ayers_GEP",
        "Supervised_Ayers_GEP",
        "ElasticNet_Ayers_GEP",
        "RF_Ayers_GEP",
    }

    deconv_en = make_elasticnet_meta42_classifier(deconv_res)
    deconv_rf = make_rf_meta42_classifier(deconv_res)

    s0 = c3_te.sample_ids[0]
    row0 = c3_te.expression_tpm.filter(pl.col("sample_id") == s0)
    c3_single = slice_cohort_to_samples(c3_te, [s0])

    fitted_pairs = []
    for clf in (*expanded, deconv_en, deconv_rf):
        art = clf.fit((c1, c2)).unwrap()
        if isinstance(art.model_state, FittedElasticNetPanelModel):
            assert 1 <= art.model_state.n_nonzero <= len(art.model_state.coef)
        if isinstance(art.model_state, FittedRandomForestPanelModel):
            assert len(art.model_state.feature_importances) == len(art.model_state.feature_names)
        p_batch = clf.predict(c3_te, art).unwrap().predictions.filter(pl.col("sample_id") == s0)
        p_single = clf.predict(c3_single, art).unwrap().predictions
        for col in ("raw_score", "score", "probability", "binary_call"):
            assert np.allclose(p_batch[col].to_numpy(), p_single[col].to_numpy(), atol=1e-11), (
                f"Batch vs single mismatch in {clf.predictor_name} ({col})"
            )
        fitted_pairs.append((clf, art, p_batch))

    @settings(max_examples=12, deadline=None)
    @given(peer_scale=st.floats(min_value=0.05, max_value=250.0, allow_nan=False, allow_infinity=False))
    def _check_peer_perturbation(peer_scale: float) -> None:
        peers = c3_te.expression_tpm.filter(pl.col("sample_id") != s0).with_columns([
            (pl.col(g) * peer_scale + 9.0).alias(g) for g in all_genes
        ])
        c3_perturbed = MultiOmicCohort(
            cohort_id=c3_te.cohort_id,
            cancer_type=c3_te.cancer_type,
            sample_ids=c3_te.sample_ids,
            expression_tpm=pl.concat([row0, peers], how="vertical"),
            clinical_annotations=c3_te.clinical_annotations,
            tmb_scores=c3_te.tmb_scores,
            driver_mutations=c3_te.driver_mutations,
            cna_scores=Nothing,
        )
        for clf_i, art_i, p_batch_i in fitted_pairs:
            p_pert = clf_i.predict(c3_perturbed, art_i).unwrap().predictions.filter(pl.col("sample_id") == s0)
            for col in ("raw_score", "score", "probability", "binary_call"):
                assert np.allclose(p_batch_i[col].to_numpy(), p_pert[col].to_numpy(), atol=1e-11), (
                    f"Peer leakage in {clf_i.predictor_name} ({col})"
                )

    _check_peer_perturbation()

    # Check presets simple_with_weighted and paired_weighted
    sww = resolve_classifier_selection(preset="simple_with_weighted").unwrap()
    assert len(sww) == 14  # 8 simple + 6 weighted simple panels
    pw = resolve_classifier_selection(preset="paired_weighted", deconv_resources=Some(deconv_res)).unwrap()
    assert len(pw) == 115  # 31 comparators + 1 Meta42 + 27 L2 + 28 ElasticNet + 28 RF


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
        include_survival_dca=True,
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
    assert not (bench_dir / "survival_benchmark_metrics.parquet").exists()
    assert not (bench_dir / "dca_benchmark_metrics.parquet").exists()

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

    # Holdout mode without holdout_test_cohorts must fail before creating output_dir
    ho_missing_dir = tmp_path / "holdout_missing"
    ho_missing_res = execute_benchmark_cli(
        RunBenchmarkCliConfig(
            preset="simple_competitors",
            eval_mode="holdout",
            output_dir=ho_missing_dir,
        ),
        cohorts[:2],
        build_simple_competitor_classifiers(),
        holdout_test_cohorts=Nothing,
    )
    assert isinstance(ho_missing_res, Failure)
    assert not ho_missing_dir.exists()


@settings(max_examples=40, deadline=None)
@given(raw_preset=st.text(), raw_mode=st.text())
def test_property_cli_parsers_reject_invalid_inputs_without_silent_fallback(
    raw_preset: str,
    raw_mode: str,
) -> None:
    """Arbitrary invalid --preset and --eval-mode strings always return Failure without silent fallbacks."""
    preset_res = parse_preset(raw_preset)
    if raw_preset.strip() in CLASSIFIER_PRESETS:
        assert isinstance(preset_res, Success)
        assert preset_res.unwrap() == raw_preset.strip()
    else:
        assert isinstance(preset_res, Failure)

    valid_modes = {"both", "loco", "repeated_cv", "holdout"}
    mode_res = parse_eval_mode(raw_mode)
    if raw_mode.strip() in valid_modes:
        assert isinstance(mode_res, Success)
        assert mode_res.unwrap() == raw_mode.strip()
    else:
        assert isinstance(mode_res, Failure)


def test_preset_single_source_of_truth_and_explicit_missing_deconv_failure(tmp_path: Path) -> None:
    """Verify CLASSIFIER_PRESETS DRY invariant, removal of 'auto', and explicit CLI failure without Meta42."""
    assert CLASSIFIER_PRESETS == get_args(ClassifierPreset)
    assert "auto" not in CLASSIFIER_PRESETS
    assert isinstance(parse_preset("auto"), Failure)
    assert isinstance(parse_eval_mode("cv"), Failure)
    assert isinstance(parse_eval_mode("invalid_mode"), Failure)

    parser = build_arg_parser()
    preset_action = next(a for a in parser._actions if "--preset" in a.option_strings)
    assert tuple(preset_action.choices or ()) == CLASSIFIER_PRESETS
    assert preset_action.default == "all_32"

    missing_deconv_dir = tmp_path / "missing_meta42"
    default_cfg = RunBenchmarkCliConfig(meta42_deconv_dir=Some(missing_deconv_dir))
    assert default_cfg.preset == "all_32"

    # Must fail explicitly instead of silently falling back to 'comparators' or /storage/halu/data
    missing_res = resolve_cli_classifiers(default_cfg, tmp_path)
    assert isinstance(missing_res, Failure)
    assert "all_32" in missing_res.failure()
    assert str(missing_deconv_dir) in missing_res.failure()

    # Non-deconvolution --classifier must still resolve without probing missing Meta42 paths
    explicit_clf_cfg = RunBenchmarkCliConfig(
        target_classifiers=("Gene_CXCL9",),
        meta42_deconv_dir=Some(missing_deconv_dir),
    )
    explicit_res = resolve_cli_classifiers(explicit_clf_cfg, tmp_path)
    assert isinstance(explicit_res, Success)
    assert [c.predictor_name for c in explicit_res.unwrap()] == ["Gene_CXCL9"]


def test_random_gene_ml_classifiers_zero_peer_and_label_leakage() -> None:
    """Verify RandomGenes LogReg, SVM, XGBoost, MLP, and PyTorch presets, disjoint 15-gene sets, and zero leakage."""
    rg_only = resolve_classifier_selection(preset="random_gene_ml").unwrap()
    assert [c.predictor_name for c in rg_only] == [
        "RandomGenes_LogReg",
        "RandomGenes_SVM",
        "RandomGenes_XGBoost",
        "RandomGenes_MLP",
        "RandomGenes_PyTorch",
    ]
    for clf in rg_only:
        assert len(clf.required_genes) == 15
    assert len(collect_required_genes(rg_only)) == 75

    rg_vs_simple = resolve_classifier_selection(
        preset="random_gene_ml",
        include_simple_competitors=True,
    ).unwrap()
    assert len(rg_vs_simple) == 5 + len(DEFAULT_SIMPLE_COMPETITORS)

    c1, c2, c3_te = _make_synthetic_cohorts()
    all_genes = tuple(c for c in c1.expression_tpm.columns if c != "sample_id")
    s0 = c3_te.sample_ids[0]
    row0 = c3_te.expression_tpm.filter(pl.col("sample_id") == s0)
    c3_single = slice_cohort_to_samples(c3_te, [s0])
    c3_flipped_labels = MultiOmicCohort(
        cohort_id=c3_te.cohort_id,
        cancer_type=c3_te.cancer_type,
        sample_ids=c3_te.sample_ids,
        expression_tpm=c3_te.expression_tpm,
        clinical_annotations=c3_te.clinical_annotations.with_columns(
            (1.0 - pl.col("response_binary")).alias("response_binary")
        ),
        tmb_scores=c3_te.tmb_scores,
        driver_mutations=c3_te.driver_mutations,
        cna_scores=c3_te.cna_scores,
    )

    fitted_rg: list[tuple[BiomarkerClassifier, FittedClassifierArtifact, pl.DataFrame]] = []
    for clf in rg_only:
        art = clf.fit((c1, c2)).unwrap()
        assert isinstance(art.model_state, FittedRandomGeneMLModel)
        if clf.predictor_name == "RandomGenes_PyTorch":
            assert isinstance(art.model_state.estimator, FittedPyTorchState)
            for tensor_param in art.model_state.estimator.state_dict_cpu.values():
                assert tensor_param.device.type == "cpu"
                assert not tensor_param.requires_grad
        full_pred = clf.predict(c3_te, art).unwrap().predictions
        flipped_pred = clf.predict(c3_flipped_labels, art).unwrap().predictions
        p_batch = full_pred.filter(pl.col("sample_id") == s0)
        p_single = clf.predict(c3_single, art).unwrap().predictions
        for col in ("raw_score", "score", "probability", "binary_call"):
            assert np.allclose(full_pred[col].to_numpy(), flipped_pred[col].to_numpy(), atol=1e-12)
            assert np.allclose(p_batch[col].to_numpy(), p_single[col].to_numpy(), atol=1e-11), (
                f"Batch vs single mismatch in {clf.predictor_name} ({col})"
            )
        fitted_rg.append((clf, art, p_batch))

    @settings(max_examples=12, deadline=None)
    @given(peer_scale=st.floats(min_value=0.05, max_value=250.0, allow_nan=False, allow_infinity=False))
    def _check_peer_invariance(peer_scale: float) -> None:
        peers = c3_te.expression_tpm.filter(pl.col("sample_id") != s0).with_columns([
            (pl.col(g) * peer_scale + 7.5).alias(g) for g in all_genes
        ])
        c3_perturbed = MultiOmicCohort(
            cohort_id=c3_te.cohort_id,
            cancer_type=c3_te.cancer_type,
            sample_ids=c3_te.sample_ids,
            expression_tpm=pl.concat([row0, peers], how="vertical"),
            clinical_annotations=c3_te.clinical_annotations,
            tmb_scores=c3_te.tmb_scores,
            driver_mutations=c3_te.tmb_scores.map(lambda _: c3_te.driver_mutations.unwrap()) if c3_te.driver_mutations != Nothing else Nothing,
            cna_scores=Nothing,
        )
        for clf_item, art_obj, p0_ref in fitted_rg:
            p_pert = (
                clf_item.predict(c3_perturbed, art_obj)
                .unwrap()
                .predictions.filter(pl.col("sample_id") == s0)
            )
            for col in ("raw_score", "score", "probability", "binary_call"):
                assert np.allclose(p0_ref[col].to_numpy(), p_pert[col].to_numpy(), atol=1e-11)

    _check_peer_invariance()


def test_example_pytorch_classifier_integration_contract() -> None:
    """Verify catalog registration, display label, and zero-leakage invariants for `Example_PyTorch_Classifier`."""
    resolved = resolve_classifier_selection(
        target_names=(EXAMPLE_PYTORCH_PREDICTOR_ID,),
        include_simple_competitors=True,
    ).unwrap()
    assert resolved[0].predictor_name == EXAMPLE_PYTORCH_PREDICTOR_ID
    assert len(resolved) == 1 + len(DEFAULT_SIMPLE_COMPETITORS)
    assert "_" not in get_predictor_display_label(EXAMPLE_PYTORCH_PREDICTOR_ID)

    example_clf = resolved[0]
    c1, c2, c3_te = _make_synthetic_cohorts()
    all_genes = tuple(c for c in c1.expression_tpm.columns if c != "sample_id")
    s0 = c3_te.sample_ids[0]
    row0 = c3_te.expression_tpm.filter(pl.col("sample_id") == s0)
    c3_single = slice_cohort_to_samples(c3_te, [s0])

    art = example_clf.fit((c1, c2)).unwrap()
    assert isinstance(art.model_state, FittedExamplePyTorchModel)
    for tensor_param in art.model_state.state_dict_cpu.values():
        assert tensor_param.device.type == "cpu"
        assert not tensor_param.requires_grad

    c3_flipped = MultiOmicCohort(
        cohort_id=c3_te.cohort_id,
        cancer_type=c3_te.cancer_type,
        sample_ids=c3_te.sample_ids,
        expression_tpm=c3_te.expression_tpm,
        clinical_annotations=c3_te.clinical_annotations.with_columns(
            (1.0 - pl.col("response_binary")).alias("response_binary")
        ),
        tmb_scores=c3_te.tmb_scores,
        driver_mutations=c3_te.driver_mutations,
        cna_scores=c3_te.cna_scores,
    )
    batch_df = example_clf.predict(c3_te, art).unwrap().predictions
    flipped_df = example_clf.predict(c3_flipped, art).unwrap().predictions
    p0_batch = batch_df.filter(pl.col("sample_id") == s0)
    p0_single = example_clf.predict(c3_single, art).unwrap().predictions

    for col in ("raw_score", "score", "probability", "binary_call"):
        assert np.allclose(batch_df[col].to_numpy(), flipped_df[col].to_numpy(), atol=1e-12)
        assert np.allclose(p0_batch[col].to_numpy(), p0_single[col].to_numpy(), atol=1e-11)

    @settings(max_examples=12, deadline=None)
    @given(peer_scale=st.floats(min_value=0.05, max_value=250.0, allow_nan=False, allow_infinity=False))
    def _check_example_peer_invariance(peer_scale: float) -> None:
        peers = c3_te.expression_tpm.filter(pl.col("sample_id") != s0).with_columns([
            (pl.col(g) * peer_scale + 5.0).alias(g) for g in all_genes
        ])
        c3_perturbed = MultiOmicCohort(
            cohort_id=c3_te.cohort_id,
            cancer_type=c3_te.cancer_type,
            sample_ids=c3_te.sample_ids,
            expression_tpm=pl.concat([row0, peers], how="vertical"),
            clinical_annotations=c3_te.clinical_annotations,
            tmb_scores=c3_te.tmb_scores,
            driver_mutations=Nothing,
            cna_scores=Nothing,
        )
        p0_pert = example_clf.predict(c3_perturbed, art).unwrap().predictions.filter(pl.col("sample_id") == s0)
        for col in ("raw_score", "score", "probability", "binary_call"):
            assert np.allclose(p0_batch[col].to_numpy(), p0_pert[col].to_numpy(), atol=1e-11)

    _check_example_peer_invariance()


@settings(max_examples=40, deadline=None)
@given(
    is_cscs=st.booleans(),
    list_only=st.booleans(),
    slurm_job_id=st.text(max_size=12),
    slurm_step_id=st.text(max_size=12),
)
def test_property_cscs_slurm_execution_guard(
    is_cscs: bool,
    list_only: bool,
    slurm_job_id: str,
    slurm_step_id: str,
) -> None:
    """On CSCS Eiger, non-listing execution succeeds iff SLURM_JOB_ID or SLURM_STEP_ID is non-blank."""
    res = validate_cscs_slurm_execution(
        is_cscs=is_cscs,
        env={"SLURM_JOB_ID": slurm_job_id, "SLURM_STEP_ID": slurm_step_id},
        list_only=list_only,
    )
    expected_ok = (not is_cscs) or list_only or bool(slurm_job_id.strip() or slurm_step_id.strip())
    if expected_ok:
        assert isinstance(res, Success)
    else:
        assert isinstance(res, Failure)
        assert "SLURM" in res.failure()


def test_eiger_store_repo_and_scratch_data_end_to_end_cli(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """Verify CLI runs cleanly from a $STORE repo checkout reading $SCRATCH/data and writing only to $SCRATCH."""
    from tme_datasets.paths import get_data_paths

    store_base = tmp_path / "capstor_store"
    store_repo = store_base / "repos" / "tme_analysis"
    (store_repo / "config").mkdir(parents=True)
    (store_repo / "packages").mkdir(parents=True)
    (store_repo / "pyproject.toml").write_text('[project]\nname = "tme_analysis"\n', encoding="utf-8")
    (store_repo / "config" / "data_paths.toml").write_text(
        (REPO_ROOT / "config" / "data_paths.toml").read_text(encoding="utf-8"),
        encoding="utf-8",
    )

    scratch_base = tmp_path / "scratch_eiger"
    scratch_data = scratch_base / "data"
    prep_dir = scratch_data / "preprocessed"
    prep_dir.mkdir(parents=True)

    # Serialize the 3 synthetic cohorts as preprocessed H5ADs in $SCRATCH/data/preprocessed
    for cohort in _make_synthetic_cohorts():
        genes = [c for c in cohort.expression_tpm.columns if c != "sample_id"]
        x_mat = cohort.expression_tpm.select(genes).to_numpy().astype(np.float32)
        obs_pd = cohort.clinical_annotations.to_pandas().set_index("sample_id", drop=False)
        if isinstance(cohort.tmb_scores, Some):
            tmb_map = dict(
                zip(
                    cohort.tmb_scores.unwrap()["sample_id"].to_list(),
                    cohort.tmb_scores.unwrap()["tmb_per_mb"].to_list(),
                )
            )
            obs_pd["TMB_NONSYNONYMOUS"] = [float(tmb_map.get(str(sid), np.nan)) for sid in obs_pd.index]
        var_pd = pd.DataFrame({"gene_name": genes}, index=genes)
        adata = ad.AnnData(
            X=x_mat,
            obs=obs_pd,
            var=var_pd,
            uns={"is_raw_counts": False, "expression_type": "linear_normalized", "normalization_method": "TPM"},
        )
        adata.obs_names.name = None
        adata.var_names.name = None
        adata.write_h5ad(prep_dir / f"{cohort.cohort_id}.h5ad")

    store_files_before = sorted(p.relative_to(store_base) for p in store_base.rglob("*"))

    monkeypatch.delenv("TME_DATA_DIR", raising=False)
    monkeypatch.delenv("SLURM_JOB_ID", raising=False)
    monkeypatch.delenv("SLURM_STEP_ID", raising=False)
    monkeypatch.setenv("STORE", str(store_base))
    monkeypatch.setenv("SCRATCH", str(scratch_base))
    monkeypatch.setenv("CLUSTER_NAME", "eiger")
    monkeypatch.chdir(store_repo)

    # 1. Login-node guard: --list-classifiers is permitted, but benchmark compute is blocked without SLURM_JOB_ID
    assert run_benchmark_main(["--list-classifiers"]) == 0
    assert run_benchmark_main(["--classifier", "Gene_CXCL9", "--eval-mode", "loco"]) == 1

    # 2. Under SLURM allocation: output paths targeting $STORE are rejected
    monkeypatch.setenv("SLURM_JOB_ID", "424242")
    dp_cfg = get_data_paths(repo_root=store_repo)
    assert isinstance(
        resolve_benchmark_output_dir(Some(store_base / "forbidden_out"), store_repo, dp_cfg, is_cscs=True),
        Failure,
    )
    assert run_benchmark_main([
        "--classifier",
        "Gene_CXCL9",
        "--eval-mode",
        "loco",
        "-o",
        str(store_base / "forbidden_out"),
    ]) == 1

    # 3. Standard SLURM execution from $STORE repo defaults data to $SCRATCH/data and output to $SCRATCH/data/output/classifier_benchmark
    exit_code = run_benchmark_main([
        "--classifier",
        "Gene_CXCL9",
        "--vs-simple",
        "--eval-mode",
        "loco",
        "--cohorts",
        "Hugo-iAtlas,Riaz-iAtlas,McDermott-iAtlas",
        "--strata",
        "Pre_Standard",
        "--n-bootstrap",
        "20",
    ])
    assert exit_code == 0

    expected_out = scratch_data / "output" / "classifier_benchmark"
    assert (expected_out / "benchmark_metrics.parquet").is_file()
    assert (expected_out / "meta_analytic_summary.parquet").is_file()
    metrics_df = pl.read_parquet(expected_out / "benchmark_metrics.parquet")
    assert "Gene_CXCL9" in set(metrics_df["predictor_name"].to_list())
    assert "TMB_Genomic" in set(metrics_df["predictor_name"].to_list())

    # Zero files created inside $STORE
    store_files_after = sorted(p.relative_to(store_base) for p in store_base.rglob("*"))
    assert store_files_after == store_files_before


def test_eiger_sbatch_launcher_syntax_and_login_submission(tmp_path: Path) -> None:
    """Verify bash syntax, --wrapper-help, $STORE path rejection, and sbatch argument forwarding."""
    sbatch_script = REPO_ROOT / "scripts" / "benchmark_classifiers" / "run_classifier_benchmark_eiger.sbatch"
    assert sbatch_script.is_file()

    syntax_chk = subprocess.run(["bash", "-n", str(sbatch_script)], capture_output=True, text=True, check=False)
    assert syntax_chk.returncode == 0, syntax_chk.stderr

    help_chk = subprocess.run(
        ["bash", str(sbatch_script), "--wrapper-help"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert help_chk.returncode == 0
    assert "SLURM_ACCOUNT" in help_chk.stdout

    # Mock sbatch and uv in an isolated $STORE + $SCRATCH layout to verify login-node self-submission
    mock_bin = tmp_path / "bin"
    mock_bin.mkdir()
    captured_args_file = tmp_path / "sbatch_captured.txt"
    mock_sbatch = mock_bin / "sbatch"
    mock_sbatch.write_text(
        f'#!/usr/bin/env bash\nprintf "%s\\n" "$@" > "{captured_args_file}"\necho "Submitted batch job 999001"\n',
        encoding="utf-8",
    )
    mock_sbatch.chmod(0o755)

    mock_uv = mock_bin / "uv"
    mock_uv.write_text("#!/usr/bin/env bash\nexit 0\n", encoding="utf-8")
    mock_uv.chmod(0o755)

    store_dir = tmp_path / "store_root"
    scratch_dir = tmp_path / "scratch_root"
    venv_bin = scratch_dir / ".venvs" / "tme_analysis" / "bin"
    venv_bin.mkdir(parents=True)
    fake_py = venv_bin / "python"
    fake_py.write_text("#!/usr/bin/env bash\nexit 0\n", encoding="utf-8")
    fake_py.chmod(0o755)

    base_env = {
        "PATH": f"{mock_bin}:/usr/bin:/bin",
        "USER": "testuser",
        "HOME": str(tmp_path),
        "STORE": str(store_dir),
        "SCRATCH": str(scratch_dir),
        "REPO_ROOT": str(REPO_ROOT),
    }

    # Missing $SCRATCH/data must fail pre-flight before invoking sbatch
    missing_data_run = subprocess.run(
        ["bash", str(sbatch_script), "--classifier", "Gene_CXCL9"],
        env=base_env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert missing_data_run.returncode != 0
    assert not captured_args_file.exists()

    # Create $SCRATCH/data and verify TME_DATA_DIR inside $STORE is rejected
    (scratch_dir / "data").mkdir(parents=True)
    bad_store_env = {**base_env, "TME_DATA_DIR": str(store_dir / "data")}
    store_data_run = subprocess.run(
        ["bash", str(sbatch_script), "--classifier", "Gene_CXCL9"],
        env=bad_store_env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert store_data_run.returncode != 0
    assert "cannot reside on persistent $STORE" in store_data_run.stderr

    # Valid pre-flight submits via sbatch with em25/normal, $SCRATCH/slurm_logs, and forwarded CLI args
    ok_run = subprocess.run(
        ["bash", str(sbatch_script), "--classifier", "Gene_CXCL9", "--vs-simple", "--eval-mode", "loco"],
        env=base_env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert ok_run.returncode == 0, ok_run.stderr
    sbatch_args = captured_args_file.read_text(encoding="utf-8").splitlines()
    assert "-A" in sbatch_args and "em25" in sbatch_args
    assert "-p" in sbatch_args and "normal" in sbatch_args
    assert any(str(scratch_dir / "slurm_logs") in arg for arg in sbatch_args)
    assert sbatch_args[-5:] == ["--classifier", "Gene_CXCL9", "--vs-simple", "--eval-mode", "loco"]




