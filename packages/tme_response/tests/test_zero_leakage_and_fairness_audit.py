"""Adversarial property-based (`hypothesis`) and unit tests for zero data leakage and 47-classifier fairness."""

from __future__ import annotations

import numpy as np
import pandas as pd
import polars as pl
from hypothesis import given, settings, strategies as st
from returns.maybe import Nothing, Some
from returns.result import Failure, Success

from tme_datasets.genesets.collections import AYERS_T_CELL_INFLAMED_GEP
from tme_datasets.preprocessing.metadata import harmonize_obs_metadata
from tme_response import (
    DECONV_PREDICTOR_ID,
    META42_STATE_COLS,
    SHARED_SUPERVISED_C_GRID,
    BenchmarkConfig,
    CombinedPoolSpec,
    DeconvClassifierResources,
    DilutionConfig,
    DropoutConfig,
    EvaluationMode,
    FittedDeconvMeta42Model,
    JitterConfig,
    MultiOmicCohort,
    PerturbationSweepConfig,
    PredictionResult,
    PredictorCategory,
    SingleCellReferenceMatrix,
    StratumFilterConfig,
    assert_disjoint_train_test,
    build_all_47_classifiers,
    calculate_brier_score,
    calculate_decision_curve,
    collect_required_genes,
    compute_cohort_predictability,
    linearize_samplewise_tpm,
    make_consensus_meta42_classifier,
    make_supervised_gene_panel_classifier,
    pool_calibrated_oof_predictions,
    pool_loco_predictions,
    run_benchmark,
    run_loco_perturbation_benchmark,
    run_multi_stratum_benchmark,
    select_classifiers_by_name,
    slice_cohorts_by_strata,
)
from tme_response.evaluation.benchmark import _build_repeated_cv_splits


def _make_live_deconv_world() -> tuple[
    tuple[MultiOmicCohort, MultiOmicCohort, MultiOmicCohort],
    DeconvClassifierResources,
    tuple[str, ...],
]:
    """Construct 3 synthetic multi-omic cohorts and a live SingleCellReferenceMatrix (empty fractions_df)."""
    rng = np.random.default_rng(2026)
    dummy_ref = SingleCellReferenceMatrix(
        state_cols=META42_STATE_COLS,
        gene_names=tuple(sorted(AYERS_T_CELL_INFLAMED_GEP.genes)),
        phi_matrix=np.ones((len(META42_STATE_COLS), len(AYERS_T_CELL_INFLAMED_GEP.genes)), dtype=np.float64),
    )
    all_47_probe = build_all_47_classifiers(
        DeconvClassifierResources(
            sc_weights=tuple(0.0 for _ in META42_STATE_COLS),
            reference_matrix=Some(dummy_ref),
        )
    )
    all_genes = tuple(sorted(collect_required_genes(all_47_probe) | {"GZMA", "PRF1", "CXCL9", "CD8A", "B2M"}))

    phi_raw = rng.gamma(shape=1.5, scale=2.0, size=(len(META42_STATE_COLS), len(all_genes)))
    phi_norm = phi_raw / np.sum(phi_raw, axis=1, keepdims=True)
    sc_ref = SingleCellReferenceMatrix(
        state_cols=META42_STATE_COLS,
        gene_names=all_genes,
        phi_matrix=phi_norm,
        deconv_iters=25,
    )
    sc_weights = tuple(
        float(1.0 if idx % 3 == 0 else (-0.8 if idx % 3 == 1 else 0.1))
        for idx in range(len(META42_STATE_COLS))
    )
    deconv_res = DeconvClassifierResources(
        sc_weights=sc_weights,
        reference_matrix=Some(sc_ref),
    )

    cohorts_out: list[MultiOmicCohort] = []
    for c_idx, (cid, ctype) in enumerate((
        ("AuditMel1", "Melanoma"),
        ("AuditMel2", "Melanoma"),
        ("AuditRcc1", "Renal Cell Carcinoma"),
    )):
        c_rng = np.random.default_rng(500 + c_idx)
        n = 16
        sids = tuple(f"{cid}_S{i}" for i in range(n))
        pats = [f"{cid}_P{i}" for i in range(n)]
        y_bin = [float(1 if i % 2 == 0 else 0) for i in range(n)]

        # Simulate true cell-state mixtures correlated with response so InstaPrism recovers signal
        alpha_dir = np.array([
            2.2 if (s_i % 3 == 0) else 0.8 for s_i in range(len(META42_STATE_COLS))
        ])
        alpha_non = np.array([
            0.8 if (s_i % 3 == 0) else 2.0 for s_i in range(len(META42_STATE_COLS))
        ])
        theta_true = np.vstack([
            c_rng.dirichlet(alpha_dir if y == 1.0 else alpha_non) for y in y_bin
        ])
        bulk_mat = (theta_true @ phi_norm) * 1e6 + c_rng.uniform(0.5, 5.0, size=(n, len(all_genes)))

        expr_cols: dict[str, object] = {"sample_id": list(sids)}
        for g_i, g_name in enumerate(all_genes):
            expr_cols[g_name] = bulk_mat[:, g_i].tolist()

        clin_df = pl.DataFrame({
            "sample_id": list(sids),
            "patient_id": pats,
            "response_binary": y_bin,
            "response_recist": ["PR" if y == 1.0 else "PD" for y in y_bin],
            "biopsy_timepoint": ["Pre" for _ in range(n)],
            "os_months": (12.0 + np.asarray(y_bin) * 10.0 + c_rng.uniform(1.0, 8.0, size=n)).tolist(),
            "os_event": [1 if y == 0.0 else (0 if i % 4 == 0 else 1) for i, y in enumerate(y_bin)],
        })
        tmb_df = pl.DataFrame({
            "sample_id": list(sids),
            "tmb_per_mb": (c_rng.uniform(2.0, 15.0, size=n) + np.asarray(y_bin) * 4.0).tolist(),
        })
        drv_df = pl.DataFrame({
            "sample_id": [sids[0]],
            "gene": ["B2M"],
            "variant_classification": ["Nonsense_Mutation"],
            "is_inactivating": [True],
        })
        cohorts_out.append(
            MultiOmicCohort(
                cohort_id=cid,
                cancer_type=ctype,
                sample_ids=sids,
                expression_tpm=pl.DataFrame(expr_cols),
                clinical_annotations=clin_df,
                tmb_scores=Some(tmb_df),
                driver_mutations=Some(drv_df),
                cna_scores=Nothing,
            )
        )

    return (cohorts_out[0], cohorts_out[1], cohorts_out[2]), deconv_res, all_genes


def test_l1_timepoint_harmonization_ignores_biopsy_site_and_substring_on() -> None:
    """Verify BIOPSY_SITE ('Colon', 'Peritoneum') never corrupts SAMPLE_TREATMENT ('Pre', 'On') and strata isolate Pre."""
    obs_pd = pd.DataFrame(
        {
            "BIOPSY_SITE": ["Skin", "Colon", "Peritoneum", "Lung", "Colon"],
            "SAMPLE_TREATMENT": ["Pre", "Pre", "Pre", "On", "Post"],
            "PATIENT_ID": ["PT1", "PT2", "PT3", "PT1", "PT2"],
            "RESPONDER": ["Responder", "Non-responder", "Responder", "Responder", "Non-responder"],
        },
        index=["S1", "S2", "S3", "S4", "S5"],
    )
    harmonized = harmonize_obs_metadata(obs_pd).unwrap()
    assert harmonized["biopsy_timepoint"].to_list() == ["Pre", "Pre", "Pre", "On-Treatment", "Post"]
    assert harmonized["patient_id"].to_list() == ["PT1", "PT2", "PT3", "PT1", "PT2"]

    # Verify slice_cohorts_by_strata excludes 'Unknown' from Pre_Standard when explicit Pre/On exist
    # and deduplicates multiple Pre biopsies of the same patient_id
    clin_df = pl.DataFrame({
        "sample_id": [f"S{i}" for i in range(14)],
        "patient_id": ["P0", "P0", *[f"P{i}" for i in range(1, 13)]],
        "response_binary": [1.0, 1.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0],
        "response_recist": ["PR", "PR", *(["PR", "PD"] * 6)],
        "biopsy_timepoint": ["Pre", "Pre", *(["Pre"] * 10), "On-Treatment", "Unknown"],
    })
    expr_df = pl.DataFrame({
        "sample_id": [f"S{i}" for i in range(14)],
        "CD8A": [float(i + 1) for i in range(14)],
    })
    cohort = MultiOmicCohort(
        cohort_id="TimepointCohort",
        cancer_type="Melanoma",
        sample_ids=tuple(f"S{i}" for i in range(14)),
        expression_tpm=expr_df,
        clinical_annotations=clin_df,
        tmb_scores=Nothing,
        driver_mutations=Nothing,
        cna_scores=Nothing,
    )
    sliced = slice_cohorts_by_strata(
        (cohort,),
        StratumFilterConfig(min_samples=8, min_class_samples=3, selected_strata=Some(("Pre_Standard",))),
    )
    pre_c = sliced["Pre_Standard"][0]
    # S1 (duplicate Pre of P0), S12 (On-Treatment), and S13 (Unknown) must all be excluded -> 11 unique Pre patients
    assert len(pre_c.sample_ids) == 11
    assert "S1" not in pre_c.sample_ids
    assert "S12" not in pre_c.sample_ids
    assert "S13" not in pre_c.sample_ids


def test_l2_patient_level_leakage_guard_and_longitudinal_group_cv() -> None:
    """Verify assert_disjoint_train_test rejects shared patient_id and REPEATED_CV groups biopsies by patient."""
    (c1, _, _), _, _ = _make_live_deconv_world()

    # Build paired Pre and On biopsies sharing identical patient_id values under distinct sample_ids
    pre_clin = c1.clinical_annotations
    on_sids = tuple(f"{sid}_ON" for sid in c1.sample_ids)
    on_clin = pre_clin.with_columns([
        pl.Series("sample_id", list(on_sids)),
        pl.lit("On-Treatment").alias("biopsy_timepoint"),
    ])
    on_expr = c1.expression_tpm.with_columns(pl.Series("sample_id", list(on_sids)))
    c1_on = MultiOmicCohort(
        cohort_id=c1.cohort_id,
        cancer_type=c1.cancer_type,
        sample_ids=on_sids,
        expression_tpm=on_expr,
        clinical_annotations=on_clin,
        tmb_scores=Nothing,
        driver_mutations=Nothing,
        cna_scores=Nothing,
    )

    # Distinct sample_ids, same patient_ids -> MUST fail patient leakage check!
    leak_check = assert_disjoint_train_test((c1,), c1_on)
    assert isinstance(leak_check, Failure)
    assert "patient leakage" in leak_check.failure().lower()

    # Combine longitudinal biopsies into one All_Standard cohort (32 biopsies across 16 patients)
    longitudinal = MultiOmicCohort(
        cohort_id="LongitudinalMel",
        cancer_type="Melanoma",
        sample_ids=c1.sample_ids + on_sids,
        expression_tpm=pl.concat([c1.expression_tpm, on_expr], how="vertical"),
        clinical_annotations=pl.concat([pre_clin, on_clin], how="vertical"),
        tmb_scores=Nothing,
        driver_mutations=Nothing,
        cna_scores=Nothing,
    )
    y_all = longitudinal.clinical_annotations["response_binary"].to_numpy().astype(np.float64)
    k_eff, splits = _build_repeated_cv_splits(
        longitudinal,
        longitudinal.clinical_annotations,
        longitudinal.sample_ids,
        y_all,
        BenchmarkConfig(mode=EvaluationMode.REPEATED_CV, cv_folds=4, cv_repeats=3, seed=42),
    )
    assert k_eff == 4
    sid_to_pat = dict(
        zip(
            longitudinal.clinical_annotations["sample_id"].to_list(),
            longitudinal.clinical_annotations["patient_id"].to_list(),
        )
    )
    for _, tr_sids, va_sids in splits:
        tr_pats = {sid_to_pat[s] for s in tr_sids}
        va_pats = {sid_to_pat[s] for s in va_sids}
        assert len(tr_pats & va_pats) == 0

    clf = select_classifiers_by_name(
        (make_supervised_gene_panel_classifier("Supervised_Mini", ("CXCL9", "CD8A", "GZMA")),),
        ["Supervised_Mini"],
    ).unwrap()
    cv_res = run_benchmark(
        (longitudinal,),
        clf,
        BenchmarkConfig(
            mode=EvaluationMode.REPEATED_CV,
            cv_folds=4,
            cv_repeats=2,
            n_bootstrap=30,
            enable_combined_pools=False,
        ),
        time_stratum="All",
        response_stratum="Standard",
    )
    assert isinstance(cv_res, Success)


@settings(max_examples=15, deadline=None)
@given(peer_scale=st.floats(min_value=0.05, max_value=250.0, allow_nan=False, allow_infinity=False))
def test_f1_samplewise_tpm_linearization_has_zero_peer_leakage(peer_scale: float) -> None:
    """Property: linearize_samplewise_tpm scales each row independently to 10^6 TPM with 0.0 peer coupling."""
    rng = np.random.default_rng(91)
    x_log2 = rng.uniform(0.0, 12.0, size=(6, 25))
    uns_meta = {"log1p_transformed": True, "log_base": 2}

    tpm_clean = linearize_samplewise_tpm(x_log2, uns_meta)
    assert np.allclose(np.sum(tpm_clean, axis=1), 1e6, rtol=1e-9)

    x_pert = x_log2.copy()
    x_pert[1:, :] = np.clip(x_pert[1:, :] * peer_scale + 1.5, 0.0, 18.0)
    tpm_pert = linearize_samplewise_tpm(x_pert, uns_meta)
    assert np.allclose(tpm_clean[0], tpm_pert[0], atol=1e-9)


@settings(max_examples=8, deadline=None)
@given(peer_scale=st.floats(min_value=0.05, max_value=200.0, allow_nan=False, allow_infinity=False))
def test_l3_live_single_cell_instaprism_deconvolution_has_zero_test_peer_leakage(peer_scale: float) -> None:
    """Property: Live InstaPrism deconvolution in Deconvolution_Inference_Our has 0.0 test-peer dependence."""
    (c1, c2, c3_test), deconv_res, all_genes = _make_live_deconv_world()
    deconv_clf = make_consensus_meta42_classifier(deconv_res)
    assert len(deconv_clf.required_genes) == len(all_genes)

    art = deconv_clf.fit((c1, c2)).unwrap()
    assert isinstance(art.model_state, FittedDeconvMeta42Model)
    # Pure deconvolution representation: 42 CLR + 42 raw fractions + 1 SC prior + 1 Shannon entropy = 86 (zero bulk RNA markers)
    assert len(art.model_state.coef) == 2 * len(META42_STATE_COLS) + 2

    target_sid = c3_test.sample_ids[0]
    row0 = c3_test.expression_tpm.filter(pl.col("sample_id") == target_sid)
    peers = c3_test.expression_tpm.filter(pl.col("sample_id") != target_sid).with_columns([
        (pl.col(g) * peer_scale + 11.0).alias(g) for g in all_genes
    ])
    c3_peer_perturbed = MultiOmicCohort(
        cohort_id=c3_test.cohort_id,
        cancer_type=c3_test.cancer_type,
        sample_ids=c3_test.sample_ids,
        expression_tpm=pl.concat([row0, peers], how="vertical"),
        clinical_annotations=c3_test.clinical_annotations,
        tmb_scores=c3_test.tmb_scores,
        driver_mutations=c3_test.driver_mutations,
        cna_scores=Nothing,
    )

    p_clean = deconv_clf.predict(c3_test, art).unwrap().predictions.filter(pl.col("sample_id") == target_sid)
    p_pert = deconv_clf.predict(c3_peer_perturbed, art).unwrap().predictions.filter(pl.col("sample_id") == target_sid)
    for col in ("raw_score", "score", "probability", "binary_call"):
        assert np.allclose(p_clean[col].to_numpy(), p_pert[col].to_numpy(), atol=1e-11), (
            f"Live InstaPrism test-peer leakage detected in column '{col}'"
        )


@settings(max_examples=12, deadline=None)
@given(peer_cohort_scale=st.floats(min_value=0.02, max_value=500.0, allow_nan=False, allow_infinity=False))
def test_l4_l5_precalibrated_brier_dca_and_pooling_have_zero_test_leakage(
    peer_cohort_scale: float,
) -> None:
    """Property: Precalibrated Brier, DCA, and LOCO pooling are invariant to peer test cohorts and test label flips."""
    c1_clin = pl.DataFrame({
        "sample_id": [f"A{i}" for i in range(10)],
        "response_binary": [0.0, 1.0] * 5,
    })
    c2_clin = pl.DataFrame({
        "sample_id": [f"B{i}" for i in range(10)],
        "response_binary": [1.0, 0.0] * 5,
    })
    p1 = PredictionResult(
        predictor_name="MockCalib",
        category=PredictorCategory.SIGNATURE,
        predictions=pl.DataFrame({
            "sample_id": [f"A{i}" for i in range(10)],
            "raw_score": np.linspace(-2.0, 2.0, 10).tolist(),
            "score": np.linspace(-1.5, 1.5, 10).tolist(),
            "probability": np.linspace(0.15, 0.85, 10).tolist(),
            "binary_call": [0, 0, 0, 0, 0, 1, 1, 1, 1, 1],
        }),
    )
    p2_base = PredictionResult(
        predictor_name="MockCalib",
        category=PredictorCategory.SIGNATURE,
        predictions=pl.DataFrame({
            "sample_id": [f"B{i}" for i in range(10)],
            "raw_score": np.linspace(-1.0, 3.0, 10).tolist(),
            "score": np.linspace(-0.5, 2.5, 10).tolist(),
            "probability": np.linspace(0.25, 0.90, 10).tolist(),
            "binary_call": [0, 0, 0, 1, 1, 1, 1, 1, 1, 1],
        }),
    )
    p2_scaled = PredictionResult(
        predictor_name="MockCalib",
        category=PredictorCategory.SIGNATURE,
        predictions=p2_base.predictions.with_columns([
            (pl.col("raw_score") * peer_cohort_scale + 100.0).alias("raw_score"),
            (pl.col("score") * peer_cohort_scale + 100.0).alias("score"),
        ]),
    )

    _, pooled_base = pool_calibrated_oof_predictions(
        [("C1", c1_clin, [p1]), ("C2", c2_clin, [p2_base])], group_id="Pool"
    ).unwrap()
    _, pooled_scaled = pool_calibrated_oof_predictions(
        [("C1", c1_clin, [p1]), ("C2", c2_clin, [p2_scaled])], group_id="Pool"
    ).unwrap()
    _, loco_scaled = pool_loco_predictions(
        [("C1", c1_clin, [p1]), ("C2", c2_clin, [p2_scaled])], group_id="Pool"
    ).unwrap()

    c1_from_base = pooled_base[0].predictions.filter(pl.col("sample_id").str.starts_with("C1::"))
    c1_from_scaled = pooled_scaled[0].predictions.filter(pl.col("sample_id").str.starts_with("C1::"))
    c1_from_loco = loco_scaled[0].predictions.filter(pl.col("sample_id").str.starts_with("C1::"))
    assert np.allclose(c1_from_base["score"].to_numpy(), c1_from_scaled["score"].to_numpy(), atol=1e-12)
    assert np.allclose(c1_from_base["score"].to_numpy(), c1_from_loco["score"].to_numpy(), atol=1e-12)

    # Precalibrated Brier is strictly invariant to raw score stretching
    brier_1 = calculate_brier_score(
        [0.0, 1.0, 0.0, 1.0],
        [-1.0, 1.0, -0.5, 9999.0 * peer_cohort_scale],
        y_prob=Some([0.2, 0.8, 0.3, 0.7]),
    )
    brier_2 = calculate_brier_score(
        [0.0, 1.0, 0.0, 1.0],
        [-1.0, 1.0, -0.5, 0.5],
        y_prob=Some([0.2, 0.8, 0.3, 0.7]),
    )
    assert np.isclose(brier_1, brier_2, atol=1e-12)

    # Precalibrated DCA does NOT fit Platt scaling on y_true (even if scores anti-correlate with y_true)
    dca_res = calculate_decision_curve(
        y_true=[1, 1, 1, 1, 1, 0, 0, 0, 0, 0],
        y_score=[-5.0] * 10,
        predictor_name="MockCalib",
        thresholds=[0.5],
        calibration="precalibrated",
        y_prob=Some([0.9, 0.9, 0.1, 0.1, 0.1, 0.9, 0.1, 0.1, 0.1, 0.1]),
    ).unwrap()
    model_row = dca_res.filter(pl.col("strategy") == "MockCalib").to_dicts()[0]
    # Exact threshold on y_prob >= 0.5: 2 true positives (indices 0,1) and 1 false positive (index 5)
    assert model_row["true_positives"] == 2
    assert model_row["false_positives"] == 1


def test_f2_f3_f4_f5_f6_all_47_classifiers_parity_intersection_and_loco_perturbations() -> None:
    """Verify all 47 classifiers share C-grid/intersection parity, case-insensitive predictability, and LOCO PRI."""
    (c1, c2, c3), deconv_res, _ = _make_live_deconv_world()
    all_47 = build_all_47_classifiers(deconv_res)
    assert len(all_47) == 47
    assert len(SHARED_SUPERVISED_C_GRID) == 7

    # Restrict c3's TMB to 12 of 16 samples and verify common_sample_intersection=True aligns ALL 47 classifiers to n=12
    c3_partial_tmb = MultiOmicCohort(
        cohort_id=c3.cohort_id,
        cancer_type=c3.cancer_type,
        sample_ids=c3.sample_ids,
        expression_tpm=c3.expression_tpm,
        clinical_annotations=c3.clinical_annotations,
        tmb_scores=Some(c3.tmb_scores.unwrap().head(12)),
        driver_mutations=c3.driver_mutations,
        cna_scores=Nothing,
    )
    pools = (
        CombinedPoolSpec(
            pool_id="AuditPanCancer-Combined",
            cancer_type="Pan-Cancer",
            member_cohort_ids=("AuditMel1", "AuditMel2", "AuditRcc1"),
        ),
    )
    suite = run_multi_stratum_benchmark(
        raw_cohorts=(c1, c2, c3_partial_tmb),
        classifiers=all_47,
        config=BenchmarkConfig(
            mode=EvaluationMode.LOCO,
            n_bootstrap=25,
            combined_pools=pools,
            common_sample_intersection=True,
        ),
        stratum_config=StratumFilterConfig(
            min_samples=10,
            min_class_samples=3,
            selected_strata=Some(("Pre_Standard",)),
        ),
    ).unwrap()

    df = suite.metrics_df
    assert set(df["predictor_name"].to_list()) == {c.predictor_name for c in all_47}
    # Transductive within-test-cohort 'standardized' pooling must NEVER appear
    assert "standardized" not in set(df["pooling_strategy"].to_list())
    assert {"cohort", "loco_standardized", "raw"} == set(df["pooling_strategy"].to_list())

    c3_rows = df.filter((pl.col("cohort_id") == "AuditRcc1") & (pl.col("pooling_strategy") == "cohort"))
    assert len(c3_rows) == 47
    assert set(c3_rows["n_samples"].to_list()) == {12}

    # Case-insensitive category handling in compute_cohort_predictability (F5)
    pred_snake = compute_cohort_predictability(c3_rows).unwrap()
    c3_title = c3_rows.with_columns(
        pl.when(pl.col("predictor_name") == DECONV_PREDICTOR_ID)
        .then(pl.lit("Cell Deconvolution"))
        .otherwise(pl.col("category").str.replace_all("_", " ").str.to_titlecase())
        .alias("category")
    )
    pred_title = compute_cohort_predictability(c3_title).unwrap()
    assert np.isclose(
        pred_snake["mean_roc_auc_rna"][0],
        pred_title["mean_roc_auc_rna"][0],
        atol=1e-9,
    )

    # LOCO perturbation sweep across fixed-rule, deconvolution, and supervised panel classifiers (L4, F6)
    pert_subset = select_classifiers_by_name(
        all_47, ["Gene_CD8A", DECONV_PREDICTOR_ID, "Supervised_Ayers_IFNG_6"]
    ).unwrap()
    mini_sweep = PerturbationSweepConfig(
        jitter_sigmas=(0.0, 0.5),
        dropout_rates=(0.3,),
        dilution_factors=(0.5,),
        label_noise_rates=(0.4,),
    )
    pert_df = run_loco_perturbation_benchmark(
        cohorts=(c1, c2, c3),
        classifiers=pert_subset,
        sweep_config=Some(mini_sweep),
        n_bootstrap=20,
        seed=42,
    ).unwrap()
    assert set(pert_df["predictor_name"].to_list()) == {
        "Gene_CD8A",
        DECONV_PREDICTOR_ID,
        "Supervised_Ayers_IFNG_6",
    }
    assert set(pert_df["perturbation_type"].to_list()) == {"jitter", "dropout", "dilution", "label_noise"}

    # Because label_noise perturbs ONLY training labels (never held-out test labels!), 0-parameter Gene_CD8A's
    # continuous ROC-AUC on clean held-out test cohorts is strictly invariant between jitter=0.0 and label_noise=0.4
    cd8_base = (
        pert_df.filter(
            (pl.col("predictor_name") == "Gene_CD8A")
            & (pl.col("perturbation_type") == "jitter")
            & (pl.col("intensity") == 0.0)
        )
        .sort("cohort_id")["roc_auc"]
        .to_numpy()
    )
    cd8_lnoise = (
        pert_df.filter(
            (pl.col("predictor_name") == "Gene_CD8A")
            & (pl.col("perturbation_type") == "label_noise")
        )
        .sort("cohort_id")["roc_auc"]
        .to_numpy()
    )
    assert np.allclose(cd8_base, cd8_lnoise, atol=1e-12)
