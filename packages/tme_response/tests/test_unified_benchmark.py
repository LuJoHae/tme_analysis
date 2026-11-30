"""Property-based (`hypothesis`) and unit tests for the unified `tme_response` classifier & benchmark engine."""

from __future__ import annotations

import numpy as np
import polars as pl
from hypothesis import given, settings, strategies as st
from returns.maybe import Nothing, Some
from returns.result import Failure, Success

import tme_response
from tme_response import (
    META42_STATE_COLS,
    BenchmarkConfig,
    CombinedPoolSpec,
    DeconvClassifierResources,
    EvaluationMode,
    MultiOmicCohort,
    StratumFilterConfig,
    assert_disjoint_train_test,
    build_all_32_classifiers,
    build_comparator_classifiers,
    build_supervised_panel_classifiers,
    collect_required_genes,
    make_consensus_meta42_classifier,
    make_supervised_gene_panel_classifier,
    run_benchmark,
    run_holdout_benchmark,
    run_multi_stratum_benchmark,
    select_classifiers_by_name,
)


def _synthetic_cohort_and_fractions(
    cohort_id: str,
    cancer_type: str,
    sample_ids: tuple[str, ...],
    genes: tuple[str, ...],
    seed: int,
) -> tuple[MultiOmicCohort, pl.DataFrame]:
    rng = np.random.default_rng(seed)
    n = len(sample_ids)
    y_bin = [float(1 if i % 3 == 0 else 0) for i in range(n)]
    # Inject subtle signal correlated with y_bin so classifiers fit non-trivial models
    expr_data: dict[str, list[object]] = {"sample_id": list(sample_ids)}
    for idx, g in enumerate(genes):
        base = rng.uniform(0.5, 25.0, size=n)
        shift = np.asarray(y_bin) * (4.0 if idx % 2 == 0 else -1.5)
        expr_data[g] = np.clip(base + shift, 0.05, None).tolist()

    clin_df = pl.DataFrame({
        "sample_id": list(sample_ids),
        "response_binary": y_bin,
        "response_recist": ["PR" if y == 1.0 else "PD" for y in y_bin],
        "biopsy_timepoint": ["Pre" for _ in range(n)],
    })
    tmb_df = pl.DataFrame({
        "sample_id": list(sample_ids),
        "tmb_per_mb": (rng.uniform(1.0, 20.0, size=n) + np.asarray(y_bin) * 3.0).tolist(),
    })
    drv_df = pl.DataFrame({
        "sample_id": [sample_ids[-1]],
        "gene": ["B2M"],
        "variant_classification": ["Nonsense_Mutation"],
        "is_inactivating": [True],
    })
    cohort = MultiOmicCohort(
        cohort_id=cohort_id,
        cancer_type=cancer_type,
        sample_ids=sample_ids,
        expression_tpm=pl.DataFrame(expr_data),
        clinical_annotations=clin_df,
        tmb_scores=Some(tmb_df),
        driver_mutations=Some(drv_df),
        cna_scores=Nothing,
    )

    dirichlet_raw = rng.dirichlet(np.ones(len(META42_STATE_COLS)), size=n)
    frac_cols: dict[str, list[object]] = {
        "cohort": [cohort_id for _ in range(n)],
        "sample_id": [f"{cohort_id}__{sid}" for sid in sample_ids],
    }
    for s_idx, s_col in enumerate(META42_STATE_COLS):
        frac_cols[s_col] = dirichlet_raw[:, s_idx].tolist()

    return cohort, pl.DataFrame(frac_cols)


def _build_synthetic_world() -> tuple[tuple[MultiOmicCohort, ...], DeconvClassifierResources, tuple[str, ...]]:
    comparators = build_comparator_classifiers()
    sup_panels = build_supervised_panel_classifiers()
    all_genes = tuple(sorted(collect_required_genes((*comparators, *sup_panels)) | {"CXCL9", "CD8A", "GZMA", "PRF1"}))

    c1, f1 = _synthetic_cohort_and_fractions("SynMel1", "Melanoma", tuple(f"M1_{i}" for i in range(15)), all_genes, 101)
    c2, f2 = _synthetic_cohort_and_fractions("SynMel2", "Melanoma", tuple(f"M2_{i}" for i in range(15)), all_genes, 202)
    c3, f3 = _synthetic_cohort_and_fractions("SynRcc1", "Renal Cell Carcinoma", tuple(f"R1_{i}" for i in range(15)), all_genes, 303)

    frac_df = pl.concat([f1, f2, f3], how="vertical")
    rng = np.random.default_rng(77)
    sc_w = tuple(float(v) for v in rng.normal(0.0, 1.0, size=len(META42_STATE_COLS)).tolist())
    state_markers = {
        s: (all_genes[idx % len(all_genes)], all_genes[(idx + 1) % len(all_genes)])
        for idx, s in enumerate(META42_STATE_COLS)
    }
    deconv_res = DeconvClassifierResources(
        fractions_df=frac_df,
        sc_weights=sc_w,
        state_markers=state_markers,
    )
    return (c1, c2, c3), deconv_res, all_genes


def test_legacy_in_sample_benchmark_is_removed_and_leakage_is_banned() -> None:
    """Verify legacy `run_cohort_benchmark` is deleted and any train/test overlap returns Failure."""
    assert not hasattr(tme_response, "run_cohort_benchmark")

    cohorts, deconv_res, _ = _build_synthetic_world()
    c1, c2, _ = cohorts
    clfs = select_classifiers_by_name(build_all_32_classifiers(deconv_res), ["Gene_CD8A", "Deconvolution_Inference_Our"]).unwrap()

    # 1. LOCO with <2 cohorts must fail
    res_single_loco = run_benchmark((c1,), clfs, BenchmarkConfig(mode=EvaluationMode.LOCO))
    assert isinstance(res_single_loco, Failure)

    # 2. Holdout with identical cohort in train and test must fail
    res_same_holdout = run_holdout_benchmark((c1, c2), (c1,), clfs)
    assert isinstance(res_same_holdout, Failure)
    assert "leakage" in res_same_holdout.failure().lower()

    # 3. Holdout without explicit test cohorts in run_benchmark must fail
    res_missing_test = run_benchmark((c1, c2), clfs, BenchmarkConfig(mode=EvaluationMode.HOLDOUT))
    assert isinstance(res_missing_test, Failure)

    # 4. Partial sample overlap within cohort must fail assert_disjoint_train_test
    sub_a = tme_response.slice_cohort_to_samples(c1, c1.sample_ids[:10])
    sub_b = tme_response.slice_cohort_to_samples(c1, c1.sample_ids[8:])
    assert isinstance(assert_disjoint_train_test((sub_a,), sub_b), Failure)


@settings(max_examples=8, deadline=None)
@given(flip_all=st.booleans(), seed_perm=st.integers(min_value=1, max_value=10000))
def test_all_32_and_supervised_classifiers_are_strictly_blind_to_test_labels(
    flip_all: bool,
    seed_perm: int,
) -> None:
    """Property: Mutating or inverting `test_cohort` clinical labels has 0.0 effect on predictions."""
    cohorts, deconv_res, _ = _build_synthetic_world()
    c1, c2, c3_test = cohorts
    all_clfs = (
        *build_all_32_classifiers(deconv_res),
        make_supervised_gene_panel_classifier("Supervised_Mini", ("CXCL9", "CD8A", "GZMA", "PRF1")),
    )

    rng = np.random.default_rng(seed_perm)
    orig_y = c3_test.clinical_annotations["response_binary"].to_numpy()
    mutated_y = (1.0 - orig_y) if flip_all else rng.choice([0.0, 1.0], size=len(orig_y))
    c3_mutated_labels = MultiOmicCohort(
        cohort_id=c3_test.cohort_id,
        cancer_type=c3_test.cancer_type,
        sample_ids=c3_test.sample_ids,
        expression_tpm=c3_test.expression_tpm,
        clinical_annotations=c3_test.clinical_annotations.with_columns(
            pl.Series("response_binary", mutated_y.tolist())
        ),
        tmb_scores=c3_test.tmb_scores,
        driver_mutations=c3_test.driver_mutations,
        cna_scores=c3_test.cna_scores,
    )

    for clf in all_clfs:
        art = clf.fit((c1, c2)).unwrap()
        p_orig = clf.predict(c3_test, art).unwrap().predictions
        p_mut = clf.predict(c3_mutated_labels, art).unwrap().predictions
        for col in ("raw_score", "score", "probability", "binary_call"):
            assert np.array_equal(p_orig[col].to_numpy(), p_mut[col].to_numpy()), (
                f"Test-label leakage in {clf.predictor_name} column {col}"
            )


@settings(max_examples=8, deadline=None)
@given(peer_scale=st.floats(min_value=0.05, max_value=300.0, allow_nan=False, allow_infinity=False))
def test_all_32_and_supervised_classifiers_have_zero_test_peer_leakage(peer_scale: float) -> None:
    """Property: Perturbing test peers 1..N-1 (RNA, TMB, B2M mutations) leaves patient 0's predictions invariant."""
    cohorts, deconv_res, all_genes = _build_synthetic_world()
    c1, c2, c3_test = cohorts
    all_clfs = (
        *build_all_32_classifiers(deconv_res),
        make_supervised_gene_panel_classifier("Supervised_Mini_TMB", ("CXCL9", "CD8A", "GZMA"), include_tmb=True),
    )

    target_sid = c3_test.sample_ids[0]
    row0_expr = c3_test.expression_tpm.filter(pl.col("sample_id") == target_sid)
    peers_expr = c3_test.expression_tpm.filter(pl.col("sample_id") != target_sid).with_columns([
        (pl.col(g) * peer_scale + 7.5).alias(g) for g in all_genes
    ])

    tmb_orig = c3_test.tmb_scores.unwrap()
    row0_tmb = tmb_orig.filter(pl.col("sample_id") == target_sid)
    peers_tmb = tmb_orig.filter(pl.col("sample_id") != target_sid).with_columns(
        (pl.col("tmb_per_mb") * peer_scale + 15.0).alias("tmb_per_mb")
    )

    # Inject inactivating B2M mutations across ALL peers (but NOT target_sid)
    peers_drv = pl.DataFrame({
        "sample_id": list(c3_test.sample_ids[1:]),
        "gene": ["B2M" for _ in c3_test.sample_ids[1:]],
        "variant_classification": ["Frame_Shift_Del" for _ in c3_test.sample_ids[1:]],
        "is_inactivating": [True for _ in c3_test.sample_ids[1:]],
    })

    c3_perturbed_peers = MultiOmicCohort(
        cohort_id=c3_test.cohort_id,
        cancer_type=c3_test.cancer_type,
        sample_ids=c3_test.sample_ids,
        expression_tpm=pl.concat([row0_expr, peers_expr], how="vertical"),
        clinical_annotations=c3_test.clinical_annotations,
        tmb_scores=Some(pl.concat([row0_tmb, peers_tmb], how="vertical")),
        driver_mutations=Some(peers_drv),
        cna_scores=Nothing,
    )

    for clf in all_clfs:
        art = clf.fit((c1, c2)).unwrap()
        p_clean = clf.predict(c3_test, art).unwrap().predictions.filter(pl.col("sample_id") == target_sid)
        p_pert = clf.predict(c3_perturbed_peers, art).unwrap().predictions.filter(pl.col("sample_id") == target_sid)
        for col in ("raw_score", "score", "probability", "binary_call"):
            assert np.allclose(p_clean[col].to_numpy(), p_pert[col].to_numpy(), atol=1e-11), (
                f"Test-peer leakage in {clf.predictor_name} column {col}"
            )


def test_unified_engine_executes_mixed_classifier_list_in_loco_cv_and_holdout() -> None:
    """Verify one mixed classifier list runs identically across LOCO, REPEATED_CV, and HOLDOUT modes."""
    cohorts, deconv_res, _ = _build_synthetic_world()
    c1, c2, c3 = cohorts

    base_32 = build_all_32_classifiers(deconv_res)
    selected = select_classifiers_by_name(
        base_32,
        ["Gene_CD8A", "Messina_CKS", "Composite_Gene_CXCL9_TMB", "Deconvolution_Inference_Our"],
    ).unwrap()
    sup_clf = make_supervised_gene_panel_classifier("Supervised_Davoli_CIS", ("CD247", "CD2", "CD3E", "PRF1"))
    mixed_classifiers = (*selected, sup_clf)

    syn_pools = (
        CombinedPoolSpec(
            pool_id="SynPanCancer-Combined",
            cancer_type="Pan-Cancer",
            member_cohort_ids=("SynMel1", "SynMel2", "SynRcc1"),
        ),
    )
    stratum_cfg = StratumFilterConfig(
        min_samples=10,
        min_class_samples=3,
        selected_strata=Some(("Pre_Standard",)),
    )

    # 1. LOCO Mode
    loco_res = run_multi_stratum_benchmark(
        raw_cohorts=(c1, c2, c3),
        classifiers=mixed_classifiers,
        config=BenchmarkConfig(mode=EvaluationMode.LOCO, n_bootstrap=50, combined_pools=syn_pools),
        stratum_config=stratum_cfg,
    )
    assert isinstance(loco_res, Success)
    loco_suite = loco_res.unwrap()
    assert set(loco_suite.metrics_df["predictor_name"].to_list()) == {c.predictor_name for c in mixed_classifiers}
    assert "SynPanCancer-Combined" in set(loco_suite.metrics_df["cohort_id"].to_list())
    assert isinstance(loco_suite.meta_summary_df, Some)
    assert len(loco_suite.meta_summary_df.unwrap()) == 5

    # 2. REPEATED_CV Mode (including combined pool CV)
    cv_res = run_multi_stratum_benchmark(
        raw_cohorts=(c1, c2, c3),
        classifiers=mixed_classifiers,
        config=BenchmarkConfig(
            mode=EvaluationMode.REPEATED_CV,
            n_bootstrap=50,
            cv_folds=3,
            cv_repeats=2,
            combined_pools=syn_pools,
        ),
        stratum_config=stratum_cfg,
    )
    assert isinstance(cv_res, Success)
    cv_df = cv_res.unwrap().metrics_df
    assert set(cv_df["predictor_name"].to_list()) == {c.predictor_name for c in mixed_classifiers}
    assert "cv_pooled" in set(cv_df["pooling_strategy"].to_list())
    for col in ("roc_auc", "pr_auc", "mcc", "f2_score", "recall", "precision", "accuracy"):
        assert col in cv_df.columns

    # 3. HOLDOUT Mode (fit on c1 + c2, evaluate strictly on c3)
    holdout_res = run_multi_stratum_benchmark(
        raw_cohorts=(c1, c2),
        classifiers=mixed_classifiers,
        config=BenchmarkConfig(mode=EvaluationMode.HOLDOUT, n_bootstrap=50, enable_combined_pools=False),
        stratum_config=stratum_cfg,
        holdout_test_cohorts=Some((c3,)),
    )
    assert isinstance(holdout_res, Success)
    ho_df = holdout_res.unwrap().metrics_df
    assert set(ho_df["cohort_id"].to_list()) == {"SynRcc1"}
    assert set(ho_df["eval_protocol"].to_list()) == {"holdout"}
    assert set(ho_df["predictor_name"].to_list()) == {c.predictor_name for c in mixed_classifiers}
