"""Unit and Hypothesis property-based tests for LOCO reference isolation and random-effects meta-analysis."""

from __future__ import annotations

from typing import Callable
import numpy as np
import polars as pl
from hypothesis import given, settings, strategies as st
from returns.maybe import Nothing, Some
from returns.result import Failure, Result, Success

from tme_response.evaluation.pooling import (
    compute_meta_analytic_auc,
    pool_cohort_stratum_data,
    pool_loco_predictions,
    summarize_cross_cohort_metrics,
)
from tme_response.models.tide import (
    CAF_EXCLUSION_GENES,
    CTL_GENES,
    MDSC_EXCLUSION_GENES,
    TAM_M2_EXCLUSION_GENES,
    compute_tide_score,
)
from tme_response.schemas import MultiOmicCohort, PredictionResult, slice_cohort_to_samples
from tme_response.signatures.compass_baselines import (
    CRISTESCU_GEP_WEIGHTS,
    MESSINA_CKS_GENES,
    WU_MIAS_GENES,
    compute_cristescu_gep_score,
    compute_messina_cks_score,
    compute_wu_mias_score,
)
from tme_response.signatures.gep import compute_gep_score
from tme_response.signatures.ipres import IPRES_CORE_GENES, compute_ipres_score
from tme_response.signatures.scoring import fit_signature_reference
from tme_response.signatures.single_gene import compute_single_gene_score
from tme_response.synergy.dna_rna import compute_dna_rna_composite
from tme_response.synergy.gating import apply_antigen_presentation_gating
from tme_response.types import PredictorCategory
from tme_datasets.genesets.collections import AYERS_T_CELL_INFLAMED_GEP

ALL_TEST_GENES: tuple[str, ...] = tuple(sorted({
    *AYERS_T_CELL_INFLAMED_GEP.genes,
    *IPRES_CORE_GENES,
    *WU_MIAS_GENES,
    *CRISTESCU_GEP_WEIGHTS.keys(),
    "PSMB9",
    *MESSINA_CKS_GENES,
    *CTL_GENES,
    *CAF_EXCLUSION_GENES,
    *MDSC_EXCLUSION_GENES,
    *TAM_M2_EXCLUSION_GENES,
    "CXCL9",
    "CXCL10",
}))


def _make_synthetic_cohort(
    cohort_id: str,
    sample_ids: tuple[str, ...],
    rng_seed: int,
    scale: float = 10.0,
) -> MultiOmicCohort:
    rng = np.random.default_rng(rng_seed)
    n = len(sample_ids)
    expr_cols: dict[str, list[object]] = {"sample_id": list(sample_ids)}
    for g in ALL_TEST_GENES:
        expr_cols[g] = rng.uniform(0.1, scale, size=n).tolist()

    clin_df = pl.DataFrame({
        "sample_id": list(sample_ids),
        "response_binary": [float(i % 2) for i in range(n)],
        "response_recist": ["PR" if i % 2 == 1 else "PD" for i in range(n)],
        "biopsy_timepoint": ["Pre" for _ in range(n)],
    })
    tmb_df = pl.DataFrame({
        "sample_id": list(sample_ids),
        "tmb_per_mb": rng.uniform(0.5, 25.0, size=n).tolist(),
    })
    drv_df = pl.DataFrame({
        "sample_id": [sample_ids[0]],
        "gene": ["B2M"],
        "variant_classification": ["Frame_Shift_Del"],
        "is_inactivating": [True],
    })
    return MultiOmicCohort(
        cohort_id=cohort_id,
        cancer_type="Melanoma",
        sample_ids=sample_ids,
        expression_tpm=pl.DataFrame(expr_cols),
        clinical_annotations=clin_df,
        tmb_scores=Some(tmb_df),
        driver_mutations=Some(drv_df),
        cna_scores=Nothing,
    )


@settings(max_examples=15, deadline=None)
@given(on_treatment_multiplier=st.floats(min_value=0.01, max_value=5000.0, allow_nan=False, allow_infinity=False))
def test_stratum_slicing_eliminates_on_treatment_leakage(on_treatment_multiplier: float) -> None:
    """Property: Arbitrary On-Treatment rows have zero effect on Pre_Standard scores after slice_cohort_to_samples."""
    pre_ids = ("P1", "P2", "P3", "P4", "P5", "P6")
    clean_pre = _make_synthetic_cohort("CleanPre", pre_ids, rng_seed=11, scale=20.0)

    on_ids = ("O1", "O2", "O3")
    noisy_on = _make_synthetic_cohort("NoisyOn", on_ids, rng_seed=99, scale=20.0 * on_treatment_multiplier)

    combined_expr = pl.concat([clean_pre.expression_tpm, noisy_on.expression_tpm], how="vertical")
    combined_clin = pl.concat([
        clean_pre.clinical_annotations,
        noisy_on.clinical_annotations.with_columns(pl.lit("On-Treatment").alias("biopsy_timepoint")),
    ], how="vertical")
    combined_tmb = pl.concat([clean_pre.tmb_scores.unwrap(), noisy_on.tmb_scores.unwrap()], how="vertical")
    combined_drv = pl.concat([clean_pre.driver_mutations.unwrap(), noisy_on.driver_mutations.unwrap()], how="vertical")

    mixed_cohort = MultiOmicCohort(
        cohort_id="CleanPre",
        cancer_type="Melanoma",
        sample_ids=pre_ids + on_ids,
        expression_tpm=combined_expr,
        clinical_annotations=combined_clin,
        tmb_scores=Some(combined_tmb),
        driver_mutations=Some(combined_drv),
        cna_scores=Nothing,
    )

    sliced_pre = slice_cohort_to_samples(mixed_cohort, pre_ids)

    for scorer in (
        compute_gep_score,
        compute_messina_cks_score,
        compute_tide_score,
        compute_wu_mias_score,
        compute_cristescu_gep_score,
    ):
        clean_scores = scorer(clean_pre).unwrap().predictions["score"].to_numpy()
        sliced_scores = scorer(sliced_pre).unwrap().predictions["score"].to_numpy()
        assert np.allclose(clean_scores, sliced_scores, atol=1e-12)

    # Also verify pool_cohort_stratum_data filters out On-Treatment rows before standardizing
    unfiltered_pred = PredictionResult(
        predictor_name="MockScore",
        category=PredictorCategory.SIGNATURE,
        predictions=pl.DataFrame({
            "sample_id": list(pre_ids + on_ids),
            "score": [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 1000.0 * on_treatment_multiplier, -500.0, 999.0],
        }),
    )
    clean_pred = PredictionResult(
        predictor_name="MockScore",
        category=PredictorCategory.SIGNATURE,
        predictions=pl.DataFrame({
            "sample_id": list(pre_ids),
            "score": [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
        }),
    )
    other_cohort = _make_synthetic_cohort("Other", ("Q1", "Q2", "Q3", "Q4"), rng_seed=7)
    other_pred = PredictionResult(
        predictor_name="MockScore",
        category=PredictorCategory.SIGNATURE,
        predictions=pl.DataFrame({"sample_id": ["Q1", "Q2", "Q3", "Q4"], "score": [2.0, 4.0, 6.0, 8.0]}),
    )

    _, pooled_from_mixed = pool_cohort_stratum_data(
        [("CleanPre", clean_pre.clinical_annotations, [unfiltered_pred]), ("Other", other_cohort.clinical_annotations, [other_pred])],
        group_id="Pool",
        cancer_type="Melanoma",
        standardize=True,
    ).unwrap()
    _, pooled_from_clean = pool_cohort_stratum_data(
        [("CleanPre", clean_pre.clinical_annotations, [clean_pred]), ("Other", other_cohort.clinical_annotations, [other_pred])],
        group_id="Pool",
        cancer_type="Melanoma",
        standardize=True,
    ).unwrap()
    assert np.allclose(
        pooled_from_mixed[0].predictions["score"].to_numpy(),
        pooled_from_clean[0].predictions["score"].to_numpy(),
        atol=1e-12,
    )


@settings(max_examples=15, deadline=None)
@given(peer_perturbation=st.floats(min_value=0.05, max_value=200.0, allow_nan=False, allow_infinity=False))
def test_loco_signature_projection_has_zero_test_cohort_peer_leakage(peer_perturbation: float) -> None:
    """Property: With a fitted LOCO reference, patient T1's score is invariant to other test-cohort patients."""
    train_a = _make_synthetic_cohort("TrainA", tuple(f"A{i}" for i in range(8)), rng_seed=101, scale=30.0)
    train_b = _make_synthetic_cohort("TrainB", tuple(f"B{i}" for i in range(8)), rng_seed=202, scale=45.0)
    ref_res = fit_signature_reference([train_a, train_b])
    assert isinstance(ref_res, Success)
    ref = Some(ref_res.unwrap())

    held_out_base = _make_synthetic_cohort("HeldOut", ("T1", "T2", "T3", "T4", "T5"), rng_seed=303, scale=25.0)

    # Perturb peers T2..T5 arbitrarily while keeping T1 untouched
    expr_base = held_out_base.expression_tpm
    t1_row = expr_base.filter(pl.col("sample_id") == "T1")
    peers_rows = expr_base.filter(pl.col("sample_id") != "T1").with_columns([
        (pl.col(g) * peer_perturbation + 3.0).alias(g) for g in ALL_TEST_GENES
    ])
    tmb_base = held_out_base.tmb_scores.unwrap()
    tmb_perturbed = pl.concat([
        tmb_base.filter(pl.col("sample_id") == "T1"),
        tmb_base.filter(pl.col("sample_id") != "T1").with_columns((pl.col("tmb_per_mb") * peer_perturbation).alias("tmb_per_mb")),
    ], how="vertical")

    held_out_perturbed = MultiOmicCohort(
        cohort_id="HeldOut",
        cancer_type="Melanoma",
        sample_ids=held_out_base.sample_ids,
        expression_tpm=pl.concat([t1_row, peers_rows], how="vertical"),
        clinical_annotations=held_out_base.clinical_annotations,
        tmb_scores=Some(tmb_perturbed),
        driver_mutations=held_out_base.driver_mutations,
        cna_scores=Nothing,
    )

    scorers: tuple[Callable[[MultiOmicCohort], Result[PredictionResult, str]], ...] = (
        lambda c: compute_gep_score(c, reference=ref),
        lambda c: compute_ipres_score(c, invert_for_response=True, reference=ref),
        lambda c: compute_wu_mias_score(c, reference=ref),
        lambda c: compute_cristescu_gep_score(c, reference=ref),
        lambda c: compute_messina_cks_score(c, reference=ref),
        lambda c: compute_tide_score(c, invert_for_response=True, reference=ref),
    )
    for fn in scorers:
        s_base = fn(held_out_base).unwrap().predictions.filter(pl.col("sample_id") == "T1")["score"][0]
        s_pert = fn(held_out_perturbed).unwrap().predictions.filter(pl.col("sample_id") == "T1")["score"][0]
        assert np.isclose(s_base, s_pert, atol=1e-12)

    cxcl9_base = compute_single_gene_score(held_out_base, "CXCL9").unwrap()
    cxcl9_pert = compute_single_gene_score(held_out_perturbed, "CXCL9").unwrap()

    comp_b = compute_dna_rna_composite(held_out_base, cxcl9_base, reference=ref).unwrap()
    comp_p = compute_dna_rna_composite(held_out_perturbed, cxcl9_pert, reference=ref).unwrap()
    assert np.isclose(
        comp_b.predictions.filter(pl.col("sample_id") == "T1")["score"][0],
        comp_p.predictions.filter(pl.col("sample_id") == "T1")["score"][0],
        atol=1e-12,
    )

    gated_b = apply_antigen_presentation_gating(held_out_base, cxcl9_base, reference=ref).unwrap()
    gated_p = apply_antigen_presentation_gating(held_out_perturbed, cxcl9_pert, reference=ref).unwrap()
    assert np.isclose(
        gated_b.predictions.filter(pl.col("sample_id") == "T1")["score"][0],
        gated_p.predictions.filter(pl.col("sample_id") == "T1")["score"][0],
        atol=1e-12,
    )


def test_ap_gating_missing_mutations_returns_failure() -> None:
    """Verify apply_antigen_presentation_gating fails explicitly when driver_mutations is Nothing."""
    cohort = _make_synthetic_cohort("NoMut", ("S1", "S2"), rng_seed=5)
    cohort_no_mut = MultiOmicCohort(
        cohort_id=cohort.cohort_id,
        cancer_type=cohort.cancer_type,
        sample_ids=cohort.sample_ids,
        expression_tpm=cohort.expression_tpm,
        clinical_annotations=cohort.clinical_annotations,
        tmb_scores=cohort.tmb_scores,
        driver_mutations=Nothing,
        cna_scores=Nothing,
    )
    base_pred = compute_single_gene_score(cohort_no_mut, "CXCL9").unwrap()
    res = apply_antigen_presentation_gating(cohort_no_mut, base_pred)
    assert isinstance(res, Failure)


def test_summarize_cross_cohort_metrics_excludes_combined_pools_and_computes_dl_ci() -> None:
    """Verify DerSimonian-Laird meta-summary drops redundant *-Combined pools and narrows homogeneous CIs."""
    df = pl.DataFrame({
        "cohort_id": ["Hugo-iAtlas", "Riaz-iAtlas", "Gide-iAtlas", "Melanoma-Combined", "PanCancer-Combined"],
        "cancer_type": ["Melanoma", "Melanoma", "Melanoma", "Melanoma", "Pan-Cancer"],
        "pooling_strategy": ["cohort", "cohort", "cohort", "standardized", "standardized"],
        "predictor_name": ["Gene_CD8A"] * 5,
        "category": ["Signature"] * 5,
        "n_samples": [27, 98, 91, 216, 1015],
        "roc_auc": [0.70, 0.70, 0.70, 0.99, 0.99],
        "roc_auc_ci_lower": [0.60, 0.60, 0.60, 0.98, 0.98],
        "roc_auc_ci_upper": [0.80, 0.80, 0.80, 1.00, 1.00],
        "pr_auc": [0.50, 0.50, 0.50, 0.95, 0.95],
        "pr_auc_ci_lower": [0.40, 0.40, 0.40, 0.90, 0.90],
        "pr_auc_ci_upper": [0.60, 0.60, 0.60, 1.00, 1.00],
        "baseline_prevalence": [0.30, 0.30, 0.30, 0.30, 0.30],
    })
    res = summarize_cross_cohort_metrics(df, method="random_effects")
    assert isinstance(res, Success)
    summary = res.unwrap()
    assert summary.height == 1
    row = summary.to_dicts()[0]
    assert row["n_cohorts"] == 3
    assert row["total_samples"] == 27 + 98 + 91
    assert np.isclose(row["roc_mean"], 0.70, atol=1e-6)
    # Single-study half-width is 0.10; across 3 homogeneous studies, meta half-width must be 0.10 / sqrt(3) ≈ 0.0577
    expected_hw = 0.10 / np.sqrt(3.0)
    assert np.isclose(row["roc_upper"] - row["roc_mean"], expected_hw, atol=1e-3)


def test_pool_loco_predictions_uses_only_other_cohorts() -> None:
    """Verify LOCO pooling standardizes each held-out cohort strictly from training cohorts."""
    c1_clin = pl.DataFrame({"sample_id": ["A1", "A2"], "response_binary": [1.0, 0.0]})
    c2_clin = pl.DataFrame({"sample_id": ["B1", "B2"], "response_binary": [1.0, 0.0]})
    c3_clin = pl.DataFrame({"sample_id": ["C1", "C2"], "response_binary": [1.0, 0.0]})

    p1 = PredictionResult(predictor_name="S", category=PredictorCategory.SIGNATURE, predictions=pl.DataFrame({"sample_id": ["A1", "A2"], "score": [0.0, 2.0]}))
    p2 = PredictionResult(predictor_name="S", category=PredictorCategory.SIGNATURE, predictions=pl.DataFrame({"sample_id": ["B1", "B2"], "score": [0.0, 2.0]}))
    p3 = PredictionResult(predictor_name="S", category=PredictorCategory.SIGNATURE, predictions=pl.DataFrame({"sample_id": ["C1", "C2"], "score": [10.0, 12.0]}))

    _, preds = pool_loco_predictions([("C1", c1_clin, [p1]), ("C2", c2_clin, [p2]), ("C3", c3_clin, [p3])], group_id="Pool").unwrap()
    df_out = preds[0].predictions
    # For C3, training scores (C1 + C2) are [0, 2, 0, 2] -> mean=1.0, std=1.0, so C3 scores [10, 12] -> [9.0, 11.0]
    c3_scores = df_out.filter(pl.col("sample_id").str.starts_with("C3::"))["score"].to_list()
    assert np.allclose(c3_scores, [9.0, 11.0], atol=1e-6)


def test_fast_bootstrap_matches_sklearn_exact() -> None:
    """Verify bucketed fast bootstrap matches sklearn roc_auc_score and auc(rec, prec) to 1e-12."""
    from sklearn.metrics import auc, precision_recall_curve, roc_auc_score
    from tme_response.evaluation.metrics import calculate_discrimination_bootstrap

    rng0 = np.random.default_rng(77)
    y_true = np.array([1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0])
    # Include deliberate ties
    y_score = np.round(rng0.normal(size=len(y_true)), 1)

    fast_res = calculate_discrimination_bootstrap(y_true.tolist(), y_score.tolist(), n_bootstrap=100, seed=42)

    rng_sk = np.random.default_rng(42)
    sk_roc: list[float] = []
    sk_pr: list[float] = []
    for _ in range(100):
        idx = rng_sk.choice(len(y_true), size=len(y_true), replace=True)
        bt, bs = y_true[idx], y_score[idx]
        if len(np.unique(bt)) < 2:
            continue
        sk_roc.append(float(roc_auc_score(bt, bs)))
        pr, rc, _ = precision_recall_curve(bt, bs)
        sk_pr.append(float(auc(rc, pr)))

    assert np.isclose(fast_res["roc_auc_ci_lower"], float(np.percentile(sk_roc, 2.5)), atol=1e-12)
    assert np.isclose(fast_res["roc_auc_ci_upper"], float(np.percentile(sk_roc, 97.5)), atol=1e-12)
    assert np.isclose(fast_res["pr_auc_ci_lower"], float(np.percentile(sk_pr, 2.5)), atol=1e-12)
    assert np.isclose(fast_res["pr_auc_ci_upper"], float(np.percentile(sk_pr, 97.5)), atol=1e-12)
