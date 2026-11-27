"""Property-based and unit tests for 7-metric classification evaluation, zero-leakage thresholding, and multi-metric visualizations."""

from __future__ import annotations

import json
import numpy as np
import polars as pl
from hypothesis import given, settings, strategies as st
from returns.result import Success
from sklearn.metrics import (
    accuracy_score,
    fbeta_score,
    matthews_corrcoef,
    precision_score,
    recall_score,
)

from tme_response import (
    PredictorCategory,
    apply_binary_threshold,
    calculate_classification_bootstrap,
    create_auc_heatmap,
    create_multi_metric_summary_forest_plot,
    evaluate_repeated_cv_predictions,
    fit_binary_threshold,
    summarize_cross_cohort_metrics,
)


@settings(max_examples=40, deadline=None)
@given(
    y_true=st.lists(st.sampled_from([0.0, 1.0]), min_size=14, max_size=60),
    y_pred=st.lists(st.sampled_from([0, 1]), min_size=14, max_size=60),
)
def test_classification_bootstrap_point_estimates_match_sklearn_exact(
    y_true: list[float],
    y_pred: list[int],
) -> None:
    """Vectorized confusion-matrix metrics must match scikit-learn to machine precision (< 1e-12)."""
    n = min(len(y_true), len(y_pred))
    yt = y_true[:n]
    yp = y_pred[:n]
    if len(set(yt)) < 2:
        return

    res = calculate_classification_bootstrap(yt, yp, n_bootstrap=50, seed=7)
    yt_int = [int(v) for v in yt]

    assert abs(res["accuracy"] - float(accuracy_score(yt_int, yp))) < 1e-12
    assert abs(res["precision"] - float(precision_score(yt_int, yp, zero_division=0.0))) < 1e-12
    assert abs(res["recall"] - float(recall_score(yt_int, yp, zero_division=0.0))) < 1e-12
    assert abs(res["f2_score"] - float(fbeta_score(yt_int, yp, beta=2.0, zero_division=0.0))) < 1e-12
    assert abs(res["mcc"] - float(matthews_corrcoef(yt_int, yp))) < 1e-12


def test_fit_and_apply_binary_threshold_zero_test_leakage() -> None:
    """Held-out binary calls must be strictly pointwise and invariant to peer test samples."""
    rng = np.random.default_rng(123)
    y_tr = np.array([0.0] * 30 + [1.0] * 20)
    s_tr = np.concatenate([rng.normal(-0.6, 1.0, 30), rng.normal(0.7, 1.0, 20)])

    params = fit_binary_threshold(y_tr.tolist(), s_tr.tolist())
    s_te_a = [0.25, -0.80, 1.40, 0.05]
    s_te_b = [0.25, 999.0, -999.0, 50.0]

    calls_a = apply_binary_threshold(s_te_a, params)
    calls_b = apply_binary_threshold(s_te_b, params)
    assert int(calls_a[0]) == int(calls_b[0])


def test_repeated_cv_and_seven_metric_visualizations() -> None:
    """Verify repeated CV evaluation, negative MCC meta-analysis bounds, 7-metric heatmaps, and 7-panel forest."""
    rng = np.random.default_rng(42)
    records: list[dict[str, object]] = []
    for cid, ctype, n_s in [("Gide-iAtlas", "Melanoma", 40), ("Rosenberg-iAtlas", "Urothelial Bladder", 50)]:
        y = np.array([1.0] * (n_s // 3) + [0.0] * (n_s - n_s // 3))
        for pname, shift in [("Gene_CD8A", 0.8), ("Jiang_TAMs_Inverted", -0.3)]:
            scores_mat = np.vstack([
                y * shift + rng.normal(0.0, 1.0, n_s) for _ in range(5)
            ])
            calls_mat = (scores_mat >= 0.1).astype(np.int32)
            ev = evaluate_repeated_cv_predictions(
                predictor_name=pname,
                category=PredictorCategory.SIGNATURE,
                y_true=y.tolist(),
                oof_scores_matrix=scores_mat,
                oof_calls_matrix=calls_mat,
                cohort_id=cid,
                cancer_type=ctype,
                eval_protocol="cv",
                n_bootstrap=80,
            )
            assert isinstance(ev, Success)
            b = ev.unwrap()
            records.append(b.model_dump() | {"category": b.category.value})

    df = pl.DataFrame(records)
    meta_res = summarize_cross_cohort_metrics(df, method="random_effects")
    assert isinstance(meta_res, Success)
    meta_df = meta_res.unwrap()
    # Negative MCC lower CI must not be clipped to 0.0
    assert float(meta_df["mcc_lower"].min()) < 0.0

    # All 7 heatmaps must build cleanly
    for m_key in ("roc_auc", "pr_auc", "mcc", "f2_score", "recall", "precision", "accuracy"):
        hm_res = create_auc_heatmap(df, metric=m_key, show_cancer_groups=True)
        assert isinstance(hm_res, Success), f"Heatmap failed for {m_key}: {hm_res}"

    # 7-panel multi-metric forest must build cleanly with 7 panels
    forest_res = create_multi_metric_summary_forest_plot(df)
    assert isinstance(forest_res, Success)
    spec = json.loads(forest_res.unwrap().to_json())
    assert len(spec["hconcat"]) == 7
