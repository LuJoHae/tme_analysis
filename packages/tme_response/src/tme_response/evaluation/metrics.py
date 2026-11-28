"""Pure functional evaluation metrics for response prediction."""

from __future__ import annotations

from typing import Sequence
import numpy as np
import numpy.typing as npt
import polars as pl
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success
from sklearn.metrics import auc, brier_score_loss, precision_recall_curve, roc_auc_score  # type: ignore[import-untyped]

from ..schemas import CohortBenchmarkResult, PredictionResult
from ..types import PredictorCategory


def calculate_roc_auc(y_true: Sequence[float], y_score: Sequence[float]) -> float:
    """Calculate ROC-AUC handling degenerate cases gracefully."""
    arr_true = np.asarray(y_true)
    arr_score = np.asarray(y_score)
    # Check if more than one class present
    if len(np.unique(arr_true[~np.isnan(arr_true)])) < 2:
        return 0.5
    try:
        return float(roc_auc_score(arr_true, arr_score))
    except Exception:
        return 0.5


def calculate_discrimination_bootstrap(
    y_true: Sequence[float],
    y_score: Sequence[float],
    n_bootstrap: int = 1000,
    alpha: float = 0.05,
    seed: int = 42,
) -> dict[str, float]:
    """Calculate point-estimates, 95% bootstrap confidence intervals, and p-values for ROC-AUC and PR-AUC.

    Returns dict containing:
        - roc_auc, roc_auc_ci_lower, roc_auc_ci_upper, p_value_vs_half
        - pr_auc, pr_auc_ci_lower, pr_auc_ci_upper, p_value_prauc
        - baseline_prevalence, delta_pr_auc
    """
    arr_true = np.asarray(y_true)
    arr_score = np.asarray(y_score)
    n = len(arr_true)
    n_resp = int(np.sum(arr_true == 1.0))
    prevalence = float(n_resp / n) if n > 0 else 0.5

    point_roc = calculate_roc_auc(y_true, y_score)
    point_pr = calculate_pr_auc(y_true, y_score)
    delta_pr = point_pr - prevalence

    if n_bootstrap <= 0 or len(np.unique(arr_true)) < 2:
        return {
            "roc_auc": point_roc,
            "roc_auc_ci_lower": point_roc,
            "roc_auc_ci_upper": point_roc,
            "p_value_vs_half": 1.0,
            "pr_auc": point_pr,
            "pr_auc_ci_lower": point_pr,
            "pr_auc_ci_upper": point_pr,
            "p_value_prauc": 1.0,
            "baseline_prevalence": prevalence,
            "delta_pr_auc": delta_pr,
        }

    rng = np.random.default_rng(seed)
    order = np.argsort(-arr_score, kind="mergesort")
    s_sorted = arr_score[order]
    y_sorted = (arr_true[order] == 1.0).astype(np.float64)
    is_new = np.empty(n, dtype=bool)
    is_new[0] = True
    if n > 1:
        is_new[1:] = s_sorted[1:] != s_sorted[:-1]
    bucket_id = np.cumsum(is_new) - 1
    m_buckets = int(bucket_id[-1]) + 1

    boot_roc: list[float] = []
    boot_pr: list[float] = []

    for _ in range(n_bootstrap):
        idx = rng.choice(n, size=n, replace=True)
        w = np.bincount(idx, minlength=n).astype(np.float64)[order]
        pos_w = w * y_sorted
        n_pos_b = float(pos_w.sum())
        if n_pos_b == 0.0 or n_pos_b == float(n):
            continue
        n_neg_b = float(n) - n_pos_b

        if m_buckets == n:
            b_pos = pos_w
            b_tot = w
        else:
            b_pos = np.asarray(np.bincount(bucket_id, weights=pos_w, minlength=m_buckets), dtype=np.float64)
            b_tot = np.asarray(np.bincount(bucket_id, weights=w, minlength=m_buckets), dtype=np.float64)

        active = b_tot > 0.0
        b_pos = b_pos[active]
        b_tot = b_tot[active]
        b_neg = b_tot - b_pos

        cum_neg_before = np.cumsum(b_neg) - b_neg
        u_stat = float(np.sum(b_pos * (n_neg_b - cum_neg_before - 0.5 * b_neg)))
        r_val = u_stat / (n_pos_b * n_neg_b)

        tps = np.cumsum(b_pos)
        tot_pred = np.cumsum(b_tot)
        last_ind = int(np.searchsorted(tps, tps[-1]))
        tps_sl = tps[: last_ind + 1]
        tot_sl = tot_pred[: last_ind + 1]
        prec = np.concatenate([np.array([1.0]), tps_sl / tot_sl])
        rec = np.concatenate([np.array([0.0]), tps_sl / n_pos_b])
        p_val = float(np.trapezoid(prec, rec))

        boot_roc.append(r_val)
        boot_pr.append(p_val)

    if not boot_roc or not boot_pr:
        return {
            "roc_auc": point_roc,
            "roc_auc_ci_lower": point_roc,
            "roc_auc_ci_upper": point_roc,
            "p_value_vs_half": 1.0,
            "pr_auc": point_pr,
            "pr_auc_ci_lower": point_pr,
            "pr_auc_ci_upper": point_pr,
            "p_value_prauc": 1.0,
            "baseline_prevalence": prevalence,
            "delta_pr_auc": delta_pr,
        }

    boot_roc_arr = np.asarray(boot_roc)
    boot_pr_arr = np.asarray(boot_pr)

    ci_lower_roc = float(np.percentile(boot_roc_arr, 100.0 * (alpha / 2.0)))
    ci_upper_roc = float(np.percentile(boot_roc_arr, 100.0 * (1.0 - alpha / 2.0)))

    ci_lower_pr = float(np.percentile(boot_pr_arr, 100.0 * (alpha / 2.0)))
    ci_upper_pr = float(np.percentile(boot_pr_arr, 100.0 * (1.0 - alpha / 2.0)))

    # Empirical two-sided p-value against chance (0.5 for ROC)
    p_le_roc = float(np.mean(boot_roc_arr <= 0.5))
    p_ge_roc = float(np.mean(boot_roc_arr >= 0.5))
    p_val_roc = float(min(1.0, 2.0 * min(p_le_roc, p_ge_roc)))

    # Empirical two-sided p-value against baseline prevalence for PR-AUC
    p_le_pr = float(np.mean(boot_pr_arr <= prevalence))
    p_ge_pr = float(np.mean(boot_pr_arr >= prevalence))
    p_val_pr = float(min(1.0, 2.0 * min(p_le_pr, p_ge_pr)))

    return {
        "roc_auc": point_roc,
        "roc_auc_ci_lower": ci_lower_roc,
        "roc_auc_ci_upper": ci_upper_roc,
        "p_value_vs_half": p_val_roc,
        "pr_auc": point_pr,
        "pr_auc_ci_lower": ci_lower_pr,
        "pr_auc_ci_upper": ci_upper_pr,
        "p_value_prauc": p_val_pr,
        "baseline_prevalence": prevalence,
        "delta_pr_auc": delta_pr,
    }


def calculate_roc_auc_bootstrap(
    y_true: Sequence[float],
    y_score: Sequence[float],
    n_bootstrap: int = 1000,
    alpha: float = 0.05,
    seed: int = 42,
) -> tuple[float, float, float, float]:
    """Calculate point-estimate ROC-AUC, 95% bootstrap confidence intervals, and p-value vs 0.5.

    Returns:
        tuple of (point_auc, ci_lower, ci_upper, p_value_vs_half)
    """
    res = calculate_discrimination_bootstrap(
        y_true, y_score, n_bootstrap=n_bootstrap, alpha=alpha, seed=seed
    )
    return (
        res["roc_auc"],
        res["roc_auc_ci_lower"],
        res["roc_auc_ci_upper"],
        res["p_value_vs_half"],
    )


def calculate_pr_auc(y_true: Sequence[float], y_score: Sequence[float]) -> float:
    """Calculate Precision-Recall AUC (Average Precision)."""
    arr_true = np.asarray(y_true)
    arr_score = np.asarray(y_score)
    if len(np.unique(arr_true[~np.isnan(arr_true)])) < 2:
        return 0.0
    try:
        prec, rec, _ = precision_recall_curve(arr_true, arr_score)
        return float(auc(rec, prec))
    except Exception:
        return 0.0


def calculate_brier_score(
    y_true: Sequence[float],
    y_score: Sequence[float],
    y_prob: Maybe[Sequence[float]] = Nothing,
) -> float:
    """Calculate Brier score from precalibrated out-of-sample probabilities when provided."""
    arr_true = np.asarray(y_true, dtype=np.float64)
    match y_prob:
        case Some(probs):
            prob_est = np.clip(np.asarray(probs, dtype=np.float64), 0.0, 1.0)
        case _:
            arr_score = np.asarray(y_score, dtype=np.float64)
            min_v, max_v = float(np.min(arr_score)), float(np.max(arr_score))
            prob_est = (
                (arr_score - min_v) / (max_v - min_v)
                if max_v > min_v
                else np.full_like(arr_score, 0.5)
            )
    return float(brier_score_loss(arr_true, prob_est))


def fit_binary_threshold(
    y_train: Sequence[float],
    s_train: Sequence[float],
) -> tuple[float, float, float]:
    """Fit a zero-leakage standardized binary cutoff (mu_tr, sd_tr, tau_z) on training data only.

    Combines 1D class-balanced logistic calibration with a training-split Youden-J grid search
    along canonical positive responder polarity, bounded to [-0.75, +0.75] in training z-space
    so noisy small training splits never flip biological sign or collapse to trivial all-0/all-1 calls.
    """
    y_arr = np.asarray(y_train, dtype=np.float64)
    s_arr = np.asarray(s_train, dtype=np.float64)
    finite = np.isfinite(y_arr) & np.isfinite(s_arr)
    y_f = (y_arr[finite] == 1.0).astype(np.int32)
    s_f = s_arr[finite]

    if len(s_f) == 0:
        return (0.0, 1.0, 0.0)

    mu_tr = float(np.mean(s_f))
    sd_raw = float(np.std(s_f))
    sd_tr = sd_raw if sd_raw > 1e-8 else 1.0
    z_tr = (s_f - mu_tr) / sd_tr

    pos_mask = y_f == 1
    neg_mask = y_f == 0
    n_pos = int(np.sum(pos_mask))
    n_neg = int(np.sum(neg_mask))
    if n_pos < 1 or n_neg < 1 or sd_raw <= 1e-8:
        return (mu_tr, sd_tr, 0.0)

    # 1. Training-split Youden-J grid search along canonical positive polarity
    grid = np.linspace(-0.75, 0.75, 61)
    z_pos = z_tr[pos_mask][:, None]
    z_neg = z_tr[neg_mask][:, None]
    tpr_grid = np.mean(z_pos >= grid[None, :], axis=0)
    fpr_grid = np.mean(z_neg >= grid[None, :], axis=0)
    j_grid = tpr_grid - fpr_grid
    best_j = float(np.max(j_grid))
    best_candidates = grid[np.isclose(j_grid, best_j, atol=1e-9)]
    # Break ties closest to 0.0
    tau_youden = float(best_candidates[int(np.argmin(np.abs(best_candidates)))])

    # 2. Exact 1D L2-regularized class-balanced logistic decision boundary via 2x2 Newton-Raphson
    w_pos = float(len(y_f)) / (2.0 * float(n_pos))
    w_neg = float(len(y_f)) / (2.0 * float(n_neg))
    w_vec = np.where(pos_mask, w_pos, w_neg)
    y_flt = y_f.astype(np.float64)
    b0 = 0.0
    b1 = 0.0
    for _ in range(12):
        eta = np.clip(b0 + b1 * z_tr, -30.0, 30.0)
        prob = 1.0 / (1.0 + np.exp(-eta))
        diff = w_vec * (prob - y_flt)
        hess_w = w_vec * prob * (1.0 - prob)
        g0 = float(np.sum(diff))
        g1 = b1 + float(np.sum(diff * z_tr))
        h00 = float(np.sum(hess_w)) + 1e-9
        h01 = float(np.sum(hess_w * z_tr))
        h11 = 1.0 + float(np.sum(hess_w * z_tr * z_tr))
        det = h00 * h11 - h01 * h01
        if det <= 1e-12:
            break
        step0 = (h11 * g0 - h01 * g1) / det
        step1 = (-h01 * g0 + h00 * g1) / det
        b0 -= step0
        b1 -= step1
        if abs(step0) + abs(step1) < 1e-9:
            break

    tau_logit = float(np.clip(-b0 / b1, -0.75, 0.75)) if b1 > 0.08 else 0.0

    tau_z = float(np.clip(0.5 * tau_logit + 0.5 * tau_youden, -0.75, 0.75))
    return (mu_tr, sd_tr, tau_z)


def apply_binary_threshold(
    s_eval: Sequence[float],
    threshold_params: tuple[float, float, float],
) -> npt.NDArray[np.int32]:
    """Apply frozen training-split (mu_tr, sd_tr, tau_z) strictly pointwise to evaluation scores."""
    mu_tr, sd_tr, tau_z = threshold_params
    denom = sd_tr if sd_tr > 1e-8 else 1.0
    z_ev = (np.asarray(s_eval, dtype=np.float64) - mu_tr) / denom
    return (z_ev >= tau_z).astype(np.int32)


def _confusion_counts_to_metrics(
    tp: npt.NDArray[np.float64],
    fp: npt.NDArray[np.float64],
    fn: npt.NDArray[np.float64],
    tn: npt.NDArray[np.float64],
) -> tuple[
    npt.NDArray[np.float64],
    npt.NDArray[np.float64],
    npt.NDArray[np.float64],
    npt.NDArray[np.float64],
    npt.NDArray[np.float64],
]:
    """Pure vectorized conversion of (TP, FP, FN, TN) arrays into (Accuracy, Precision, Recall, F2, MCC)."""
    tot = np.maximum(tp + fp + fn + tn, 1.0)
    acc = (tp + tn) / tot
    prec = np.where((tp + fp) > 0.0, tp / np.maximum(tp + fp, 1.0), 0.0)
    rec = np.where((tp + fn) > 0.0, tp / np.maximum(tp + fn, 1.0), 0.0)
    f2_denom = 5.0 * tp + 4.0 * fn + fp
    f2 = np.where(f2_denom > 0.0, (5.0 * tp) / np.maximum(f2_denom, 1.0), 0.0)
    mcc_sq = (tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)
    mcc_denom = np.sqrt(np.maximum(mcc_sq, 0.0))
    mcc = np.where(mcc_denom > 0.0, (tp * tn - fp * fn) / np.maximum(mcc_denom, 1.0), 0.0)
    return acc, prec, rec, f2, mcc


def calculate_classification_bootstrap(
    y_true: Sequence[float],
    y_pred: Sequence[int] | npt.NDArray[np.int32],
    n_bootstrap: int = 1000,
    alpha: float = 0.05,
    seed: int = 42,
) -> dict[str, float]:
    """Vectorized bootstrap for Accuracy, Precision, Recall, F2, and MCC.

    Accepts either a 1D binary call array of shape `(n,)` (LOCO / single split) or a 2D array
    of shape `(n_repeats, n)` (repeated K-fold CV, resampling patients atomically across repeats).
    """
    y_arr = (np.asarray(y_true, dtype=np.float64) == 1.0).astype(np.float64)
    n = len(y_arr)
    prevalence = float(np.mean(y_arr)) if n > 0 else 0.5
    f2_null = (5.0 * prevalence) / (8.0 * prevalence + 1.0)

    pred_raw = np.asarray(y_pred, dtype=np.float64)
    pred_mat = pred_raw[None, :] if pred_raw.ndim == 1 else pred_raw
    n_repeats = pred_mat.shape[0]

    # Confusion indicator matrix per repeat: shape (n_repeats, n, 4) -> [TP, FP, FN, TN]
    y_row = y_arr[None, :]
    ny_row = 1.0 - y_row
    p_mat = (pred_mat >= 0.5).astype(np.float64)
    np_mat = 1.0 - p_mat

    tp_pt = np.sum(y_row * p_mat, axis=1)
    fp_pt = np.sum(ny_row * p_mat, axis=1)
    fn_pt = np.sum(y_row * np_mat, axis=1)
    tn_pt = np.sum(ny_row * np_mat, axis=1)

    acc_r, prec_r, rec_r, f2_r, mcc_r = _confusion_counts_to_metrics(tp_pt, fp_pt, fn_pt, tn_pt)
    pt_acc = float(np.mean(acc_r))
    pt_prec = float(np.mean(prec_r))
    pt_rec = float(np.mean(rec_r))
    pt_f2 = float(np.mean(f2_r))
    pt_mcc = float(np.mean(mcc_r))

    if n_bootstrap <= 0 or n == 0 or len(np.unique(y_arr)) < 2:
        return {
            "accuracy": pt_acc,
            "accuracy_ci_lower": pt_acc,
            "accuracy_ci_upper": pt_acc,
            "p_value_accuracy": 1.0,
            "precision": pt_prec,
            "precision_ci_lower": pt_prec,
            "precision_ci_upper": pt_prec,
            "delta_precision": pt_prec - prevalence,
            "p_value_precision": 1.0,
            "recall": pt_rec,
            "recall_ci_lower": pt_rec,
            "recall_ci_upper": pt_rec,
            "p_value_recall": 1.0,
            "f2_score": pt_f2,
            "f2_ci_lower": pt_f2,
            "f2_ci_upper": pt_f2,
            "f2_baseline": f2_null,
            "delta_f2_score": pt_f2 - f2_null,
            "p_value_f2": 1.0,
            "mcc": pt_mcc,
            "mcc_ci_lower": pt_mcc,
            "mcc_ci_upper": pt_mcc,
            "p_value_mcc": 1.0,
        }

    rng = np.random.default_rng(seed)
    idx_mat = rng.choice(n, size=(n_bootstrap, n), replace=True)
    # Vectorized row-wise bincount via one-hot / scatter_add
    w_mat = np.zeros((n_bootstrap, n), dtype=np.float64)
    rows = np.arange(n_bootstrap)[:, None]
    np.add.at(w_mat, (rows, idx_mat), 1.0)

    pos_counts = w_mat @ y_arr
    valid = (pos_counts > 0.0) & (pos_counts < float(n))
    w_valid = w_mat[valid]
    if w_valid.shape[0] == 0:
        return calculate_classification_bootstrap(y_true, y_pred, n_bootstrap=0)

    b_valid = w_valid.shape[0]
    acc_boot = np.zeros(b_valid, dtype=np.float64)
    prec_boot = np.zeros(b_valid, dtype=np.float64)
    rec_boot = np.zeros(b_valid, dtype=np.float64)
    f2_boot = np.zeros(b_valid, dtype=np.float64)
    mcc_boot = np.zeros(b_valid, dtype=np.float64)

    for r_idx in range(n_repeats):
        c_mat = np.column_stack([
            y_arr * p_mat[r_idx],
            (1.0 - y_arr) * p_mat[r_idx],
            y_arr * np_mat[r_idx],
            (1.0 - y_arr) * np_mat[r_idx],
        ])
        counts = w_valid @ c_mat
        a_b, p_b, r_b, f_b, m_b = _confusion_counts_to_metrics(
            counts[:, 0], counts[:, 1], counts[:, 2], counts[:, 3]
        )
        acc_boot += a_b / float(n_repeats)
        prec_boot += p_b / float(n_repeats)
        rec_boot += r_b / float(n_repeats)
        f2_boot += f_b / float(n_repeats)
        mcc_boot += m_b / float(n_repeats)

    lo_q = 100.0 * (alpha / 2.0)
    hi_q = 100.0 * (1.0 - alpha / 2.0)

    def _ci_and_p(
        boot_arr: npt.NDArray[np.float64],
        null_val: float,
    ) -> tuple[float, float, float]:
        ci_lo = float(np.percentile(boot_arr, lo_q))
        ci_hi = float(np.percentile(boot_arr, hi_q))
        p_le = float(np.mean(boot_arr <= null_val))
        p_ge = float(np.mean(boot_arr >= null_val))
        p_two = float(min(1.0, 2.0 * min(p_le, p_ge)))
        return ci_lo, ci_hi, p_two

    acc_lo, acc_hi, acc_p = _ci_and_p(acc_boot, 0.50)
    prec_lo, prec_hi, prec_p = _ci_and_p(prec_boot, prevalence)
    rec_lo, rec_hi, rec_p = _ci_and_p(rec_boot, 0.50)
    f2_lo, f2_hi, f2_p = _ci_and_p(f2_boot, f2_null)
    mcc_lo, mcc_hi, mcc_p = _ci_and_p(mcc_boot, 0.00)

    return {
        "accuracy": pt_acc,
        "accuracy_ci_lower": acc_lo,
        "accuracy_ci_upper": acc_hi,
        "p_value_accuracy": acc_p,
        "precision": pt_prec,
        "precision_ci_lower": prec_lo,
        "precision_ci_upper": prec_hi,
        "delta_precision": pt_prec - prevalence,
        "p_value_precision": prec_p,
        "recall": pt_rec,
        "recall_ci_lower": rec_lo,
        "recall_ci_upper": rec_hi,
        "p_value_recall": rec_p,
        "f2_score": pt_f2,
        "f2_ci_lower": f2_lo,
        "f2_ci_upper": f2_hi,
        "f2_baseline": f2_null,
        "delta_f2_score": pt_f2 - f2_null,
        "p_value_f2": f2_p,
        "mcc": pt_mcc,
        "mcc_ci_lower": mcc_lo,
        "mcc_ci_upper": mcc_hi,
        "p_value_mcc": mcc_p,
    }


def calculate_repeated_discrimination_bootstrap(
    y_true: Sequence[float],
    oof_scores_matrix: npt.NDArray[np.float64],
    n_bootstrap: int = 1000,
    alpha: float = 0.05,
    seed: int = 42,
) -> dict[str, float]:
    """Exact patient-level cluster bootstrap across R repeated CV score vectors (zero ensemble shift)."""
    arr_true = np.asarray(y_true, dtype=np.float64)
    n = len(arr_true)
    n_resp = int(np.sum(arr_true == 1.0))
    prevalence = float(n_resp / n) if n > 0 else 0.5
    n_repeats = int(oof_scores_matrix.shape[0])

    roc_r = [calculate_roc_auc(arr_true.tolist(), oof_scores_matrix[r].tolist()) for r in range(n_repeats)]
    pr_r = [calculate_pr_auc(arr_true.tolist(), oof_scores_matrix[r].tolist()) for r in range(n_repeats)]
    point_roc = float(np.mean(roc_r))
    point_pr = float(np.mean(pr_r))
    delta_pr = point_pr - prevalence

    if n_bootstrap <= 0 or n == 0 or len(np.unique(arr_true)) < 2:
        return {
            "roc_auc": point_roc,
            "roc_auc_ci_lower": point_roc,
            "roc_auc_ci_upper": point_roc,
            "p_value_vs_half": 1.0,
            "pr_auc": point_pr,
            "pr_auc_ci_lower": point_pr,
            "pr_auc_ci_upper": point_pr,
            "p_value_prauc": 1.0,
            "baseline_prevalence": prevalence,
            "delta_pr_auc": delta_pr,
        }

    repeat_Indexing: list[tuple[npt.NDArray[np.intp], npt.NDArray[np.float64], npt.NDArray[np.intp], int]] = []
    for r in range(n_repeats):
        s_r = np.asarray(oof_scores_matrix[r], dtype=np.float64)
        order_r = np.argsort(-s_r, kind="mergesort")
        s_sorted = s_r[order_r]
        y_sorted = (arr_true[order_r] == 1.0).astype(np.float64)
        is_new = np.empty(n, dtype=bool)
        is_new[0] = True
        if n > 1:
            is_new[1:] = s_sorted[1:] != s_sorted[:-1]
        bucket_id = np.cumsum(is_new) - 1
        m_buckets = int(bucket_id[-1]) + 1
        repeat_Indexing.append((order_r, y_sorted, bucket_id, m_buckets))

    rng = np.random.default_rng(seed)
    boot_roc: list[float] = []
    boot_pr: list[float] = []

    for _ in range(n_bootstrap):
        idx = rng.choice(n, size=n, replace=True)
        w_raw = np.bincount(idx, minlength=n).astype(np.float64)
        n_pos_check = float(np.sum(w_raw * (arr_true == 1.0)))
        if n_pos_check == 0.0 or n_pos_check == float(n):
            continue

        r_sum = 0.0
        p_sum = 0.0
        for order_r, y_sorted, bucket_id, m_buckets in repeat_Indexing:
            w = w_raw[order_r]
            pos_w = w * y_sorted
            n_pos_b = float(pos_w.sum())
            n_neg_b = float(n) - n_pos_b

            if m_buckets == n:
                b_pos = pos_w
                b_tot = w
            else:
                b_pos = np.asarray(np.bincount(bucket_id, weights=pos_w, minlength=m_buckets), dtype=np.float64)
                b_tot = np.asarray(np.bincount(bucket_id, weights=w, minlength=m_buckets), dtype=np.float64)

            active = b_tot > 0.0
            b_pos_a = b_pos[active]
            b_tot_a = b_tot[active]
            b_neg_a = b_tot_a - b_pos_a

            cum_neg_before = np.cumsum(b_neg_a) - b_neg_a
            u_stat = float(np.sum(b_pos_a * (n_neg_b - cum_neg_before - 0.5 * b_neg_a)))
            r_sum += u_stat / (n_pos_b * n_neg_b)

            tps = np.cumsum(b_pos_a)
            tot_pred = np.cumsum(b_tot_a)
            last_ind = int(np.searchsorted(tps, tps[-1]))
            tps_sl = tps[: last_ind + 1]
            tot_sl = tot_pred[: last_ind + 1]
            prec = np.concatenate([np.array([1.0]), tps_sl / tot_sl])
            rec = np.concatenate([np.array([0.0]), tps_sl / n_pos_b])
            p_sum += float(np.trapezoid(prec, rec))

        boot_roc.append(r_sum / float(n_repeats))
        boot_pr.append(p_sum / float(n_repeats))

    if not boot_roc or not boot_pr:
        return calculate_repeated_discrimination_bootstrap(y_true, oof_scores_matrix, n_bootstrap=0)

    boot_roc_arr = np.asarray(boot_roc, dtype=np.float64)
    boot_pr_arr = np.asarray(boot_pr, dtype=np.float64)

    ci_lower_roc = float(np.percentile(boot_roc_arr, 100.0 * (alpha / 2.0)))
    ci_upper_roc = float(np.percentile(boot_roc_arr, 100.0 * (1.0 - alpha / 2.0)))
    ci_lower_pr = float(np.percentile(boot_pr_arr, 100.0 * (alpha / 2.0)))
    ci_upper_pr = float(np.percentile(boot_pr_arr, 100.0 * (1.0 - alpha / 2.0)))

    p_le_roc = float(np.mean(boot_roc_arr <= 0.5))
    p_ge_roc = float(np.mean(boot_roc_arr >= 0.5))
    p_val_roc = float(min(1.0, 2.0 * min(p_le_roc, p_ge_roc)))

    p_le_pr = float(np.mean(boot_pr_arr <= prevalence))
    p_ge_pr = float(np.mean(boot_pr_arr >= prevalence))
    p_val_pr = float(min(1.0, 2.0 * min(p_le_pr, p_ge_pr)))

    return {
        "roc_auc": point_roc,
        "roc_auc_ci_lower": ci_lower_roc,
        "roc_auc_ci_upper": ci_upper_roc,
        "p_value_vs_half": p_val_roc,
        "pr_auc": point_pr,
        "pr_auc_ci_lower": ci_lower_pr,
        "pr_auc_ci_upper": ci_upper_pr,
        "p_value_prauc": p_val_pr,
        "baseline_prevalence": prevalence,
        "delta_pr_auc": delta_pr,
    }


def evaluate_repeated_cv_predictions(
    predictor_name: str,
    category: PredictorCategory,
    y_true: Sequence[float],
    oof_scores_matrix: npt.NDArray[np.float64],
    oof_calls_matrix: npt.NDArray[np.int32],
    cohort_id: str,
    cancer_type: str,
    time_stratum: str = "Pre",
    response_stratum: str = "Standard",
    pooling_strategy: str = "cohort",
    eval_protocol: str = "cv",
    n_bootstrap: int = 1000,
    seed: int = 42,
    oof_probs_matrix: Maybe[npt.NDArray[np.float64]] = Nothing,
) -> Result[CohortBenchmarkResult, str]:
    """Evaluate R x K repeated out-of-fold score, probability, and binary-call matrices across all 7 metrics."""
    try:
        y_arr = np.asarray(y_true, dtype=np.float64)
        if len(y_arr) == 0 or oof_scores_matrix.shape[1] != len(y_arr):
            return Failure(f"Invalid CV array shape for {predictor_name} on {cohort_id}.")

        n_total = len(y_arr)
        n_resp = int(np.sum(y_arr == 1.0))
        y_list = y_arr.tolist()
        n_repeats = int(oof_scores_matrix.shape[0])

        match oof_probs_matrix:
            case Some(probs_mat) if probs_mat.shape == oof_scores_matrix.shape:
                brier_r = [
                    calculate_brier_score(
                        y_list,
                        oof_scores_matrix[r].tolist(),
                        y_prob=Some(probs_mat[r].tolist()),
                    )
                    for r in range(n_repeats)
                ]
            case _:
                brier_r = [
                    calculate_brier_score(y_list, oof_scores_matrix[r].tolist())
                    for r in range(n_repeats)
                ]
        pt_brier = float(np.mean(brier_r))

        disc_boot = calculate_repeated_discrimination_bootstrap(
            y_list, oof_scores_matrix, n_bootstrap=n_bootstrap, seed=seed
        )
        pt_roc = disc_boot["roc_auc"]
        pt_pr = disc_boot["pr_auc"]
        prevalence = disc_boot["baseline_prevalence"]

        cls_boot = calculate_classification_bootstrap(
            y_list, oof_calls_matrix, n_bootstrap=n_bootstrap, seed=seed
        )

        return Success(
            CohortBenchmarkResult(
                cohort_id=cohort_id,
                cancer_type=cancer_type,
                predictor_name=predictor_name,
                category=category,
                n_samples=n_total,
                n_responders=n_resp,
                n_non_responders=n_total - n_resp,
                time_stratum=time_stratum,
                response_stratum=response_stratum,
                roc_auc=pt_roc,
                roc_auc_ci_lower=float(np.clip(disc_boot["roc_auc_ci_lower"], 0.0, 1.0)),
                roc_auc_ci_upper=float(np.clip(disc_boot["roc_auc_ci_upper"], 0.0, 1.0)),
                p_value_vs_half=disc_boot["p_value_vs_half"],
                pr_auc=pt_pr,
                pr_auc_ci_lower=float(np.clip(disc_boot["pr_auc_ci_lower"], 0.0, 1.0)),
                pr_auc_ci_upper=float(np.clip(disc_boot["pr_auc_ci_upper"], 0.0, 1.0)),
                baseline_prevalence=prevalence,
                delta_pr_auc=disc_boot["delta_pr_auc"],
                p_value_prauc=disc_boot["p_value_prauc"],
                accuracy=cls_boot["accuracy"],
                accuracy_ci_lower=cls_boot["accuracy_ci_lower"],
                accuracy_ci_upper=cls_boot["accuracy_ci_upper"],
                p_value_accuracy=cls_boot["p_value_accuracy"],
                precision=cls_boot["precision"],
                precision_ci_lower=cls_boot["precision_ci_lower"],
                precision_ci_upper=cls_boot["precision_ci_upper"],
                delta_precision=cls_boot["delta_precision"],
                p_value_precision=cls_boot["p_value_precision"],
                recall=cls_boot["recall"],
                recall_ci_lower=cls_boot["recall_ci_lower"],
                recall_ci_upper=cls_boot["recall_ci_upper"],
                p_value_recall=cls_boot["p_value_recall"],
                f2_score=cls_boot["f2_score"],
                f2_ci_lower=cls_boot["f2_ci_lower"],
                f2_ci_upper=cls_boot["f2_ci_upper"],
                f2_baseline=cls_boot["f2_baseline"],
                delta_f2_score=cls_boot["delta_f2_score"],
                p_value_f2=cls_boot["p_value_f2"],
                mcc=cls_boot["mcc"],
                mcc_ci_lower=cls_boot["mcc_ci_lower"],
                mcc_ci_upper=cls_boot["mcc_ci_upper"],
                p_value_mcc=cls_boot["p_value_mcc"],
                eval_protocol=eval_protocol,
                pooling_strategy=pooling_strategy,
                brier_score=pt_brier,
            )
        )
    except Exception as exc:
        return Failure(f"Repeated CV evaluation failed for {predictor_name} on {cohort_id}: {exc}")


def evaluate_prediction(
    prediction: PredictionResult,
    clinical_df: pl.DataFrame,
    cohort_id: str,
    cancer_type: str,
    time_stratum: str = "Pre",
    response_stratum: str = "Standard",
    pooling_strategy: str = "cohort",
    n_bootstrap: int = 1000,
    eval_protocol: str = "loco",
) -> Result[CohortBenchmarkResult, str]:
    """Join predictions with clinical binary response and calculate discrimination + classification metrics."""
    try:
        joined = prediction.predictions.join(
            clinical_df.select([pl.col("sample_id"), pl.col("response_binary")]),
            on="sample_id",
            how="inner",
        ).filter(pl.col("response_binary").is_finite() & pl.col("score").is_finite())

        if joined.is_empty():
            return Failure(f"No valid annotated samples to evaluate {prediction.predictor_name} on {cohort_id}.")

        y_true = joined["response_binary"].to_list()
        y_score = joined["score"].to_list()

        if "binary_call" in joined.columns:
            y_calls = joined["binary_call"].fill_null(0).cast(pl.Int32).to_numpy()
        elif "probability" in joined.columns:
            p_np = np.asarray(joined["probability"].fill_null(0.5).to_list(), dtype=np.float64)
            y_calls = (p_np >= 0.5).astype(np.int32)
        else:
            s_np = np.asarray(y_score, dtype=np.float64)
            y_calls = (s_np >= 0.0).astype(np.int32)

        n_resp = int(sum(y_true))
        n_total = len(y_true)

        disc_res = calculate_discrimination_bootstrap(
            y_true, y_score, n_bootstrap=n_bootstrap
        )
        cls_res = calculate_classification_bootstrap(
            y_true, y_calls, n_bootstrap=n_bootstrap
        )
        prob_maybe: Maybe[Sequence[float]] = (
            Some(joined["probability"].fill_null(0.5).cast(pl.Float64).to_list())
            if "probability" in joined.columns
            else Nothing
        )
        brier = calculate_brier_score(y_true, y_score, y_prob=prob_maybe)

        return Success(
            CohortBenchmarkResult(
                cohort_id=cohort_id,
                cancer_type=cancer_type,
                predictor_name=prediction.predictor_name,
                category=prediction.category,
                n_samples=n_total,
                n_responders=n_resp,
                n_non_responders=n_total - n_resp,
                time_stratum=time_stratum,
                response_stratum=response_stratum,
                roc_auc=disc_res["roc_auc"],
                roc_auc_ci_lower=disc_res["roc_auc_ci_lower"],
                roc_auc_ci_upper=disc_res["roc_auc_ci_upper"],
                p_value_vs_half=disc_res["p_value_vs_half"],
                pr_auc=disc_res["pr_auc"],
                pr_auc_ci_lower=disc_res["pr_auc_ci_lower"],
                pr_auc_ci_upper=disc_res["pr_auc_ci_upper"],
                baseline_prevalence=disc_res["baseline_prevalence"],
                delta_pr_auc=disc_res["delta_pr_auc"],
                p_value_prauc=disc_res["p_value_prauc"],
                accuracy=cls_res["accuracy"],
                accuracy_ci_lower=cls_res["accuracy_ci_lower"],
                accuracy_ci_upper=cls_res["accuracy_ci_upper"],
                p_value_accuracy=cls_res["p_value_accuracy"],
                precision=cls_res["precision"],
                precision_ci_lower=cls_res["precision_ci_lower"],
                precision_ci_upper=cls_res["precision_ci_upper"],
                delta_precision=cls_res["delta_precision"],
                p_value_precision=cls_res["p_value_precision"],
                recall=cls_res["recall"],
                recall_ci_lower=cls_res["recall_ci_lower"],
                recall_ci_upper=cls_res["recall_ci_upper"],
                p_value_recall=cls_res["p_value_recall"],
                f2_score=cls_res["f2_score"],
                f2_ci_lower=cls_res["f2_ci_lower"],
                f2_ci_upper=cls_res["f2_ci_upper"],
                f2_baseline=cls_res["f2_baseline"],
                delta_f2_score=cls_res["delta_f2_score"],
                p_value_f2=cls_res["p_value_f2"],
                mcc=cls_res["mcc"],
                mcc_ci_lower=cls_res["mcc_ci_lower"],
                mcc_ci_upper=cls_res["mcc_ci_upper"],
                p_value_mcc=cls_res["p_value_mcc"],
                eval_protocol=eval_protocol,
                pooling_strategy=pooling_strategy,
                brier_score=brier,
            )
        )
    except Exception as exc:
        return Failure(f"Evaluation failed for {prediction.predictor_name} on {cohort_id}: {exc}")
