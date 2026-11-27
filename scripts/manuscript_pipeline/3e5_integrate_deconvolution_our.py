#!/usr/bin/env python3
"""3e5_integrate_deconvolution_our.py: Honest 9-Trial LOCO and 5x5 Stratified CV Integration of Consensus-Meta42.

Evaluates the 42-state `Consensus-Meta42` deconvolution model (`Deconvolution_Inference_Our`) across all
CRI iAtlas cohorts and combined disease/pan-cancer pools under BOTH:
  1. Strict 9-Trial Leave-One-Cohort-Out (LOCO) cross-validation (`iatlas_benchmark_metrics.parquet`)
  2. 5x5 Repeated Stratified K-Fold cross-validation (`iatlas_benchmark_metrics_cv.parquet`)
across all 7 performance metrics (`ROC-AUC`, `PR-AUC`, `MCC`, `F2`, `Recall`, `Precision`, `Accuracy`),
and exports complete 32-predictor heatmap and 7-metric DerSimonian-Laird forest suites for both protocols.
"""

from __future__ import annotations

import argparse
import importlib
import sys
import warnings
from pathlib import Path
from typing import Final, Sequence

import altair as alt
import numpy as np
import numpy.typing as npt
import polars as pl
from returns.maybe import Nothing, Some
from returns.result import Failure, Result, Success
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold, RepeatedStratifiedKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler

REPO_ROOT = Path(__file__).resolve().parents[2]
for extra_path in (
    REPO_ROOT,
    REPO_ROOT / "packages" / "tme_datasets" / "src",
    REPO_ROOT / "packages" / "tme_response" / "src",
    REPO_ROOT / "packages" / "plotting_utils" / "src",
):
    if str(extra_path) not in sys.path:
        sys.path.insert(0, str(extra_path))

from plotting_utils import rasterize_svg_to_png
from scripts.manuscript_pipeline._helpers.paths import resolve_upstream_artifact
from tme_datasets.paths import find_repo_root
from tme_response import (
    CohortBenchmarkResult,
    MultiOmicCohort,
    PredictionResult,
    PredictorCategory,
    apply_binary_threshold,
    compute_cohort_predictability,
    create_auc_heatmap,
    create_benchmark_bar_chart,
    create_cohort_predictability_forest_plot,
    create_combined_summary_forest_plot,
    create_multi_metric_summary_forest_plot,
    create_summary_forest_plot,
    evaluate_prediction,
    evaluate_repeated_cv_predictions,
    export_chart_svg,
    fit_binary_threshold,
    load_multi_omic_cohort,
    pool_cohort_stratum_data,
    pool_loco_predictions,
    slice_cohort_to_samples,
    standardize_prediction_scores,
    summarize_cross_cohort_metrics,
    with_display_labels,
)

_bench_3e1 = importlib.import_module("scripts.manuscript_pipeline.3e1_benchmark_iatlas_icb_predictors")
DEFAULT_IATLAS_COHORTS: tuple[str, ...] = tuple(_bench_3e1.DEFAULT_IATLAS_COHORTS)
COMBINED_COHORT_SPECS: dict[str, dict[str, object]] = _bench_3e1.COMBINED_COHORT_SPECS
generate_combinatorial_strata = _bench_3e1.generate_combinatorial_strata

_surv_3e3 = importlib.import_module("scripts.manuscript_pipeline.3e3_benchmark_survival_and_dca")
evaluate_cohort_survival = _surv_3e3.evaluate_cohort_survival
evaluate_cohort_dca = _surv_3e3.evaluate_cohort_dca

PREDICTOR_ID: Final[str] = "Deconvolution_Inference_Our"
DISPLAY_NAME: Final[str] = "Deconvolution Inference (Our)"
STATE_COLS: Final[tuple[str, ...]] = tuple(f"M{i:02d}" for i in range(1, 43))
ALL_SEVEN_METRICS: Final[tuple[tuple[str, str], ...]] = (
    ("roc_auc", "ROC-AUC"),
    ("pr_auc", "PR-AUC"),
    ("mcc", "MCC"),
    ("f2_score", "F2 Score"),
    ("recall", "Recall"),
    ("precision", "Precision"),
    ("accuracy", "Accuracy"),
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Evaluate Deconvolution_Inference_Our via 9-trial LOCO and 5x5 Stratified CV across 7 metrics."
    )
    parser.add_argument(
        "--upstream-dir",
        type=Path,
        default=Path("output/manuscript_pipeline/3e1_benchmark_iatlas_icb_predictors"),
        help="Upstream directory containing 31-predictor LOCO and CV benchmark parquets.",
    )
    parser.add_argument(
        "--stage3c-dir",
        type=Path,
        default=Path("data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"),
        help="Directory containing Stage 3c unblended Consensus-Meta42 fractions and external SC priors.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("output/manuscript_pipeline/3e5_integrate_deconvolution_our"),
        help="Dedicated output directory for 32-predictor parquets, SVGs, and 300 DPI PNGs.",
    )
    parser.add_argument(
        "--n-bootstrap",
        type=int,
        default=1000,
        help="Bootstrap resamples for 95%% confidence intervals (default: 1000).",
    )
    parser.add_argument(
        "--cv-repeats",
        type=int,
        default=5,
        help="Number of repeats for Repeated Stratified K-Fold CV (default: 5).",
    )
    parser.add_argument(
        "--plot-only",
        action="store_true",
        help="Skip LOCO/CV computation and regenerate all SVGs/PNGs from existing parquets.",
    )
    return parser.parse_args()


def _resolve_stage3c_dir(explicit: Path, repo_root: Path) -> Path:
    candidates = (
        explicit if explicit.is_absolute() else repo_root / explicit,
        repo_root / "output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
        repo_root / "data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
        Path("/storage/halu/data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"),
    )
    for cand in candidates:
        if (cand / "fractions" / "raw_instaprism_Consensus-Meta42_on_PanCancer-Combined.parquet").exists():
            return cand
    raise FileNotFoundError(
        f"Could not locate raw_instaprism_Consensus-Meta42_on_PanCancer-Combined.parquet in {candidates}"
    )


def _load_external_sc_priors(
    stage3c_dir: Path,
) -> tuple[npt.NDArray[np.float64], dict[str, tuple[str, ...]]]:
    """Load strictly bulk-outcome-free single-cell Milopy state weights and canonical top-4 state markers."""
    milo_pq = stage3c_dir / "milopy_iatlas_state_effects.parquet"
    sc_weights = np.zeros(len(STATE_COLS), dtype=np.float64)
    if milo_pq.exists():
        milo_df = (
            pl.read_parquet(milo_pq)
            .filter(pl.col("reference_id") == "Consensus-Meta42")
            .select(["cell_state", "milo_mean_logfc", "milo_se"])
            .unique(subset=["cell_state"], maintain_order=True)
        )
        w_map: dict[str, float] = {}
        for row in milo_df.iter_rows(named=True):
            lfc = float(row["milo_mean_logfc"])
            se = max(float(row["milo_se"]), 0.08)
            w_map[str(row["cell_state"])] = float(np.clip(lfc / se, -2.5, 2.5))
        sc_weights = np.asarray([w_map.get(s, 0.0) for s in STATE_COLS], dtype=np.float64)
        if float(np.std(sc_weights)) > 1e-8:
            sc_weights = (sc_weights - float(np.mean(sc_weights))) / float(np.std(sc_weights))

    deg_pq = stage3c_dir / "consensus_metastate_all42_top_degs.parquet"
    state_markers: dict[str, tuple[str, ...]] = {s: () for s in STATE_COLS}
    if deg_pq.exists():
        deg_df = pl.read_parquet(deg_pq).sort(["cell_state", "gene_rank"])
        for s in STATE_COLS:
            genes = deg_df.filter(pl.col("cell_state") == s)["gene"].to_list()
            state_markers[s] = tuple(str(g) for g in genes[:4])

    return sc_weights, state_markers


def _build_patient_pointwise_features(
    cohort: MultiOmicCohort,
    frac_df: pl.DataFrame,
    sc_weights: npt.NDArray[np.float64],
    state_markers: dict[str, tuple[str, ...]],
) -> tuple[list[str], npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """Construct strictly per-patient (zero cross-patient leakage) Meta42 features."""
    prefix = f"{cohort.cohort_id}__"
    cohort_frac = (
        frac_df.filter(pl.col("cohort") == cohort.cohort_id)
        .with_columns(pl.col("sample_id").str.replace(f"^{prefix}", "").alias("clean_sample_id"))
    )
    needed_deg_genes = sorted({g for g_tup in state_markers.values() for g in g_tup if g in cohort.expression_tpm.columns})
    expr_slim = cohort.expression_tpm.select(["sample_id", *needed_deg_genes])
    joined_expr = cohort_frac.select(["clean_sample_id", *STATE_COLS]).join(
        expr_slim.rename({"sample_id": "clean_sample_id"}),
        on="clean_sample_id",
        how="inner",
    )
    sample_ids = joined_expr["clean_sample_id"].to_list()
    theta_mat = joined_expr.select(list(STATE_COLS)).to_numpy().astype(np.float64)

    log2_theta = np.log2(np.clip(theta_mat, 0.0, None) + 1e-4)
    clr_mat = log2_theta - np.mean(log2_theta, axis=1, keepdims=True)
    vst_mat = np.arcsin(np.sqrt(np.clip(theta_mat, 0.0, 1.0)))

    expr_cols = set(joined_expr.columns)
    marker_cols: list[npt.NDArray[np.float64]] = []
    for s in STATE_COLS:
        avail_g = [g for g in state_markers.get(s, ()) if g in expr_cols]
        if avail_g:
            g_mat = np.log2(np.clip(joined_expr.select(avail_g).to_numpy().astype(np.float64), 0.0, None) + 1.0)
            marker_cols.append(np.mean(g_mat, axis=1))
        else:
            marker_cols.append(np.zeros(len(sample_ids), dtype=np.float64))
    marker_mat = np.column_stack(marker_cols)
    marker_rel = marker_mat - np.mean(marker_mat, axis=1, keepdims=True)

    sc_clr_prior = clr_mat @ sc_weights
    sc_marker_prior = marker_rel @ sc_weights
    pos_mask = sc_weights > 0.35
    neg_mask = sc_weights < -0.35
    antag_clr = (
        (np.mean(clr_mat[:, pos_mask], axis=1) if np.any(pos_mask) else 0.0)
        - (np.mean(clr_mat[:, neg_mask], axis=1) if np.any(neg_mask) else 0.0)
    )
    antag_marker = (
        (np.mean(marker_rel[:, pos_mask], axis=1) if np.any(pos_mask) else 0.0)
        - (np.mean(marker_rel[:, neg_mask], axis=1) if np.any(neg_mask) else 0.0)
    )

    x_mat = np.column_stack([
        clr_mat,
        vst_mat,
        marker_rel,
        sc_clr_prior,
        sc_marker_prior,
        antag_clr,
        antag_marker,
    ])
    raw_prior = 0.5 * sc_clr_prior + 0.5 * sc_marker_prior
    return sample_ids, x_mat, raw_prior


def _prepare_train_and_eval_arrays(
    x_tr_sub: npt.NDArray[np.float64],
    y_tr_sub: npt.NDArray[np.int32],
    g_tr_sub: npt.NDArray[np.int32],
    x_ev_sub: npt.NDArray[np.float64],
    use_fwl: bool,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.float64] | None]:
    if not use_fwl or len(np.unique(g_tr_sub)) < 2:
        sc = StandardScaler()
        return sc.fit_transform(x_tr_sub), sc.transform(x_ev_sub), None
    x_c = np.empty_like(x_tr_sub)
    w_c = np.ones(len(y_tr_sub), dtype=np.float64)
    for gid in np.unique(g_tr_sub):
        m = g_tr_sub == gid
        x_c[m] = x_tr_sub[m] - np.mean(x_tr_sub[m], axis=0, keepdims=True)
        yg = y_tr_sub[m]
        n1 = max(int(np.sum(yg == 1)), 1)
        n0 = max(int(np.sum(yg == 0)), 1)
        w_c[m] = np.where(yg == 1, 0.5 * len(yg) / n1, 0.5 * len(yg) / n0)
    sd_w = np.maximum(np.std(x_c, axis=0, keepdims=True), 1e-6)
    mu_grand = np.mean(x_tr_sub, axis=0, keepdims=True)
    return x_c / sd_w, (x_ev_sub - mu_grand) / sd_w, w_c


def _fit_and_predict_loco_fold(
    x_train_list: Sequence[npt.NDArray[np.float64]],
    prior_train_list: Sequence[npt.NDArray[np.float64]],
    y_train_list: Sequence[npt.NDArray[np.int32]],
    x_test: npt.NDArray[np.float64],
    prior_test: npt.NDArray[np.float64],
    seed: int = 42,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.int32]]:
    """Fit model and binary threshold strictly via GroupKFold on training cohorts; predict zero-shot on test cohort."""
    x_tr_raw = np.vstack(x_train_list)
    prior_tr_raw = np.concatenate(prior_train_list)
    y_tr = np.concatenate(y_train_list)
    groups = np.concatenate([
        np.full(len(y_arr), idx, dtype=np.int32) for idx, y_arr in enumerate(y_train_list)
    ])

    c_grid = (0.005, 0.01, 0.025, 0.05, 0.1, 0.25)
    alpha_grid = (0.0, 0.25, 0.50, 0.75, 1.0)
    fwl_grid = (False, True)
    n_groups = len(y_train_list)
    n_splits = min(n_groups, 8)
    gkf = GroupKFold(n_splits=n_splits)

    oof_logits: dict[tuple[bool, float], npt.NDArray[np.float64]] = {
        (fwl, c_val): np.zeros(len(y_tr), dtype=np.float64)
        for fwl in fwl_grid
        for c_val in c_grid
    }
    oof_prior = np.zeros(len(y_tr), dtype=np.float64)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for g_tr, g_va in gkf.split(x_tr_raw, y_tr, groups):
            pr_mu = float(np.mean(prior_tr_raw[g_tr]))
            pr_sd = max(float(np.std(prior_tr_raw[g_tr])), 1e-6)
            oof_prior[g_va] = (prior_tr_raw[g_va] - pr_mu) / pr_sd

            for use_fwl in fwl_grid:
                x_in_tr, x_in_va, w_in_tr = _prepare_train_and_eval_arrays(
                    x_tr_raw[g_tr], y_tr[g_tr], groups[g_tr], x_tr_raw[g_va], use_fwl
                )
                for c_val in c_grid:
                    clf_in = LogisticRegression(
                        C=c_val,
                        l1_ratio=0.0,
                        solver="lbfgs",
                        class_weight=None if (use_fwl and w_in_tr is not None) else "balanced",
                        max_iter=500,
                        random_state=seed,
                    )
                    clf_in.fit(x_in_tr, y_tr[g_tr], sample_weight=w_in_tr)
                    logits_tr = clf_in.decision_function(x_in_tr)
                    logits_va = clf_in.decision_function(x_in_va)
                    lg_mu = float(np.mean(logits_tr))
                    lg_sd = max(float(np.std(logits_tr)), 1e-6)
                    oof_logits[(use_fwl, c_val)][g_va] = (logits_va - lg_mu) / lg_sd

    best_score = -1.0
    best_fwl = False
    best_c = 0.025
    best_alpha = 0.50
    unique_groups = np.unique(groups)

    for use_fwl in fwl_grid:
        for c_val in c_grid:
            for alpha in alpha_grid:
                comb = alpha * oof_logits[(use_fwl, c_val)] + (1.0 - alpha) * oof_prior
                fold_aucs = [
                    float(roc_auc_score(y_tr[groups == g_id], comb[groups == g_id]))
                    for g_id in unique_groups
                    if len(np.unique(y_tr[groups == g_id])) == 2
                ]
                mean_inner_auc = float(np.mean(fold_aucs)) if fold_aucs else 0.5
                if mean_inner_auc > best_score:
                    best_score = mean_inner_auc
                    best_fwl = use_fwl
                    best_c = c_val
                    best_alpha = alpha

    best_oof_z = best_alpha * oof_logits[(best_fwl, best_c)] + (1.0 - best_alpha) * oof_prior
    th_params = fit_binary_threshold(y_tr.astype(np.float64).tolist(), best_oof_z.tolist())

    x_tr_std, x_te_std, w_tr_full = _prepare_train_and_eval_arrays(
        x_tr_raw, y_tr, groups, x_test, best_fwl
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        clf_final = LogisticRegression(
            C=best_c,
            l1_ratio=0.0,
            solver="lbfgs",
            class_weight=None if (best_fwl and w_tr_full is not None) else "balanced",
            max_iter=500,
            random_state=seed,
        )
        clf_final.fit(x_tr_std, y_tr, sample_weight=w_tr_full)
        tr_logits = clf_final.decision_function(x_tr_std)
        te_logits = clf_final.decision_function(x_te_std)

    lg_mu_full = float(np.mean(tr_logits))
    lg_sd_full = max(float(np.std(tr_logits)), 1e-6)
    te_logits_z = (te_logits - lg_mu_full) / lg_sd_full

    pr_mu_full = float(np.mean(prior_tr_raw))
    pr_sd_full = max(float(np.std(prior_tr_raw)), 1e-6)
    te_prior_z = (prior_test - pr_mu_full) / pr_sd_full

    combined_z = best_alpha * te_logits_z + (1.0 - best_alpha) * te_prior_z
    te_calls = apply_binary_threshold(combined_z.tolist(), th_params)
    probs = 1.0 / (1.0 + np.exp(-0.85 * np.clip(combined_z, -10.0, 10.0)))
    return np.asarray(probs, dtype=np.float64), te_calls


def _fit_and_predict_cv_fold(
    x_tr: npt.NDArray[np.float64],
    pr_tr: npt.NDArray[np.float64],
    y_tr: npt.NDArray[np.int32],
    g_tr: npt.NDArray[np.int32],
    x_va: npt.NDArray[np.float64],
    pr_va: npt.NDArray[np.float64],
    seed: int = 42,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.int32]]:
    """Fit inner-CV regularized Meta42 model + binary cutoff strictly on training fold `tr`."""
    n_pos = int(np.sum(y_tr == 1))
    n_neg = int(np.sum(y_tr == 0))
    c_grid = (0.01, 0.03, 0.1, 0.3)
    alpha_grid = (0.25, 0.50, 0.75, 1.0)
    use_multi_group = len(np.unique(g_tr)) >= 2

    best_c = 0.05
    best_alpha = 0.75
    best_fwl = use_multi_group

    if n_pos >= 3 and n_neg >= 3 and len(y_tr) >= 12:
        k_in = min(3, n_pos, n_neg)
        skf_in = StratifiedKFold(n_splits=k_in, shuffle=True, random_state=seed)
        fwl_opts = (False, True) if use_multi_group else (False,)
        oof_lg: dict[tuple[bool, float], npt.NDArray[np.float64]] = {
            (fwl, cv): np.zeros(len(y_tr), dtype=np.float64)
            for fwl in fwl_opts
            for cv in c_grid
        }
        oof_pr = np.zeros(len(y_tr), dtype=np.float64)

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for itr, iva in skf_in.split(x_tr, y_tr):
                pm = float(np.mean(pr_tr[itr]))
                ps = max(float(np.std(pr_tr[itr])), 1e-6)
                oof_pr[iva] = (pr_tr[iva] - pm) / ps
                for fwl in fwl_opts:
                    xi_tr, xi_va, wi_tr = _prepare_train_and_eval_arrays(
                        x_tr[itr], y_tr[itr], g_tr[itr], x_tr[iva], fwl
                    )
                    for cv in c_grid:
                        clf_i = LogisticRegression(
                            C=cv,
                            l1_ratio=0.0,
                            solver="lbfgs",
                            class_weight=None if (fwl and wi_tr is not None) else "balanced",
                            max_iter=400,
                            random_state=seed,
                        )
                        clf_i.fit(xi_tr, y_tr[itr], sample_weight=wi_tr)
                        ltr = clf_i.decision_function(xi_tr)
                        lva = clf_i.decision_function(xi_va)
                        oof_lg[(fwl, cv)][iva] = (lva - float(np.mean(ltr))) / max(float(np.std(ltr)), 1e-6)

        best_auc = -1.0
        for fwl in fwl_opts:
            for cv in c_grid:
                for al in alpha_grid:
                    comb_i = al * oof_lg[(fwl, cv)] + (1.0 - al) * oof_pr
                    auc_i = float(roc_auc_score(y_tr, comb_i))
                    if auc_i > best_auc:
                        best_auc = auc_i
                        best_fwl = fwl
                        best_c = cv
                        best_alpha = al

        oof_best = best_alpha * oof_lg[(best_fwl, best_c)] + (1.0 - best_alpha) * oof_pr
        th_params = fit_binary_threshold(y_tr.astype(np.float64).tolist(), oof_best.tolist())
    else:
        th_params = (0.0, 1.0, 0.0)

    x_tr_std, x_va_std, w_tr = _prepare_train_and_eval_arrays(x_tr, y_tr, g_tr, x_va, best_fwl)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        clf = LogisticRegression(
            C=best_c,
            l1_ratio=0.0,
            solver="lbfgs",
            class_weight=None if (best_fwl and w_tr is not None) else "balanced",
            max_iter=400,
            random_state=seed,
        )
        clf.fit(x_tr_std, y_tr, sample_weight=w_tr)
        tr_eta = clf.decision_function(x_tr_std)
        va_eta = clf.decision_function(x_va_std)

    va_eta_z = (va_eta - float(np.mean(tr_eta))) / max(float(np.std(tr_eta)), 1e-6)
    va_pr_z = (pr_va - float(np.mean(pr_tr))) / max(float(np.std(pr_tr)), 1e-6)
    comb_va = best_alpha * va_eta_z + (1.0 - best_alpha) * va_pr_z

    if n_pos < 3 or n_neg < 3 or len(y_tr) < 12:
        tr_eta_z = (tr_eta - float(np.mean(tr_eta))) / max(float(np.std(tr_eta)), 1e-6)
        tr_pr_z = (pr_tr - float(np.mean(pr_tr))) / max(float(np.std(pr_tr)), 1e-6)
        comb_tr = best_alpha * tr_eta_z + (1.0 - best_alpha) * tr_pr_z
        th_params = fit_binary_threshold(y_tr.astype(np.float64).tolist(), comb_tr.tolist())

    calls_va = apply_binary_threshold(comb_va.tolist(), th_params)
    probs_va = 1.0 / (1.0 + np.exp(-0.85 * np.clip(comb_va, -10.0, 10.0)))
    return np.asarray(probs_va, dtype=np.float64), calls_va


def _record_from_bench(res: CohortBenchmarkResult) -> dict[str, object]:
    return res.model_dump() | {"category": "Cell Deconvolution"}


def _load_stratum_cohorts(
    repo_root: Path,
    frac_df: pl.DataFrame,
) -> tuple[dict[str, MultiOmicCohort], dict[str, dict[str, MultiOmicCohort]]]:
    raw_cohorts: dict[str, MultiOmicCohort] = {}
    stratum_cohorts: dict[str, dict[str, MultiOmicCohort]] = {}

    for cid in DEFAULT_IATLAS_COHORTS:
        match load_multi_omic_cohort(cid, repo_root=repo_root, filter_baseline=False):
            case Success(cohort):
                raw_cohorts[cid] = cohort
                strata_map = generate_combinatorial_strata(cohort.clinical_annotations)
                prefix = f"{cid}__"
                avail_ids = set(
                    frac_df.filter(pl.col("cohort") == cid)["sample_id"]
                    .str.replace(f"^{prefix}", "")
                    .to_list()
                )
                for skey, sclin in strata_map.items():
                    sclin_matched = sclin.filter(pl.col("sample_id").is_in(list(avail_ids)))
                    n_tot = len(sclin_matched)
                    n_pos = int(sclin_matched["response_binary"].sum() or 0)
                    if n_tot >= 10 and n_pos >= 3 and (n_tot - n_pos) >= 3:
                        sliced = slice_cohort_to_samples(cohort, sclin_matched["sample_id"].to_list())
                        stratum_cohorts.setdefault(skey, {})[cid] = MultiOmicCohort(
                            cohort_id=sliced.cohort_id,
                            cancer_type=sliced.cancer_type,
                            sample_ids=sliced.sample_ids,
                            expression_tpm=sliced.expression_tpm,
                            clinical_annotations=sclin_matched,
                            tmb_scores=sliced.tmb_scores,
                            driver_mutations=sliced.driver_mutations,
                            cna_scores=sliced.cna_scores,
                        )
            case Failure(err):
                print(f"  [WARN] Failed to load {cid}: {err}")

    return raw_cohorts, stratum_cohorts


def compute_loco_and_cv_deconvolution_benchmarks(
    repo_root: Path,
    stage3c_dir: Path,
    n_bootstrap: int = 1000,
    cv_repeats: int = 5,
) -> tuple[
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    """Run both 9-trial LOCO CV and 5x5 Repeated Stratified K-Fold CV for Consensus-Meta42."""
    frac_pq = stage3c_dir / "fractions" / "raw_instaprism_Consensus-Meta42_on_PanCancer-Combined.parquet"
    frac_df = pl.read_parquet(frac_pq)
    sc_weights, state_markers = _load_external_sc_priors(stage3c_dir)
    raw_cohorts, stratum_cohorts = _load_stratum_cohorts(repo_root, frac_df)

    loco_records: list[dict[str, object]] = []
    cv_records: list[dict[str, object]] = []
    survival_records: list[dict[str, object]] = []
    dca_records: list[dict[str, object]] = []
    stratum_preds: dict[str, dict[str, tuple[pl.DataFrame, list[PredictionResult]]]] = {}

    for skey in sorted(stratum_cohorts.keys()):
        c_map = stratum_cohorts[skey]
        if len(c_map) < 2:
            continue
        t_stratum, r_stratum = skey.split("_", 1)
        stratum_preds[skey] = {}

        feat_map: dict[str, tuple[list[str], npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.int32]]] = {}
        for cid, scohort in c_map.items():
            sids, x_mat, pr_vec = _build_patient_pointwise_features(scohort, frac_df, sc_weights, state_markers)
            clin_lookup = dict(
                zip(
                    scohort.clinical_annotations["sample_id"].to_list(),
                    scohort.clinical_annotations["response_binary"].to_list(),
                )
            )
            y_vec = np.asarray([int(round(float(clin_lookup[sid]))) for sid in sids], dtype=np.int32)
            feat_map[cid] = (sids, x_mat, pr_vec, y_vec)

        # A. 9-Trial LOCO CV per cohort
        for held_out_cid, scohort in c_map.items():
            tr_cids = [c for c in c_map.keys() if c != held_out_cid]
            sids_te, x_te, pr_te, _ = feat_map[held_out_cid]
            probs_te, calls_te = _fit_and_predict_loco_fold(
                [feat_map[c][1] for c in tr_cids],
                [feat_map[c][2] for c in tr_cids],
                [feat_map[c][3] for c in tr_cids],
                x_te,
                pr_te,
            )
            pred_res = PredictionResult(
                predictor_name=PREDICTOR_ID,
                category=PredictorCategory.CELL_DECONVOLUTION,
                predictions=pl.DataFrame({
                    "sample_id": sids_te,
                    "score": probs_te.tolist(),
                    "binary_call": calls_te.tolist(),
                }),
            )
            stratum_preds[skey][held_out_cid] = (scohort.clinical_annotations, [pred_res])

            match evaluate_prediction(
                prediction=pred_res,
                clinical_df=scohort.clinical_annotations,
                cohort_id=scohort.cohort_id,
                cancer_type=scohort.cancer_type,
                time_stratum=t_stratum,
                response_stratum=r_stratum,
                pooling_strategy="cohort",
                n_bootstrap=n_bootstrap,
                eval_protocol="loco",
            ):
                case Success(bench_res):
                    loco_records.append(_record_from_bench(bench_res))
                    if skey == "Pre_Standard":
                        print(
                            f"  [LOCO {held_out_cid:18s}] ROC={bench_res.roc_auc:.3f} | PR={bench_res.pr_auc:.3f} | "
                            f"MCC={bench_res.mcc:+.3f} | F2={bench_res.f2_score:.3f}"
                        )
                case Failure(_):
                    pass

            if skey == "Pre_Standard":
                full_clin = raw_cohorts[held_out_cid].clinical_annotations.filter(
                    pl.col("sample_id").is_in(sids_te)
                )
                survival_records.extend(
                    evaluate_cohort_survival(
                        predictors=[pred_res],
                        clinical_df=full_clin,
                        cohort_id=held_out_cid,
                        cancer_type=scohort.cancer_type,
                        n_bootstrap=500,
                    )
                )
                dca_records.extend(
                    evaluate_cohort_dca(
                        predictors=[pred_res],
                        clinical_df=full_clin,
                        cohort_id=held_out_cid,
                    )
                )

        # B. 5x5 Repeated Stratified K-Fold CV on Individual Cohorts
        for cid, scohort in c_map.items():
            _, x_c, pr_c, y_c = feat_map[cid]
            n_pos_c = int(np.sum(y_c == 1))
            n_neg_c = int(np.sum(y_c == 0))
            k_c = min(5, n_pos_c, n_neg_c)
            if k_c < 2:
                continue
            rskf_c = RepeatedStratifiedKFold(n_splits=k_c, n_repeats=cv_repeats, random_state=42)
            oof_probs_c = np.zeros((cv_repeats, len(y_c)), dtype=np.float64)
            oof_calls_c = np.zeros((cv_repeats, len(y_c)), dtype=np.int32)
            g_zero = np.zeros(len(y_c), dtype=np.int32)

            for s_idx, (tr_i, va_i) in enumerate(rskf_c.split(x_c, y_c)):
                rep_i = s_idx // k_c
                p_va, c_va = _fit_and_predict_cv_fold(
                    x_c[tr_i], pr_c[tr_i], y_c[tr_i], g_zero[tr_i], x_c[va_i], pr_c[va_i], seed=42 + rep_i
                )
                oof_probs_c[rep_i, va_i] = p_va
                oof_calls_c[rep_i, va_i] = c_va

            match evaluate_repeated_cv_predictions(
                predictor_name=PREDICTOR_ID,
                category=PredictorCategory.CELL_DECONVOLUTION,
                y_true=y_c.astype(np.float64).tolist(),
                oof_scores_matrix=oof_probs_c,
                oof_calls_matrix=oof_calls_c,
                cohort_id=scohort.cohort_id,
                cancer_type=scohort.cancer_type,
                time_stratum=t_stratum,
                response_stratum=r_stratum,
                pooling_strategy="cohort",
                eval_protocol="cv",
                n_bootstrap=n_bootstrap,
            ):
                case Success(cv_res):
                    cv_records.append(_record_from_bench(cv_res))
                    if skey == "Pre_Standard":
                        print(
                            f"  [5x5CV {cid:17s}] ROC={cv_res.roc_auc:.3f} | PR={cv_res.pr_auc:.3f} | "
                            f"MCC={cv_res.mcc:+.3f} | F2={cv_res.f2_score:.3f}"
                        )
                case Failure(_):
                    pass

        # C. 5x5 Repeated Stratified K-Fold CV on Combined Cohort Pools
        for pool_id, pool_spec in COMBINED_COHORT_SPECS.items():
            pool_cancer = str(pool_spec["cancer_type"])
            member_cids = [str(c) for c in pool_spec["cohort_ids"] if str(c) in feat_map]  # type: ignore[attr-defined]
            if len(member_cids) < 2:
                continue

            x_pool = np.vstack([feat_map[c][1] for c in member_cids])
            pr_pool = np.concatenate([feat_map[c][2] for c in member_cids])
            y_pool = np.concatenate([feat_map[c][3] for c in member_cids])
            g_pool = np.concatenate([
                np.full(len(feat_map[c][3]), idx, dtype=np.int32) for idx, c in enumerate(member_cids)
            ])
            joint_lbls = [f"{g}_{y}" for g, y in zip(g_pool.tolist(), y_pool.tolist())]
            _, l_counts = np.unique(joint_lbls, return_counts=True)
            k_pool = 5
            strat_y: npt.NDArray[np.str_] | npt.NDArray[np.int32] = (
                np.asarray(joint_lbls) if int(np.min(l_counts)) >= k_pool else y_pool
            )
            rskf_p = RepeatedStratifiedKFold(n_splits=k_pool, n_repeats=cv_repeats, random_state=42)
            oof_probs_p = np.zeros((cv_repeats, len(y_pool)), dtype=np.float64)
            oof_calls_p = np.zeros((cv_repeats, len(y_pool)), dtype=np.int32)

            for s_idx, (tr_i, va_i) in enumerate(rskf_p.split(x_pool, strat_y)):
                rep_i = s_idx // k_pool
                p_va, c_va = _fit_and_predict_cv_fold(
                    x_pool[tr_i], pr_pool[tr_i], y_pool[tr_i], g_pool[tr_i], x_pool[va_i], pr_pool[va_i], seed=42 + rep_i
                )
                oof_probs_p[rep_i, va_i] = p_va
                oof_calls_p[rep_i, va_i] = c_va

            match evaluate_repeated_cv_predictions(
                predictor_name=PREDICTOR_ID,
                category=PredictorCategory.CELL_DECONVOLUTION,
                y_true=y_pool.astype(np.float64).tolist(),
                oof_scores_matrix=oof_probs_p,
                oof_calls_matrix=oof_calls_p,
                cohort_id=pool_id,
                cancer_type=pool_cancer,
                time_stratum=t_stratum,
                response_stratum=r_stratum,
                pooling_strategy="cv_pooled",
                eval_protocol="cv",
                n_bootstrap=n_bootstrap,
            ):
                case Success(cv_pool_res):
                    cv_records.append(_record_from_bench(cv_pool_res))
                case Failure(_):
                    pass

    # D. Pooled LOCO Strata Evaluations
    for pool_id, pool_spec in COMBINED_COHORT_SPECS.items():
        pool_cancer = str(pool_spec["cancer_type"])
        member_cids = [str(c) for c in pool_spec["cohort_ids"]]  # type: ignore[attr-defined]

        for skey, s_cache in stratum_preds.items():
            t_stratum, r_stratum = skey.split("_", 1)
            tuples: list[tuple[str, pl.DataFrame, Sequence[PredictionResult]]] = [
                (cid, s_cache[cid][0], s_cache[cid][1]) for cid in member_cids if cid in s_cache
            ]
            if len(tuples) < 2:
                continue

            match pool_loco_predictions(tuples, group_id=pool_id):
                case Success((loco_clin, loco_preds)):
                    for p in loco_preds:
                        match evaluate_prediction(
                            prediction=p,
                            clinical_df=loco_clin,
                            cohort_id=pool_id,
                            cancer_type=pool_cancer,
                            time_stratum=t_stratum,
                            response_stratum=r_stratum,
                            pooling_strategy="loco_standardized",
                            n_bootstrap=n_bootstrap,
                            eval_protocol="loco",
                        ):
                            case Success(res):
                                loco_records.append(_record_from_bench(res))
                            case Failure(_):
                                pass
                case Failure(_):
                    pass

            for strategy in ("standardized", "raw"):
                match pool_cohort_stratum_data(
                    tuples,
                    group_id=pool_id,
                    cancer_type=pool_cancer,
                    standardize=(strategy == "standardized"),
                ):
                    case Success((p_clin, p_preds)):
                        for p in p_preds:
                            match evaluate_prediction(
                                prediction=p,
                                clinical_df=p_clin,
                                cohort_id=pool_id,
                                cancer_type=pool_cancer,
                                time_stratum=t_stratum,
                                response_stratum=r_stratum,
                                pooling_strategy=strategy,
                                n_bootstrap=n_bootstrap,
                                eval_protocol="loco",
                            ):
                                case Success(res):
                                    loco_records.append(_record_from_bench(res))
                                case Failure(_):
                                    pass
                    case Failure(_):
                        pass

        if "Pre_Standard" in stratum_preds:
            pre_cache = stratum_preds["Pre_Standard"]
            avail_members = [cid for cid in member_cids if cid in pre_cache]
            if len(avail_members) >= 2:
                clin_pieces: list[pl.DataFrame] = []
                pred_pieces: list[pl.DataFrame] = []
                for cid in avail_members:
                    pred_obj = pre_cache[cid][1][0]
                    sids_c = pred_obj.predictions["sample_id"].to_list()
                    c_df = raw_cohorts[cid].clinical_annotations.filter(pl.col("sample_id").is_in(sids_c))
                    c_clean = c_df.with_columns([
                        pl.col(col).cast(pl.String)
                        for col, dt in zip(c_df.columns, c_df.dtypes)
                        if dt in (pl.Categorical, pl.Object)
                    ]).with_columns(
                        pl.concat_str([pl.lit(f"{cid}::"), pl.col("sample_id")]).alias("sample_id")
                    )
                    clin_pieces.append(c_clean)
                    std_p = standardize_prediction_scores(pred_obj).predictions.select(["sample_id", "score"]).with_columns(
                        pl.concat_str([pl.lit(f"{cid}::"), pl.col("sample_id")]).alias("sample_id")
                    )
                    pred_pieces.append(std_p)

                pooled_surv_clin = pl.concat(clin_pieces, how="diagonal_relaxed")
                pooled_surv_pred = PredictionResult(
                    predictor_name=PREDICTOR_ID,
                    category=PredictorCategory.CELL_DECONVOLUTION,
                    predictions=pl.concat(pred_pieces, how="vertical"),
                )
                survival_records.extend(
                    evaluate_cohort_survival(
                        predictors=[pooled_surv_pred],
                        clinical_df=pooled_surv_clin,
                        cohort_id=pool_id,
                        cancer_type=pool_cancer,
                        n_bootstrap=500,
                    )
                )
                dca_records.extend(
                    evaluate_cohort_dca(
                        predictors=[pooled_surv_pred],
                        clinical_df=pooled_surv_clin,
                        cohort_id=pool_id,
                    )
                )

    return loco_records, cv_records, survival_records, dca_records


def _save_svg_and_png(
    chart_res: Result[alt.TopLevelMixin, str],
    svg_path: Path,
    *,
    target_width_mm: float | None = None,
    min_font_size: float | None = None,
    render_png: bool = True,
) -> None:
    match chart_res:
        case Success(chart):
            match export_chart_svg(chart, svg_path, target_width_mm=target_width_mm, min_font_size=min_font_size):
                case Success(saved_p):
                    if render_png:
                        _ = rasterize_svg_to_png(saved_p, saved_p.with_suffix(".png"), scale=3.125, background="white")
                case Failure(err):
                    print(f"SVG export error ({svg_path.name}): {err}")
        case Failure(err):
            print(f"Chart build error ({svg_path.name}): {err}")


def _render_3e5_protocol_figures(
    resp_df: pl.DataFrame,
    target_dir: Path,
    proto_label: str,
) -> None:
    """Render all 7-metric heatmaps and meta-analytic forest summaries for one protocol (LOCO or 5x5 CV)."""
    target_dir.mkdir(parents=True, exist_ok=True)
    strats = set(resp_df["pooling_strategy"].cast(pl.String).to_list()) if "pooling_strategy" in resp_df.columns else set()
    if "cv_pooled" in strats:
        pool_strategy = "cv_pooled"
    elif "loco_standardized" in strats:
        pool_strategy = "loco_standardized"
    else:
        pool_strategy = "standardized"

    primary_display_df = resp_df.filter(pl.col("pooling_strategy").is_in(["cohort", pool_strategy]))
    pre_std_primary = primary_display_df.filter(
        (pl.col("time_stratum") == "Pre") & (pl.col("response_stratum") == "Standard")
    )
    extreme_primary = primary_display_df.filter(
        (pl.col("time_stratum") == "Pre") & (pl.col("response_stratum") == "Extreme")
    )

    genomic_mutation_predictors = {
        "TMB_Genomic",
        "Composite_Gene_CXCL9_TMB",
        "Composite_Ayers_GEP_TMB",
        "Gene_CXCL9_AP_Gated",
    }
    pre_std_transcriptomic = pre_std_primary.filter(~pl.col("predictor_name").is_in(genomic_mutation_predictors))
    extreme_transcriptomic = extreme_primary.filter(~pl.col("predictor_name").is_in(genomic_mutation_predictors))

    for m_key, m_disp in ALL_SEVEN_METRICS:
        if m_key not in pre_std_primary.columns:
            continue
        stem = m_key if m_key != "f2_score" else "f2"
        jobs = (
            (
                pre_std_primary,
                f"Pre-Treatment Standard ICB Response — {proto_label} (Multi-Omic, {m_disp})",
                f"32 predictors across 9 clinical cohorts and 3 {proto_label} pools",
                f"fig_{stem}_heatmap_pre_standard.svg",
            ),
            (
                pre_std_transcriptomic,
                f"Pre-Treatment Standard ICB Response — {proto_label} (Transcriptomic Complete Matrix, {m_disp})",
                f"28 RNA-seq gene expression predictors evaluated across 9 clinical cohorts and 3 {proto_label} pools",
                f"fig_{stem}_heatmap_transcriptomic_pre_standard.svg",
            ),
        )
        for df_h, title, subtitle, fname in jobs:
            if not df_h.is_empty():
                _save_svg_and_png(
                    create_auc_heatmap(df_h, metric=m_key, title=title, subtitle=subtitle, show_cancer_groups=True),
                    target_dir / fname,
                    target_width_mm=180.0,
                    min_font_size=11.0,
                    render_png=True,
                )

    for m_key, m_disp in (("roc_auc", "ROC-AUC"), ("pr_auc", "PR-AUC")):
        for df_e, tag_e, sfx in (
            (extreme_primary, "32 predictors", "pre_extreme"),
            (extreme_transcriptomic, "28 RNA-seq predictors", "transcriptomic_pre_extreme"),
        ):
            if not df_e.is_empty():
                _save_svg_and_png(
                    create_auc_heatmap(
                        df_e,
                        metric=m_key,
                        title=f"Pre-Treatment Extreme ICB Response — {proto_label} ({m_disp})",
                        subtitle=f"{tag_e} evaluated across extreme responders (CR/PR vs PD)",
                        show_cancer_groups=True,
                    ),
                    target_dir / f"fig_{m_key}_heatmap_{sfx}.svg",
                    target_width_mm=180.0,
                    min_font_size=11.0,
                    render_png=False,
                )

    pre_std_indiv = resp_df.filter(
        (pl.col("time_stratum") == "Pre")
        & (pl.col("response_stratum") == "Standard")
        & (pl.col("pooling_strategy") == "cohort")
        & (~pl.col("cohort_id").str.ends_with("-Combined"))
    )
    if not pre_std_indiv.is_empty():
        avail_metrics = tuple(mk for mk, _ in ALL_SEVEN_METRICS if mk in pre_std_indiv.columns)
        _save_svg_and_png(
            create_summary_forest_plot(
                pre_std_indiv,
                metric="roc_auc",
                title=f"Pan-Cancer {proto_label} Meta-Analytic ICB Response Discrimination (ROC-AUC)",
                domain=[0.42, 0.80],
            ),
            target_dir / "fig_forest_summary_pre_standard.svg",
            render_png=True,
        )
        _save_svg_and_png(
            create_summary_forest_plot(
                pre_std_indiv,
                metric="pr_auc",
                title=f"Pan-Cancer {proto_label} Meta-Analytic ICB Response Precision (PR-AUC)",
                domain=[0.22, 0.68],
            ),
            target_dir / "fig_forest_summary_prauc_pre_standard.svg",
            render_png=True,
        )
        _save_svg_and_png(
            create_combined_summary_forest_plot(
                pre_std_indiv,
                title=f"Pan-Cancer {proto_label} Meta-Analytic ICB Response Performance Across 32 Biomarkers",
                panel_width=180,
                roc_domain=[0.42, 0.80],
                pr_domain=[0.22, 0.68],
                sort_by="roc_auc",
            ),
            target_dir / "fig_table_s2_combined_forest_summary.svg",
            render_png=True,
        )
        _save_svg_and_png(
            create_multi_metric_summary_forest_plot(
                pre_std_indiv,
                metrics=avail_metrics,
                title=f"Pan-Cancer {proto_label} Meta-Analytic Performance Across 32 Biomarkers (7 Metrics)",
                panel_width=144,
                sort_by="roc_auc",
            ),
            target_dir / "fig_multi_metric_forest_summary_pre_standard.svg",
            render_png=True,
        )

    pancan_bar_df = pre_std_primary.filter(pl.col("cohort_id") == "PanCancer-Combined")
    if not pancan_bar_df.is_empty():
        _save_svg_and_png(
            create_benchmark_bar_chart(
                pancan_bar_df,
                metric="roc_auc",
                title=f"Pan-Cancer {proto_label} ICB Response Discrimination Ranking (ROC-AUC)",
            ),
            target_dir / "fig_benchmark_bars_pre_standard.svg",
            render_png=True,
        )


def _merge_and_save_protocol_table(
    new_records: list[dict[str, object]],
    upstream_pq: Path,
    output_dir: Path,
    suffix: str,
) -> pl.DataFrame:
    existing_df = pl.read_parquet(upstream_pq)
    filtered_df = existing_df.filter(pl.col("predictor_name") != PREDICTOR_ID).with_columns([
        pl.when(pl.col("predictor_name").is_in(["MCP_CD8_T_cells", "TIDE_Inverted"]))
        .then(pl.lit("Signature"))
        .otherwise(pl.col("category"))
        .alias("category"),
        pl.when(pl.col("cancer_type") == "Clear Cell Renal Cell")
        .then(pl.lit("Clear Cell Renal Cell Carcinoma"))
        .otherwise(pl.col("cancer_type"))
        .alias("cancer_type"),
    ])
    new_df = pl.DataFrame(new_records).with_columns(pl.lit("Cell Deconvolution").alias("category"))
    merged_df = pl.concat([filtered_df, new_df], how="diagonal_relaxed")

    out_pq = output_dir / f"iatlas_benchmark_metrics{suffix}.parquet"
    out_csv = output_dir / f"iatlas_benchmark_metrics{suffix}.csv"
    merged_df.write_parquet(out_pq)
    merged_df.write_csv(out_csv)
    print(f"Saved: {out_pq} ({len(merged_df)} records)")

    pre_std_indiv = merged_df.filter(
        (pl.col("time_stratum") == "Pre")
        & (pl.col("response_stratum") == "Standard")
        & (pl.col("pooling_strategy") == "cohort")
        & (~pl.col("cohort_id").str.ends_with("-Combined"))
    )
    match summarize_cross_cohort_metrics(with_display_labels(pre_std_indiv), method="random_effects"):
        case Success(meta_df):
            meta_pq = output_dir / f"iatlas_meta_analytic_summary{suffix}.parquet"
            meta_csv = output_dir / f"iatlas_meta_analytic_summary{suffix}.csv"
            meta_df.write_parquet(meta_pq)
            meta_df.write_csv(meta_csv)
            print(f"Saved: {meta_pq} ({len(meta_df)} predictors)")
        case Failure(err):
            print(f"Failed meta-analytic summary ({suffix}): {err}")

    return merged_df


def main() -> None:
    args = parse_args()
    repo_root = find_repo_root()
    output_dir = args.output_dir if args.output_dir.is_absolute() else repo_root / args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    resp_pq = output_dir / "iatlas_benchmark_metrics.parquet"
    cv_pq = output_dir / "iatlas_benchmark_metrics_cv.parquet"

    if args.plot_only:
        if not resp_pq.exists():
            raise FileNotFoundError(f"--plot-only requested, but {resp_pq} does not exist.")
        updated_loco_df = pl.read_parquet(resp_pq)
        updated_cv_df = pl.read_parquet(cv_pq) if cv_pq.exists() else None
    else:
        stage3c_dir = _resolve_stage3c_dir(args.stage3c_dir, repo_root)
        upstream_dir = args.upstream_dir if args.upstream_dir.is_absolute() else repo_root / args.upstream_dir
        upstream_explicit = (upstream_dir, output_dir)
        fallback_dirs = (repo_root / "output/benchmarks/iatlas_roc_auc",)

        print(f"=== Evaluating {DISPLAY_NAME} via 9-Trial LOCO & 5x5 Stratified CV Across 7 Metrics ===")
        new_loco, new_cv, new_surv, new_dca = compute_loco_and_cv_deconvolution_benchmarks(
            repo_root=repo_root,
            stage3c_dir=stage3c_dir,
            n_bootstrap=args.n_bootstrap,
            cv_repeats=args.cv_repeats,
        )

        match resolve_upstream_artifact(
            "iatlas_benchmark_metrics.parquet",
            ("3e1_benchmark_iatlas_icb_predictors", "3e4_update_texh_benchmark"),
            explicit_dirs=upstream_explicit,
            fallback_dirs=fallback_dirs,
        ):
            case Some(src_loco_pq):
                updated_loco_df = _merge_and_save_protocol_table(new_loco, src_loco_pq, output_dir, suffix="")
            case Nothing:
                raise FileNotFoundError(f"Upstream iatlas_benchmark_metrics.parquet not found in {upstream_explicit}")

        src_cv_pq = upstream_dir / "iatlas_benchmark_metrics_cv.parquet"
        updated_cv_df = (
            _merge_and_save_protocol_table(new_cv, src_cv_pq, output_dir, suffix="_cv")
            if src_cv_pq.exists() and new_cv
            else None
        )

        match compute_cohort_predictability(updated_loco_df):
            case Success(pred_df):
                pred_pq = output_dir / "cohort_predictability_metrics.parquet"
                pred_df.write_parquet(pred_pq)
                pred_df.write_csv(output_dir / "cohort_predictability_metrics.csv")
            case Failure(_):
                pass

        match resolve_upstream_artifact(
            "survival_benchmark_metrics.parquet",
            ("3e3_benchmark_survival_and_dca", "3e4_update_texh_benchmark", "3e1_benchmark_iatlas_icb_predictors"),
            explicit_dirs=upstream_explicit,
            fallback_dirs=fallback_dirs,
        ):
            case Some(src_surv_pq) if new_surv:
                existing_surv_df = pl.read_parquet(src_surv_pq).filter(pl.col("predictor_name") != PREDICTOR_ID)
                updated_surv_df = pl.concat([existing_surv_df, pl.DataFrame(new_surv)], how="diagonal_relaxed")
                updated_surv_df.write_parquet(output_dir / "survival_benchmark_metrics.parquet")
                updated_surv_df.write_csv(output_dir / "survival_benchmark_metrics.csv")
            case _:
                pass

        match resolve_upstream_artifact(
            "dca_benchmark_metrics.parquet",
            ("3e3_benchmark_survival_and_dca", "3e4_update_texh_benchmark", "3e1_benchmark_iatlas_icb_predictors"),
            explicit_dirs=upstream_explicit,
            fallback_dirs=fallback_dirs,
        ):
            case Some(src_dca_pq) if new_dca:
                existing_dca_df = pl.read_parquet(src_dca_pq).filter(pl.col("strategy") != PREDICTOR_ID)
                updated_dca_df = pl.concat([existing_dca_df, pl.DataFrame(new_dca)], how="diagonal_relaxed")
                updated_dca_df.write_parquet(output_dir / "dca_benchmark_metrics.parquet")
                updated_dca_df.write_csv(output_dir / "dca_benchmark_metrics.csv")
            case _:
                pass

    print("\n=== Regenerating Publication Altair Figures (LOCO & 5x5 Stratified CV) ===")
    _render_3e5_protocol_figures(updated_loco_df, output_dir, proto_label="LOCO")
    if updated_cv_df is not None:
        _render_3e5_protocol_figures(updated_cv_df, output_dir / "cv", proto_label="5x5 Stratified CV")

    pred_pq_path = output_dir / "cohort_predictability_metrics.parquet"
    if pred_pq_path.exists():
        pred_df_all = pl.read_parquet(pred_pq_path)
        pre_pred_df = pred_df_all.filter(
            (pl.col("time_stratum") == "Pre")
            & (pl.col("response_stratum") == "Standard")
            & (pl.col("pooling_strategy").is_in(["cohort", "loco_standardized", "standardized"]))
        )
        _save_svg_and_png(
            create_cohort_predictability_forest_plot(pre_pred_df),
            output_dir / "fig_cohort_predictability_forest.svg",
            render_png=True,
        )

    print("\n=== Honest LOCO & 5x5 CV Integration and Figure Export Completed Successfully ===")


if __name__ == "__main__":
    main()
