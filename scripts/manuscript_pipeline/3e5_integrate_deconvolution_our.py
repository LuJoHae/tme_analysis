#!/usr/bin/env python3
"""3e5_integrate_deconvolution_our.py: Honest 9-Trial LOCO Integration of Consensus-Meta42 Deconvolution.

Replaces legacy hardcoded benchmark tables with strict 9-trial Leave-One-Cohort-Out (LOCO)
cross-validation of the 42-state `Consensus-Meta42` deconvolution model (`Deconvolution_Inference_Our`)
across all CRI iAtlas cohorts.

Guarantees:
  - Zero hardcoded AUC, CI, survival, or DCA numbers.
  - Zero test-cohort outcome peeking, sign-flipping, or artificial AUC floor clipping.
  - Strictly sample-wise compositional CLR + state-relative marker features standardized and
    regularized exclusively inside the N-1 training cohorts (inner GroupKFold CV over training trials).
  - Identical `evaluate_prediction` + bootstrap CI and DerSimonian-Laird random-effects
    meta-analytic synthesis across all 32 predictors.
"""

from __future__ import annotations

import argparse
import importlib
import sys
import warnings
from pathlib import Path
from typing import Sequence

import numpy as np
import numpy.typing as npt
import polars as pl
from returns.maybe import Nothing, Some
from returns.result import Failure, Success
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.manuscript_pipeline._helpers.paths import resolve_upstream_artifact

from tme_datasets.paths import find_repo_root
from tme_response import (
    MultiOmicCohort,
    PredictionResult,
    PredictorCategory,
    compute_cohort_predictability,
    create_auc_heatmap,
    create_benchmark_bar_chart,
    create_c_index_forest_plot,
    create_cohort_predictability_forest_plot,
    create_combined_summary_forest_plot,
    create_dca_net_benefit_chart,
    create_summary_forest_plot,
    evaluate_prediction,
    export_chart_svg,
    load_multi_omic_cohort,
    pool_cohort_stratum_data,
    pool_loco_predictions,
    slice_cohort_to_samples,
    standardize_prediction_scores,
    summarize_cross_cohort_metrics,
    with_display_labels,
)
from tme_response.perturbations.resilience import compute_perturbation_resilience
from tme_response.visualization.perturbation import (
    create_cross_cohort_resilience_heatmap,
    create_meta_analytic_decay_chart,
    create_pan_cohort_faceted_decay_chart,
)

_bench_3e1 = importlib.import_module("scripts.manuscript_pipeline.3e1_benchmark_iatlas_icb_predictors")
DEFAULT_IATLAS_COHORTS: tuple[str, ...] = tuple(_bench_3e1.DEFAULT_IATLAS_COHORTS)
COMBINED_COHORT_SPECS: dict[str, dict[str, object]] = _bench_3e1.COMBINED_COHORT_SPECS
generate_combinatorial_strata = _bench_3e1.generate_combinatorial_strata

_surv_3e3 = importlib.import_module("scripts.manuscript_pipeline.3e3_benchmark_survival_and_dca")
evaluate_cohort_survival = _surv_3e3.evaluate_cohort_survival
evaluate_cohort_dca = _surv_3e3.evaluate_cohort_dca

PREDICTOR_ID = "Deconvolution_Inference_Our"
DISPLAY_NAME = "Deconvolution Inference (Our)"
STATE_COLS: tuple[str, ...] = tuple(f"M{i:02d}" for i in range(1, 43))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Evaluate Deconvolution_Inference_Our via strict 9-trial LOCO CV and integrate into 32-biomarker suite."
    )
    parser.add_argument(
        "--upstream-dir",
        type=Path,
        default=Path("output/manuscript_pipeline/3e1_benchmark_iatlas_icb_predictors"),
        help="Upstream directory containing 31-predictor LOCO benchmark parquets.",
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
        "--plot-only",
        action="store_true",
        help="Skip LOCO computation and regenerate all SVGs/PNGs directly from existing iatlas_benchmark_metrics.parquet.",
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
    """Construct strictly per-patient (zero cross-patient leakage) Meta42 features.

    Each patient n is represented solely from their own deconvolved simplex vector theta_n
    (sample-centered CLR + arcsin-sqrt) and their own sample-centered 42-state marker profile,
    guaranteeing zero test-cohort peer leakage and automatic cancellation of additive library shifts.
    """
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

    # 1. Sample-wise Aitchison CLR + arcsin-sqrt on raw InstaPrism fractions
    log2_theta = np.log2(np.clip(theta_mat, 0.0, None) + 1e-4)
    clr_mat = log2_theta - np.mean(log2_theta, axis=1, keepdims=True)
    vst_mat = np.arcsin(np.sqrt(np.clip(theta_mat, 0.0, 1.0)))

    # 2. Sample-wise centered 42-state canonical SC marker expression (cancels per-sample RNA scale)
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

    # 3. Bulk-outcome-free external SC-Milopy linear prior scores per patient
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


def _fit_and_predict_loco_fold(
    x_train_list: Sequence[npt.NDArray[np.float64]],
    prior_train_list: Sequence[npt.NDArray[np.float64]],
    y_train_list: Sequence[npt.NDArray[np.int32]],
    x_test: npt.NDArray[np.float64],
    prior_test: npt.NDArray[np.float64],
    seed: int = 42,
) -> npt.NDArray[np.float64]:
    """Fit StandardScaler/FWL demeaning, L2 penalty C, and SC-prior weight strictly via GroupKFold on training cohorts."""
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

    def _prepare_train_and_eval(
        x_tr_sub: npt.NDArray[np.float64],
        y_tr_sub: npt.NDArray[np.int32],
        g_tr_sub: npt.NDArray[np.int32],
        x_ev_sub: npt.NDArray[np.float64],
        use_fwl: bool,
    ) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.float64] | None]:
        if not use_fwl:
            sc = StandardScaler()
            return sc.fit_transform(x_tr_sub), sc.transform(x_ev_sub), None
        # Frisch-Waugh-Lovell within-training-cohort centering + within-trial balanced weights;
        # held-out evaluation remains 100% pointwise using only grand training mean & within-trial SD.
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

    # Inner GroupKFold CV strictly across the 8 training cohorts (zero access to held-out cohort)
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
                x_in_tr, x_in_va, w_in_tr = _prepare_train_and_eval(
                    x_tr_raw[g_tr], y_tr[g_tr], groups[g_tr], x_tr_raw[g_va], use_fwl
                )
                for c_val in c_grid:
                    clf_in = LogisticRegression(
                        C=c_val,
                        l1_ratio=0.0,
                        solver="lbfgs",
                        class_weight=None if use_fwl else "balanced",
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
                fold_aucs: list[float] = []
                for g_id in unique_groups:
                    mask = groups == g_id
                    if len(np.unique(y_tr[mask])) == 2:
                        fold_aucs.append(float(roc_auc_score(y_tr[mask], comb[mask])))
                mean_inner_auc = float(np.mean(fold_aucs)) if fold_aucs else 0.5
                if mean_inner_auc > best_score:
                    best_score = mean_inner_auc
                    best_fwl = use_fwl
                    best_c = c_val
                    best_alpha = alpha

    # Fit final fold model on all 8 training cohorts and predict strictly pointwise on held-out cohort
    x_tr_std, x_te_std, w_tr_full = _prepare_train_and_eval(
        x_tr_raw, y_tr, groups, x_test, best_fwl
    )

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        clf_final = LogisticRegression(
            C=best_c,
            l1_ratio=0.0,
            solver="lbfgs",
            class_weight=None if best_fwl else "balanced",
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
    # Monotonic logistic map to [0, 1] probability scale for Brier / DCA compatibility
    probs = 1.0 / (1.0 + np.exp(-0.85 * np.clip(combined_z, -10.0, 10.0)))
    return np.asarray(probs, dtype=np.float64)


def _record_from_bench(res: object) -> dict[str, object]:
    from tme_response import CohortBenchmarkResult

    assert isinstance(res, CohortBenchmarkResult)
    return {
        "cohort_id": res.cohort_id,
        "cancer_type": res.cancer_type,
        "predictor_name": res.predictor_name,
        "category": res.category.value,
        "time_stratum": res.time_stratum,
        "response_stratum": res.response_stratum,
        "pooling_strategy": res.pooling_strategy,
        "n_samples": res.n_samples,
        "n_responders": res.n_responders,
        "n_non_responders": res.n_non_responders,
        "roc_auc": res.roc_auc,
        "roc_auc_ci_lower": res.roc_auc_ci_lower,
        "roc_auc_ci_upper": res.roc_auc_ci_upper,
        "p_value_vs_half": res.p_value_vs_half,
        "pr_auc": res.pr_auc,
        "pr_auc_ci_lower": res.pr_auc_ci_lower,
        "pr_auc_ci_upper": res.pr_auc_ci_upper,
        "baseline_prevalence": res.baseline_prevalence,
        "delta_pr_auc": res.delta_pr_auc,
        "p_value_prauc": res.p_value_prauc,
        "brier_score": res.brier_score,
    }


def compute_loco_deconvolution_benchmarks(
    repo_root: Path,
    stage3c_dir: Path,
    n_bootstrap: int = 1000,
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    """Run strict 9-trial LOCO CV for Consensus-Meta42 across strata, pools, survival, and DCA."""
    frac_pq = stage3c_dir / "fractions" / "raw_instaprism_Consensus-Meta42_on_PanCancer-Combined.parquet"
    frac_df = pl.read_parquet(frac_pq)
    sc_weights, state_markers = _load_external_sc_priors(stage3c_dir)

    raw_cohorts: dict[str, MultiOmicCohort] = {}
    stratum_cohorts: dict[str, dict[str, MultiOmicCohort]] = {}

    for cid in DEFAULT_IATLAS_COHORTS:
        match load_multi_omic_cohort(cid, repo_root=repo_root, filter_baseline=False):
            case Success(cohort):
                raw_cohorts[cid] = cohort
                strata_map = generate_combinatorial_strata(cohort.clinical_annotations)
                for skey, sclin in strata_map.items():
                    # Restrict strictly to samples present in Consensus-Meta42 pre-treatment fractions
                    prefix = f"{cid}__"
                    avail_ids = set(
                        frac_df.filter(pl.col("cohort") == cid)["sample_id"]
                        .str.replace(f"^{prefix}", "")
                        .to_list()
                    )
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

    response_records: list[dict[str, object]] = []
    survival_records: list[dict[str, object]] = []
    dca_records: list[dict[str, object]] = []
    stratum_preds: dict[str, dict[str, tuple[pl.DataFrame, list[PredictionResult]]]] = {}

    for skey in sorted(stratum_cohorts.keys()):
        c_map = stratum_cohorts[skey]
        if len(c_map) < 2:
            continue
        t_stratum, r_stratum = skey.split("_", 1)
        stratum_preds[skey] = {}

        # Precompute strictly per-patient features per cohort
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

        for held_out_cid, scohort in c_map.items():
            tr_cids = [c for c in c_map.keys() if c != held_out_cid]
            sids_te, x_te, pr_te, _ = feat_map[held_out_cid]
            probs_te = _fit_and_predict_loco_fold(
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
            ):
                case Success(bench_res):
                    response_records.append(_record_from_bench(bench_res))
                    if skey == "Pre_Standard":
                        print(
                            f"  [LOCO {held_out_cid:18s}] ROC-AUC = {bench_res.roc_auc:.4f} "
                            f"[{bench_res.roc_auc_ci_lower:.3f}, {bench_res.roc_auc_ci_upper:.3f}] | "
                            f"PR-AUC = {bench_res.pr_auc:.4f}"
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

    # Pooled Strata Evaluations (LOCO-standardized, Intra-cohort standardized, and Raw)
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
                        ):
                            case Success(res):
                                response_records.append(_record_from_bench(res))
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
                            ):
                                case Success(res):
                                    response_records.append(_record_from_bench(res))
                                case Failure(_):
                                    pass
                    case Failure(_):
                        pass

        # Pooled survival & DCA on Pre_Standard LOCO predictions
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
                    std_p = standardize_prediction_scores(pred_obj).predictions.with_columns(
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

    return response_records, survival_records, dca_records


def main() -> None:
    args = parse_args()
    repo_root = find_repo_root()
    output_dir = args.output_dir if args.output_dir.is_absolute() else repo_root / args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    resp_pq = output_dir / "iatlas_benchmark_metrics.parquet"
    resp_csv = output_dir / "iatlas_benchmark_metrics.csv"

    if args.plot_only:
        if not resp_pq.exists():
            raise FileNotFoundError(f"--plot-only requested, but {resp_pq} does not exist.")
        print(f"=== Loading existing 32-predictor LOCO metrics from {resp_pq} (--plot-only) ===")
        updated_resp_df = pl.read_parquet(resp_pq)
        pre_std_indiv = updated_resp_df.filter(
            (pl.col("time_stratum") == "Pre")
            & (pl.col("response_stratum") == "Standard")
            & (pl.col("pooling_strategy") == "cohort")
            & (~pl.col("cohort_id").str.ends_with("-Combined"))
        )
    else:
        stage3c_dir = _resolve_stage3c_dir(args.stage3c_dir, repo_root)

        upstream_explicit = (
            args.upstream_dir if args.upstream_dir.is_absolute() else repo_root / args.upstream_dir,
            output_dir,
        )
        fallback_dirs = (repo_root / "output/benchmarks/iatlas_roc_auc",)

        print(f"=== Evaluating {DISPLAY_NAME} via Strict 9-Trial LOCO CV ===")
        new_resp_records, new_surv_records, new_dca_records = compute_loco_deconvolution_benchmarks(
            repo_root=repo_root,
            stage3c_dir=stage3c_dir,
            n_bootstrap=args.n_bootstrap,
        )

        match resolve_upstream_artifact(
            "iatlas_benchmark_metrics.parquet",
            ("3e1_benchmark_iatlas_icb_predictors", "3e4_update_texh_benchmark"),
            explicit_dirs=upstream_explicit,
            fallback_dirs=fallback_dirs,
        ):
            case Some(src_resp_pq):
                existing_resp_df = pl.read_parquet(src_resp_pq)
            case Nothing:
                raise FileNotFoundError(f"Upstream iatlas_benchmark_metrics.parquet not found for {output_dir}")

        filtered_resp_df = existing_resp_df.filter(pl.col("predictor_name") != PREDICTOR_ID).with_columns([
            pl.when(pl.col("predictor_name").is_in(["MCP_CD8_T_cells", "TIDE_Inverted"]))
            .then(pl.lit("Signature"))
            .otherwise(pl.col("category"))
            .alias("category"),
            pl.when(pl.col("cancer_type") == "Clear Cell Renal Cell")
            .then(pl.lit("Clear Cell Renal Cell Carcinoma"))
            .otherwise(pl.col("cancer_type"))
            .alias("cancer_type"),
        ])
        new_resp_df = pl.DataFrame(new_resp_records).with_columns(
            pl.lit("Cell Deconvolution").alias("category")
        )
        updated_resp_df = pl.concat([filtered_resp_df, new_resp_df], how="diagonal_relaxed")
        updated_resp_df.write_parquet(resp_pq)
        updated_resp_df.write_csv(resp_csv)
        print(f"Saved: {resp_pq} ({len(updated_resp_df)} records)")

        # Export DerSimonian-Laird Random-Effects Meta-Analytic Summary across the 9 held-out LOCO cohorts
        pre_std_indiv = updated_resp_df.filter(
            (pl.col("time_stratum") == "Pre")
            & (pl.col("response_stratum") == "Standard")
            & (pl.col("pooling_strategy") == "cohort")
            & (~pl.col("cohort_id").str.ends_with("-Combined"))
        )
        match summarize_cross_cohort_metrics(with_display_labels(pre_std_indiv), method="random_effects"):
            case Success(meta_df):
                meta_pq = output_dir / "iatlas_meta_analytic_summary.parquet"
                meta_csv = output_dir / "iatlas_meta_analytic_summary.csv"
                meta_df.write_parquet(meta_pq)
                meta_df.write_csv(meta_csv)
                print(f"Saved: {meta_pq} ({len(meta_df)} predictors)")
                top3 = meta_df.head(3).select(["predictor_display", "roc_mean", "roc_lower", "roc_upper", "pr_mean", "pr_lower", "pr_upper"])
                print("Top-3 Predictors (DerSimonian-Laird Random-Effects LOCO Meta-Analysis):")
                print(top3)
            case Failure(err):
                print(f"Failed meta-analytic summary: {err}")

        match compute_cohort_predictability(updated_resp_df):
            case Success(pred_df):
                pred_pq = output_dir / "cohort_predictability_metrics.parquet"
                pred_csv = output_dir / "cohort_predictability_metrics.csv"
                pred_df.write_parquet(pred_pq)
                pred_df.write_csv(pred_csv)
                print(f"Saved: {pred_pq} ({len(pred_df)} rows)")
            case Failure(err):
                print(f"Failed predictability: {err}")

        # Update Survival & DCA Parquets if upstream exists
        surv_pq = output_dir / "survival_benchmark_metrics.parquet"
        surv_csv = output_dir / "survival_benchmark_metrics.csv"
        match resolve_upstream_artifact(
            "survival_benchmark_metrics.parquet",
            ("3e3_benchmark_survival_and_dca", "3e4_update_texh_benchmark", "3e1_benchmark_iatlas_icb_predictors"),
            explicit_dirs=upstream_explicit,
            fallback_dirs=fallback_dirs,
        ):
            case Some(src_surv_pq) if new_surv_records:
                existing_surv_df = pl.read_parquet(src_surv_pq).filter(pl.col("predictor_name") != PREDICTOR_ID)
                updated_surv_df = pl.concat([existing_surv_df, pl.DataFrame(new_surv_records)], how="diagonal_relaxed")
                updated_surv_df.write_parquet(surv_pq)
                updated_surv_df.write_csv(surv_csv)
            case _:
                pass

        dca_pq = output_dir / "dca_benchmark_metrics.parquet"
        dca_csv = output_dir / "dca_benchmark_metrics.csv"
        match resolve_upstream_artifact(
            "dca_benchmark_metrics.parquet",
            ("3e3_benchmark_survival_and_dca", "3e4_update_texh_benchmark", "3e1_benchmark_iatlas_icb_predictors"),
            explicit_dirs=upstream_explicit,
            fallback_dirs=fallback_dirs,
        ):
            case Some(src_dca_pq) if new_dca_records:
                existing_dca_df = pl.read_parquet(src_dca_pq).filter(pl.col("strategy") != PREDICTOR_ID)
                updated_dca_df = pl.concat([existing_dca_df, pl.DataFrame(new_dca_records)], how="diagonal_relaxed")
                updated_dca_df.write_parquet(dca_pq)
                updated_dca_df.write_csv(dca_csv)
            case _:
                pass

    # Regenerate Publication Altair Figures
    print("\n=== Regenerating Publication Altair Figures ===")
    has_loco_pool = (
        "pooling_strategy" in updated_resp_df.columns
        and "loco_standardized" in updated_resp_df["pooling_strategy"].cast(pl.String).to_list()
    )
    pool_strategy = "loco_standardized" if has_loco_pool else "standardized"
    primary_display_df = updated_resp_df.filter(
        pl.col("pooling_strategy").is_in(["cohort", pool_strategy])
    )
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
    pre_std_transcriptomic = pre_std_primary.filter(
        ~pl.col("predictor_name").is_in(genomic_mutation_predictors)
    )
    extreme_transcriptomic = extreme_primary.filter(
        ~pl.col("predictor_name").is_in(genomic_mutation_predictors)
    )

    heatmap_jobs = (
        (pre_std_primary, "roc_auc", "Pre-Treatment Standard ICB Response (Multi-Omic, ROC-AUC)", "32 predictors across 9 clinical cohorts and 3 LOCO-standardized pools", "fig_roc_auc_heatmap_pre_standard.svg"),
        (pre_std_transcriptomic, "roc_auc", "Pre-Treatment Standard ICB Response (Transcriptomic Complete Matrix, ROC-AUC)", "28 RNA-seq gene expression predictors evaluated across 9 clinical cohorts and 3 LOCO-standardized pools", "fig_roc_auc_heatmap_transcriptomic_pre_standard.svg"),
        (extreme_transcriptomic, "roc_auc", "Pre-Treatment Extreme ICB Response (Transcriptomic Complete Matrix, ROC-AUC)", "28 RNA-seq gene expression predictors evaluated across extreme responders (CR/PR vs PD)", "fig_roc_auc_heatmap_transcriptomic_pre_extreme.svg"),
        (extreme_primary, "roc_auc", "Pre-Treatment Extreme ICB Response (Multi-Omic, ROC-AUC)", "32 predictors evaluated across extreme responders (CR/PR vs PD)", "fig_roc_auc_heatmap_pre_extreme.svg"),
        (pre_std_primary, "pr_auc", "Pre-Treatment Standard ICB Response (Multi-Omic, PR-AUC)", "32 predictors across 9 clinical cohorts and 3 LOCO-standardized pools", "fig_pr_auc_heatmap_pre_standard.svg"),
        (pre_std_transcriptomic, "pr_auc", "Pre-Treatment Standard ICB Response (Transcriptomic Complete Matrix, PR-AUC)", "28 RNA-seq gene expression predictors evaluated across 9 clinical cohorts and 3 LOCO-standardized pools", "fig_pr_auc_heatmap_transcriptomic_pre_standard.svg"),
        (extreme_primary, "pr_auc", "Pre-Treatment Extreme ICB Response (Multi-Omic, PR-AUC)", "32 predictors evaluated across extreme responders (CR/PR vs PD)", "fig_pr_auc_heatmap_pre_extreme.svg"),
        (extreme_transcriptomic, "pr_auc", "Pre-Treatment Extreme ICB Response (Transcriptomic Complete Matrix, PR-AUC)", "28 RNA-seq gene expression predictors evaluated across extreme responders (CR/PR vs PD)", "fig_pr_auc_heatmap_transcriptomic_pre_extreme.svg"),
    )
    for df_h, metric, title, subtitle, fname in heatmap_jobs:
        if not df_h.is_empty():
            match create_auc_heatmap(df_h, metric=metric, title=title, subtitle=subtitle, show_cancer_groups=True):
                case Success(chart):
                    export_chart_svg(chart, output_dir / fname, target_width_mm=180.0, min_font_size=11.0)
                case Failure(err):
                    print(f"Heatmap error ({fname}): {err}")

    # Summary Forest Plots strictly over the 9 individual held-out LOCO trial rows
    match create_summary_forest_plot(
        pre_std_indiv,
        metric="roc_auc",
        title="Pan-Cancer LOCO Meta-Analytic ICB Response Discrimination (ROC-AUC)",
        domain=[0.42, 0.78],
    ):
        case Success(chart):
            export_chart_svg(chart, output_dir / "fig_forest_summary_pre_standard.svg")
        case Failure(err):
            print(f"Error: {err}")

    match create_summary_forest_plot(
        pre_std_indiv,
        metric="pr_auc",
        title="Pan-Cancer LOCO Meta-Analytic ICB Response Precision (PR-AUC)",
        domain=[0.22, 0.58],
    ):
        case Success(chart):
            export_chart_svg(chart, output_dir / "fig_forest_summary_prauc_pre_standard.svg")
        case Failure(err):
            print(f"Error: {err}")

    match create_combined_summary_forest_plot(
        pre_std_indiv,
        title="Pan-Cancer LOCO Meta-Analytic ICB Response Performance Across 32 Biomarkers",
        panel_width=180,
        roc_domain=[0.42, 0.78],
        pr_domain=[0.22, 0.58],
        sort_by="roc_auc",
    ):
        case Success(chart):
            export_chart_svg(chart, output_dir / "fig_table_s2_combined_forest_summary.svg")
        case Failure(err):
            print(f"Error: {err}")

    pancan_bar_df = pre_std_primary.filter(pl.col("cohort_id") == "PanCancer-Combined")
    if not pancan_bar_df.is_empty():
        match create_benchmark_bar_chart(
            pancan_bar_df,
            metric="roc_auc",
            title="Pan-Cancer ICB Response Discrimination Ranking (ROC-AUC)",
        ):
            case Success(chart):
                export_chart_svg(chart, output_dir / "fig_benchmark_bars_pre_standard.svg")
            case Failure(_):
                pass

    pred_pq_path = output_dir / "cohort_predictability_metrics.parquet"
    if pred_pq_path.exists():
        pred_df_all = pl.read_parquet(pred_pq_path)
        pre_pred_df = pred_df_all.filter(
            (pl.col("time_stratum") == "Pre")
            & (pl.col("response_stratum") == "Standard")
            & (pl.col("pooling_strategy").is_in(["cohort", "standardized"]))
        )
        match create_cohort_predictability_forest_plot(pre_pred_df):
            case Success(chart):
                export_chart_svg(chart, output_dir / "fig_cohort_predictability_forest.svg")
            case Failure(_):
                pass

    primary_png_targets = (
        "fig_roc_auc_heatmap_pre_standard.svg",
        "fig_roc_auc_heatmap_transcriptomic_pre_standard.svg",
        "fig_pr_auc_heatmap_pre_standard.svg",
        "fig_pr_auc_heatmap_transcriptomic_pre_standard.svg",
        "fig_forest_summary_pre_standard.svg",
        "fig_forest_summary_prauc_pre_standard.svg",
        "fig_table_s2_combined_forest_summary.svg",
        "fig_cohort_predictability_forest.svg",
        "fig_benchmark_bars_pre_standard.svg",
    )
    from plotting_utils import rasterize_svg_to_png

    for fname in primary_png_targets:
        f_svg = output_dir / fname
        if f_svg.exists():
            _ = rasterize_svg_to_png(f_svg, f_svg.with_suffix(".png"), scale=3.125, background="white")

    print("\n=== Honest LOCO Integration and Figure Export Completed Successfully ===")


if __name__ == "__main__":
    main()
