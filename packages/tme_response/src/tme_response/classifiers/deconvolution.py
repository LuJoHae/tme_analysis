"""First-class `ClassifierSpec` implementation for 42-state `Consensus-Meta42` (`Deconvolution_Inference_Our`)."""

from __future__ import annotations

from pathlib import Path
from typing import Final, Mapping, Sequence
import warnings
import numpy as np
import numpy.typing as npt
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold, StratifiedKFold

from ..schemas import MultiOmicCohort, PredictionResult
from ..types import PredictorCategory
from .protocol import (
    CalibrationParams,
    ClassifierSpec,
    build_calibrated_prediction_result,
    fit_calibration_head,
)

DECONV_PREDICTOR_ID: Final[str] = "Deconvolution_Inference_Our"
META42_STATE_COLS: Final[tuple[str, ...]] = tuple(f"M{i:02d}" for i in range(1, 43))


class DeconvClassifierResources(BaseModel):
    """Immutable external deconvolution fractions and bulk-outcome-free single-cell atlas priors."""
    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    fractions_df: pl.DataFrame
    sc_weights: tuple[float, ...]
    state_markers: Mapping[str, tuple[str, ...]]
    state_cols: tuple[str, ...] = META42_STATE_COLS


class FittedDeconvMeta42Model(BaseModel):
    """Frozen fitted `Consensus-Meta42` classifier weights, scalers, and prior blend hyperparameters."""
    model_config = ConfigDict(frozen=True)

    scaler_mean: tuple[float, ...]
    scaler_scale: tuple[float, ...]
    coef: tuple[float, ...]
    intercept: float
    logit_train_mean: float
    logit_train_std: float
    prior_train_mean: float
    prior_train_std: float
    alpha_blend: float


def load_consensus_meta42_resources(stage3c_dir: Path) -> Result[DeconvClassifierResources, str]:
    """Load Stage 3c unblended `InstaPrism` `Consensus-Meta42` fractions and external `Milopy` SC priors."""
    try:
        frac_pq = stage3c_dir / "fractions" / "raw_instaprism_Consensus-Meta42_on_PanCancer-Combined.parquet"
        if not frac_pq.exists():
            return Failure(f"Stage 3c fraction parquet not found: {frac_pq}")
        frac_df = pl.read_parquet(frac_pq)

        milo_pq = stage3c_dir / "milopy_iatlas_state_effects.parquet"
        sc_w = np.zeros(len(META42_STATE_COLS), dtype=np.float64)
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
            sc_w = np.asarray([w_map.get(s, 0.0) for s in META42_STATE_COLS], dtype=np.float64)
            if float(np.std(sc_w)) > 1e-8:
                sc_w = (sc_w - float(np.mean(sc_w))) / float(np.std(sc_w))

        deg_pq = stage3c_dir / "consensus_metastate_all42_top_degs.parquet"
        state_markers: dict[str, tuple[str, ...]] = {s: () for s in META42_STATE_COLS}
        if deg_pq.exists():
            deg_df = pl.read_parquet(deg_pq).sort(["cell_state", "gene_rank"])
            for s in META42_STATE_COLS:
                genes = deg_df.filter(pl.col("cell_state") == s)["gene"].to_list()
                state_markers[s] = tuple(str(g) for g in genes[:4])

        return Success(
            DeconvClassifierResources(
                fractions_df=frac_df,
                sc_weights=tuple(float(v) for v in sc_w.tolist()),
                state_markers=state_markers,
            )
        )
    except Exception as exc:
        return Failure(f"Failed loading Consensus-Meta42 resources from {stage3c_dir}: {exc}")


def _build_deconv_sample_map(frac_df: pl.DataFrame) -> dict[str, frozenset[str]]:
    """Map each `cohort_id` to its set of stripped `sample_id`s present in `fractions_df`."""
    out: dict[str, frozenset[str]] = {}
    if "cohort" not in frac_df.columns or "sample_id" not in frac_df.columns:
        return out
    for cid in frac_df["cohort"].unique().to_list():
        c_str = str(cid)
        pfx = f"{c_str}__"
        sids = (
            frac_df.filter(pl.col("cohort") == c_str)["sample_id"]
            .str.replace(f"^{pfx}", "")
            .to_list()
        )
        out[c_str] = frozenset(str(s) for s in sids)
    return out


def _extract_pointwise_meta42_features(
    cohort: MultiOmicCohort,
    resources: DeconvClassifierResources,
) -> Result[tuple[list[str], npt.NDArray[np.float64], npt.NDArray[np.float64]], str]:
    """Construct 130 strictly per-patient Meta42 features (supports both single and `::`-prefixed cohorts)."""
    state_cols = list(resources.state_cols)
    sc_weights = np.asarray(resources.sc_weights, dtype=np.float64)

    if "_source_cohort" in cohort.clinical_annotations.columns:
        src_df = cohort.clinical_annotations.select(["sample_id", "_source_cohort"]).unique(
            subset=["sample_id"], maintain_order=True
        )
        key_rows: list[pl.DataFrame] = []
        for src_cid in src_df["_source_cohort"].unique().to_list():
            c_str = str(src_cid)
            pfx_raw = f"{c_str}__"
            pfx_join = f"{c_str}::"
            sub_f = resources.fractions_df.filter(pl.col("cohort") == c_str).with_columns(
                pl.concat_str([pl.lit(pfx_join), pl.col("sample_id").str.replace(f"^{pfx_raw}", "")]).alias("sample_id")
            ).select(["sample_id", *state_cols])
            if not sub_f.is_empty():
                key_rows.append(sub_f)
        if not key_rows:
            return Failure(f"No matching deconvolution fractions for combined cohort '{cohort.cohort_id}'.")
        cohort_frac = pl.concat(key_rows, how="vertical")
    else:
        pfx_raw = f"{cohort.cohort_id}__"
        cohort_frac = (
            resources.fractions_df.filter(pl.col("cohort") == cohort.cohort_id)
            .with_columns(pl.col("sample_id").str.replace(f"^{pfx_raw}", "").alias("sample_id"))
            .select(["sample_id", *state_cols])
        )

    if cohort_frac.is_empty():
        return Failure(f"No deconvolution fractions found for cohort '{cohort.cohort_id}'.")

    needed_deg_genes = sorted({
        g for g_tup in resources.state_markers.values() for g in g_tup if g in cohort.expression_tpm.columns
    })
    expr_slim = cohort.expression_tpm.select(["sample_id", *needed_deg_genes])
    # Preserve cohort.sample_ids ordering on inner join
    order_df = pl.DataFrame({"sample_id": list(cohort.sample_ids)})
    joined_expr = (
        order_df.join(cohort_frac, on="sample_id", how="inner")
        .join(expr_slim, on="sample_id", how="inner")
    )
    if joined_expr.is_empty():
        return Failure(f"Zero intersecting RNA and fraction samples in '{cohort.cohort_id}'.")

    sample_ids = joined_expr["sample_id"].to_list()
    theta_mat = joined_expr.select(state_cols).to_numpy().astype(np.float64)

    log2_theta = np.log2(np.clip(theta_mat, 0.0, None) + 1e-4)
    clr_mat = log2_theta - np.mean(log2_theta, axis=1, keepdims=True)
    vst_mat = np.arcsin(np.sqrt(np.clip(theta_mat, 0.0, 1.0)))

    expr_cols = set(joined_expr.columns)
    marker_cols: list[npt.NDArray[np.float64]] = []
    for s in state_cols:
        avail_g = [g for g in resources.state_markers.get(s, ()) if g in expr_cols]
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
        (np.mean(clr_mat[:, pos_mask], axis=1) if np.any(pos_mask) else np.zeros(len(sample_ids), dtype=np.float64))
        - (np.mean(clr_mat[:, neg_mask], axis=1) if np.any(neg_mask) else np.zeros(len(sample_ids), dtype=np.float64))
    )
    antag_marker = (
        (np.mean(marker_rel[:, pos_mask], axis=1) if np.any(pos_mask) else np.zeros(len(sample_ids), dtype=np.float64))
        - (np.mean(marker_rel[:, neg_mask], axis=1) if np.any(neg_mask) else np.zeros(len(sample_ids), dtype=np.float64))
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
    return Success((sample_ids, x_mat, raw_prior))


def _prepare_meta42_scaler(
    x_tr: npt.NDArray[np.float64],
    y_tr: npt.NDArray[np.int32],
    g_tr: npt.NDArray[np.int32],
    use_fwl: bool,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.float64], Maybe[npt.NDArray[np.float64]]]:
    uniq_g = np.unique(g_tr)
    if not use_fwl or len(uniq_g) < 2:
        mu = np.mean(x_tr, axis=0)
        sd = np.maximum(np.std(x_tr, axis=0), 1e-6)
        return (x_tr - mu) / sd, mu, sd, Nothing

    x_c = np.empty_like(x_tr)
    w_c = np.ones(len(y_tr), dtype=np.float64)
    for gid in uniq_g:
        m = g_tr == gid
        x_c[m] = x_tr[m] - np.mean(x_tr[m], axis=0, keepdims=True)
        yg = y_tr[m]
        n1 = max(int(np.sum(yg == 1)), 1)
        n0 = max(int(np.sum(yg == 0)), 1)
        w_c[m] = np.where(yg == 1, 0.5 * len(yg) / n1, 0.5 * len(yg) / n0)
    sd_w = np.maximum(np.std(x_c, axis=0), 1e-6)
    mu_grand = np.mean(x_tr, axis=0)
    return x_c / sd_w, mu_grand, sd_w, Some(w_c)


def _fit_meta42_logistic(
    x_std: npt.NDArray[np.float64],
    y_tr: npt.NDArray[np.int32],
    c_val: float,
    weights_maybe: Maybe[npt.NDArray[np.float64]],
    seed: int,
) -> LogisticRegression:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        match weights_maybe:
            case Some(w_arr):
                clf = LogisticRegression(
                    C=c_val, l1_ratio=0.0, solver="lbfgs", max_iter=500, random_state=seed
                )
                clf.fit(x_std, y_tr, sample_weight=w_arr)
                return clf
            case _:
                clf = LogisticRegression(
                    C=c_val,
                    l1_ratio=0.0,
                    solver="lbfgs",
                    class_weight="balanced",
                    max_iter=500,
                    random_state=seed,
                )
                clf.fit(x_std, y_tr)
                return clf


def make_consensus_meta42_classifier(
    resources: DeconvClassifierResources,
    predictor_name: str = DECONV_PREDICTOR_ID,
    seed: int = 42,
) -> ClassifierSpec[FittedDeconvMeta42Model]:
    """Create the `Deconvolution_Inference_Our` (`Consensus-Meta42`) strict train->test `ClassifierSpec`."""
    req_genes = frozenset(g for tup in resources.state_markers.values() for g in tup)
    sample_map = _build_deconv_sample_map(resources.fractions_df)

    def _fit(
        train_cohorts: Sequence[MultiOmicCohort],
    ) -> Result[tuple[FittedDeconvMeta42Model, CalibrationParams], str]:
        if not train_cohorts:
            return Failure(f"Cannot fit '{predictor_name}' on empty training cohorts.")

        x_blocks: list[npt.NDArray[np.float64]] = []
        pr_blocks: list[npt.NDArray[np.float64]] = []
        y_blocks: list[npt.NDArray[np.int32]] = []
        g_blocks: list[npt.NDArray[np.int32]] = []
        group_map: dict[str, int] = {}

        for tc in train_cohorts:
            match _extract_pointwise_meta42_features(tc, resources):
                case Failure(_):
                    continue
                case Success((sids, x_mat, pr_vec)):
                    clin = tc.clinical_annotations.filter(pl.col("response_binary").is_finite())
                    y_lookup = dict(zip(clin["sample_id"].to_list(), clin["response_binary"].to_list()))
                    has_src = "_source_cohort" in clin.columns
                    src_lookup = (
                        dict(zip(clin["sample_id"].to_list(), clin["_source_cohort"].to_list()))
                        if has_src
                        else {}
                    )
                    keep = [i for i, sid in enumerate(sids) if sid in y_lookup]
                    if not keep:
                        continue
                    x_blocks.append(x_mat[keep])
                    pr_blocks.append(pr_vec[keep])
                    y_blocks.append(
                        np.asarray([int(round(float(y_lookup[sids[i]]))) for i in keep], dtype=np.int32)
                    )
                    g_ids: list[int] = []
                    for i in keep:
                        g_lbl = str(src_lookup.get(sids[i], tc.cohort_id))
                        if g_lbl not in group_map:
                            group_map[g_lbl] = len(group_map)
                        g_ids.append(group_map[g_lbl])
                    g_blocks.append(np.asarray(g_ids, dtype=np.int32))

        if not x_blocks:
            return Failure(f"No valid training samples found for '{predictor_name}'.")

        x_tr = np.vstack(x_blocks)
        pr_tr = np.concatenate(pr_blocks)
        y_tr = np.concatenate(y_blocks)
        g_tr = np.concatenate(g_blocks)
        n_pos = int(np.sum(y_tr == 1))
        n_neg = int(np.sum(y_tr == 0))
        if n_pos < 2 or n_neg < 2:
            return Failure(f"Insufficient binary classes ({n_pos}+ / {n_neg}-) for '{predictor_name}'.")

        uniq_groups = np.unique(g_tr)
        # Multi-cohort LOCO / Holdout passes >=2 distinct MultiOmicCohorts; within-cohort / pool CV passes 1 fold cohort
        is_multi_cohort_loco = len(train_cohorts) >= 2 and len(uniq_groups) >= 2

        if is_multi_cohort_loco:
            c_grid: tuple[float, ...] = (0.005, 0.01, 0.025, 0.05, 0.1, 0.25)
            alpha_grid: tuple[float, ...] = (0.0, 0.25, 0.50, 0.75, 1.0)
            fwl_opts: tuple[bool, ...] = (False, True)
            best_c = 0.025
            best_alpha = 0.50
            best_fwl = False
        else:
            c_grid = (0.01, 0.03, 0.1, 0.3)
            alpha_grid = (0.25, 0.50, 0.75, 1.0)
            fwl_opts = (False, True) if len(uniq_groups) >= 2 else (False,)
            best_c = 0.05
            best_alpha = 0.75
            best_fwl = len(uniq_groups) >= 2

        oof_best_maybe: Maybe[npt.NDArray[np.float64]] = Nothing

        if n_pos >= 3 and n_neg >= 3 and len(y_tr) >= 12:
            oof_lg: dict[tuple[bool, float], npt.NDArray[np.float64]] = {
                (fwl, cv): np.zeros(len(y_tr), dtype=np.float64)
                for fwl in fwl_opts
                for cv in c_grid
            }
            oof_pr = np.zeros(len(y_tr), dtype=np.float64)

            splits: list[tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]]]
            if is_multi_cohort_loco:
                gkf = GroupKFold(n_splits=min(len(uniq_groups), 8))
                splits = list(gkf.split(x_tr, y_tr, g_tr))
            else:
                skf = StratifiedKFold(n_splits=min(3, n_pos, n_neg), shuffle=True, random_state=seed)
                splits = list(skf.split(x_tr, y_tr))

            for itr, iva in splits:
                if len(np.unique(y_tr[itr])) < 2:
                    continue
                pm = float(np.mean(pr_tr[itr]))
                ps = max(float(np.std(pr_tr[itr])), 1e-6)
                oof_pr[iva] = (pr_tr[iva] - pm) / ps

                for fwl in fwl_opts:
                    xi_std, mu_i, sd_i, wi_m = _prepare_meta42_scaler(x_tr[itr], y_tr[itr], g_tr[itr], fwl)
                    xva_std = (x_tr[iva] - mu_i) / sd_i
                    for cv in c_grid:
                        clf_i = _fit_meta42_logistic(xi_std, y_tr[itr], cv, wi_m, seed)
                        ltr = clf_i.decision_function(xi_std)
                        lva = clf_i.decision_function(xva_std)
                        oof_lg[(fwl, cv)][iva] = (lva - float(np.mean(ltr))) / max(float(np.std(ltr)), 1e-6)

            best_score = -1.0
            for fwl in fwl_opts:
                for cv in c_grid:
                    for al in alpha_grid:
                        comb = al * oof_lg[(fwl, cv)] + (1.0 - al) * oof_pr
                        if is_multi_cohort_loco:
                            fold_aucs = [
                                float(roc_auc_score(y_tr[g_tr == gid], comb[g_tr == gid]))
                                for gid in uniq_groups
                                if len(np.unique(y_tr[g_tr == gid])) == 2
                            ]
                            score_val = float(np.mean(fold_aucs)) if fold_aucs else 0.5
                        else:
                            score_val = float(roc_auc_score(y_tr, comb))
                        if score_val > best_score:
                            best_score = score_val
                            best_fwl = fwl
                            best_c = cv
                            best_alpha = al
                            oof_best_maybe = Some(comb)

        x_full_std, mu_full, sd_full, w_full_m = _prepare_meta42_scaler(x_tr, y_tr, g_tr, best_fwl)
        clf_final = _fit_meta42_logistic(x_full_std, y_tr, best_c, w_full_m, seed)
        tr_logits = clf_final.decision_function(x_full_std)
        lg_mu = float(np.mean(tr_logits))
        lg_sd = max(float(np.std(tr_logits)), 1e-6)
        pr_mu = float(np.mean(pr_tr))
        pr_sd = max(float(np.std(pr_tr)), 1e-6)

        tr_comb_z = best_alpha * ((tr_logits - lg_mu) / lg_sd) + (1.0 - best_alpha) * ((pr_tr - pr_mu) / pr_sd)
        cal_input = oof_best_maybe.value_or(tr_comb_z)
        cal_params = fit_calibration_head(y_tr.astype(np.float64).tolist(), cal_input.tolist())

        fitted_model = FittedDeconvMeta42Model(
            scaler_mean=tuple(float(v) for v in mu_full.tolist()),
            scaler_scale=tuple(float(v) for v in sd_full.tolist()),
            coef=tuple(float(v) for v in clf_final.coef_[0].tolist()),
            intercept=float(clf_final.intercept_[0]),
            logit_train_mean=lg_mu,
            logit_train_std=lg_sd,
            prior_train_mean=pr_mu,
            prior_train_std=pr_sd,
            alpha_blend=best_alpha,
        )
        return Success((fitted_model, cal_params))

    def _predict(
        test_cohort: MultiOmicCohort,
        model: FittedDeconvMeta42Model,
        cal: CalibrationParams,
    ) -> Result[PredictionResult, str]:
        def _project_deconv(
            triple: tuple[list[str], npt.NDArray[np.float64], npt.NDArray[np.float64]],
        ) -> PredictionResult:
            sids, x_te, pr_te = triple
            mu_arr = np.asarray(model.scaler_mean, dtype=np.float64)
            sd_arr = np.maximum(np.asarray(model.scaler_scale, dtype=np.float64), 1e-6)
            beta = np.asarray(model.coef, dtype=np.float64)
            te_logits = ((x_te - mu_arr) / sd_arr) @ beta + model.intercept
            te_logits_z = (te_logits - model.logit_train_mean) / max(model.logit_train_std, 1e-6)
            te_prior_z = (pr_te - model.prior_train_mean) / max(model.prior_train_std, 1e-6)
            combined_z = model.alpha_blend * te_logits_z + (1.0 - model.alpha_blend) * te_prior_z
            return build_calibrated_prediction_result(
                predictor_name=predictor_name,
                category=PredictorCategory.CELL_DECONVOLUTION,
                sample_ids=sids,
                raw_scores=combined_z.tolist(),
                calibration=cal,
            )

        return _extract_pointwise_meta42_features(test_cohort, resources).map(_project_deconv)

    return ClassifierSpec(
        predictor_name=predictor_name,
        category=PredictorCategory.CELL_DECONVOLUTION,
        required_modality="deconvolution",
        required_genes=req_genes,
        fit_fn=_fit,
        predict_fn=_predict,
        model_type=FittedDeconvMeta42Model,
        deconv_sample_map=Some(sample_map),
    )
