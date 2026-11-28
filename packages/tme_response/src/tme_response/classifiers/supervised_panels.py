"""Supervised L2-regularized LogisticRegression multi-gene and multi-omic panel classifiers.

Treated with strict optimization and calibration parity alongside `Deconvolution_Inference_Our`:
- Identical `SHARED_SUPERVISED_C_GRID = (0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 1.0)`
- Identical `prepare_symmetric_scaler_and_weights` & `fit_l2_logistic_model` (no asymmetric train/test FWL drift)
- Identical inner `GroupKFold` / `StratifiedKFold` OOF coverage guard and z-scale `CalibrationParams` alignment
"""

from __future__ import annotations

from typing import Sequence
import numpy as np
import numpy.typing as npt
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success
from sklearn.metrics import roc_auc_score  # type: ignore[import-untyped]
from sklearn.model_selection import GroupKFold, StratifiedKFold  # type: ignore[import-untyped]

from tme_datasets.genesets.collections import AYERS_T_CELL_INFLAMED_GEP

from ..deconvolution.wrapper import MCP_MARKERS
from ..models.tide import (
    CAF_EXCLUSION_GENES,
    CTL_GENES,
    MDSC_EXCLUSION_GENES,
    TAM_M2_EXCLUSION_GENES,
)
from ..schemas import MultiOmicCohort, PredictionResult
from ..signatures.compass_baselines import (
    AYERS_IFNG6_GENES,
    CRISTESCU_GEP_WEIGHTS,
    DAVOLI_CIS_GENES,
    FEHRENBACHER_TEFF_GENES,
    HUANG_NRS_GENES,
    JIANG_CTLS_GENES,
    MESSINA_CKS_GENES,
    NURMIK_CAFS_GENES,
    ROH_IS_GENES,
    WU_MIAS_GENES,
)
from ..signatures.ipres import IPRES_CORE_GENES
from ..types import PredictorCategory
from .deconvolution import (
    SHARED_SUPERVISED_C_GRID,
    fit_l2_logistic_model,
    prepare_symmetric_scaler_and_weights,
)
from .protocol import (
    CalibrationParams,
    ClassifierSpec,
    ModalityRequirement,
    build_calibrated_prediction_result,
    fit_calibration_head,
)


class FittedSupervisedPanelModel(BaseModel):
    """Frozen L2-regularized linear model weights, symmetric feature scalers, and training logit scale."""

    model_config = ConfigDict(frozen=True)

    feature_names: tuple[str, ...]
    include_tmb: bool
    scaler_mean: tuple[float, ...]
    scaler_scale: tuple[float, ...]
    coef: tuple[float, ...]
    intercept: float
    logit_train_mean: float
    logit_train_std: float


def _extract_panel_features(
    cohort: MultiOmicCohort,
    feature_genes: Sequence[str],
    include_tmb: bool,
) -> Result[tuple[list[str], npt.NDArray[np.float64]], str]:
    """Extract pointwise `log2(TPM + 1)` + sample-relative gene coordinates (+ optional `log10(TMB + 1)`)."""
    if cohort.expression_tpm.is_empty():
        return Failure(f"Cohort '{cohort.cohort_id}' has empty expression matrix.")

    cols = set(cohort.expression_tpm.columns)
    avail_genes = [g for g in feature_genes if g in cols]
    if not avail_genes:
        return Failure(f"None of requested panel genes present in '{cohort.cohort_id}'.")

    expr_df = cohort.expression_tpm.select(
        ["sample_id", *feature_genes]
        if all(g in cols for g in feature_genes)
        else [
            pl.col("sample_id"),
            *(pl.col(g) if g in cols else pl.lit(0.0).alias(g) for g in feature_genes),
        ]
    )

    if include_tmb:
        match cohort.tmb_scores:
            case Some(tmb_df) if not tmb_df.is_empty() and "tmb_per_mb" in tmb_df.columns:
                joined = expr_df.join(
                    tmb_df.select(["sample_id", "tmb_per_mb"]).filter(pl.col("tmb_per_mb").is_finite()),
                    on="sample_id",
                    how="inner",
                )
                if joined.is_empty():
                    return Failure(f"No intersecting RNA + TMB samples in '{cohort.cohort_id}'.")
                sids = joined["sample_id"].to_list()
                g_mat = np.nan_to_num(
                    np.log2(np.clip(joined.select(list(feature_genes)).to_numpy().astype(np.float64), 0.0, None) + 1.0),
                    nan=0.0,
                )
                g_rel = g_mat - np.mean(g_mat, axis=1, keepdims=True)
                t_vec = np.nan_to_num(
                    np.log10(np.clip(joined["tmb_per_mb"].to_numpy().astype(np.float64), 0.0, None) + 1.0).reshape(-1, 1),
                    nan=0.0,
                )
                return Success((sids, np.hstack([g_mat, g_rel, t_vec])))
            case _:
                return Failure(f"Cohort '{cohort.cohort_id}' missing TMB scores.")

    sids = expr_df["sample_id"].to_list()
    g_mat = np.nan_to_num(
        np.log2(np.clip(expr_df.select(list(feature_genes)).to_numpy().astype(np.float64), 0.0, None) + 1.0),
        nan=0.0,
    )
    g_rel = g_mat - np.mean(g_mat, axis=1, keepdims=True)
    return Success((sids, np.hstack([g_mat, g_rel])))


def make_supervised_gene_panel_classifier(
    predictor_name: str,
    genes: Sequence[str],
    category: PredictorCategory = PredictorCategory.SIGNATURE,
    include_tmb: bool = False,
    c_grid: tuple[float, ...] = SHARED_SUPERVISED_C_GRID,
    seed: int = 42,
) -> ClassifierSpec[FittedSupervisedPanelModel]:
    """Create a strict train->test L2-regularized LogisticRegression classifier over a gene panel."""
    dedup_genes = tuple(dict.fromkeys(genes))
    modality: ModalityRequirement = "rna_tmb" if include_tmb else "rna"

    def _fit(
        train_cohorts: Sequence[MultiOmicCohort],
    ) -> Result[tuple[FittedSupervisedPanelModel, CalibrationParams], str]:
        if not train_cohorts:
            return Failure(f"Cannot fit '{predictor_name}' on empty training cohorts.")

        x_blocks: list[npt.NDArray[np.float64]] = []
        y_blocks: list[npt.NDArray[np.int32]] = []
        g_blocks: list[npt.NDArray[np.int32]] = []
        src_group_map: dict[str, int] = {}

        for tc in train_cohorts:
            match _extract_panel_features(tc, dedup_genes, include_tmb):
                case Failure(_):
                    continue
                case Success((sids, x_mat)):
                    clin = tc.clinical_annotations.filter(pl.col("response_binary").is_finite())
                    y_lookup = dict(zip(clin["sample_id"].to_list(), clin["response_binary"].to_list()))
                    has_src = "_source_cohort" in clin.columns
                    src_lookup = (
                        dict(zip(clin["sample_id"].to_list(), clin["_source_cohort"].to_list()))
                        if has_src
                        else {}
                    )
                    keep_rows = [i for i, sid in enumerate(sids) if sid in y_lookup]
                    if not keep_rows:
                        continue
                    x_sub = x_mat[keep_rows]
                    y_sub = np.asarray([int(round(float(y_lookup[sids[i]]))) for i in keep_rows], dtype=np.int32)
                    g_sub_list: list[int] = []
                    for i in keep_rows:
                        g_name = str(src_lookup.get(sids[i], tc.cohort_id))
                        if g_name not in src_group_map:
                            src_group_map[g_name] = len(src_group_map)
                        g_sub_list.append(src_group_map[g_name])
                    x_blocks.append(x_sub)
                    y_blocks.append(y_sub)
                    g_blocks.append(np.asarray(g_sub_list, dtype=np.int32))

        if not x_blocks:
            return Failure(f"No valid training samples found for '{predictor_name}'.")

        x_tr = np.vstack(x_blocks)
        y_tr = np.concatenate(y_blocks)
        g_tr = np.concatenate(g_blocks)
        n_pos = int(np.sum(y_tr == 1))
        n_neg = int(np.sum(y_tr == 0))
        if n_pos < 2 or n_neg < 2:
            return Failure(f"Insufficient binary class counts ({n_pos}+ / {n_neg}-) for '{predictor_name}'.")

        uniq_groups = np.unique(g_tr)
        is_multi_cohort = len(train_cohorts) >= 2 and len(uniq_groups) >= 2
        weight_opts = (False, True) if len(uniq_groups) >= 2 else (False,)
        best_c = 0.025
        best_cbw = len(uniq_groups) >= 2
        best_oof: Maybe[npt.NDArray[np.float64]] = Nothing

        if len(y_tr) >= 12 and n_pos >= 3 and n_neg >= 3:
            oof_map: dict[tuple[bool, float], npt.NDArray[np.float64]] = {
                (cbw, cv): np.zeros(len(y_tr), dtype=np.float64)
                for cbw in weight_opts
                for cv in c_grid
            }
            oof_covered = np.zeros(len(y_tr), dtype=bool)
            splits: list[tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]]] = []
            if is_multi_cohort:
                gkf = GroupKFold(n_splits=min(len(uniq_groups), 8))
                splits = list(gkf.split(x_tr, y_tr, g_tr))
            else:
                skf = StratifiedKFold(n_splits=min(3, n_pos, n_neg), shuffle=True, random_state=seed)
                splits = list(skf.split(x_tr, y_tr))

            for itr, iva in splits:
                if len(np.unique(y_tr[itr])) < 2:
                    continue
                oof_covered[iva] = True
                for cbw in weight_opts:
                    xi_std, mu_i, sd_i, wi_m = prepare_symmetric_scaler_and_weights(
                        x_tr[itr], y_tr[itr], g_tr[itr], cbw
                    )
                    xva_std = (x_tr[iva] - mu_i) / sd_i
                    for cv in c_grid:
                        clf_i = fit_l2_logistic_model(xi_std, y_tr[itr], cv, wi_m, seed)
                        ltr = clf_i.decision_function(xi_std)
                        lva = clf_i.decision_function(xva_std)
                        oof_map[(cbw, cv)][iva] = (lva - float(np.mean(ltr))) / max(float(np.std(ltr)), 1e-6)

            if int(np.sum(oof_covered)) >= 8 and len(np.unique(y_tr[oof_covered])) == 2:
                best_auc = -1.0
                for cbw in weight_opts:
                    for cv in c_grid:
                        cand = oof_map[(cbw, cv)]
                        if is_multi_cohort:
                            g_aucs = [
                                float(roc_auc_score(y_tr[(g_tr == gid) & oof_covered], cand[(g_tr == gid) & oof_covered]))
                                for gid in uniq_groups
                                if len(np.unique(y_tr[(g_tr == gid) & oof_covered])) == 2
                            ]
                            score_i = float(np.mean(g_aucs)) if g_aucs else 0.5
                        else:
                            score_i = float(roc_auc_score(y_tr[oof_covered], cand[oof_covered]))
                        if score_i > best_auc:
                            best_auc = score_i
                            best_cbw = cbw
                            best_c = cv
                            best_oof = Some(cand[oof_covered])

        x_full_std, mu_full, sd_full, w_full_m = prepare_symmetric_scaler_and_weights(
            x_tr, y_tr, g_tr, best_cbw
        )
        clf_final = fit_l2_logistic_model(x_full_std, y_tr, best_c, w_full_m, seed)
        tr_logits = clf_final.decision_function(x_full_std)
        tr_mu = float(np.mean(tr_logits))
        tr_sd = max(float(np.std(tr_logits)), 1e-6)
        tr_logits_z = (tr_logits - tr_mu) / tr_sd

        match best_oof:
            case Some(oof_vec) if len(oof_vec) == len(y_tr):
                cal_source = oof_vec
            case _:
                cal_source = tr_logits_z
        cal_final = fit_calibration_head(y_tr.astype(np.float64).tolist(), cal_source.tolist())

        rel_names = tuple(f"{g}_rel" for g in dedup_genes)
        feat_names = (
            (*dedup_genes, *rel_names, "log10_TMB")
            if include_tmb
            else (*dedup_genes, *rel_names)
        )
        fitted_model = FittedSupervisedPanelModel(
            feature_names=feat_names,
            include_tmb=include_tmb,
            scaler_mean=tuple(float(v) for v in mu_full.tolist()),
            scaler_scale=tuple(float(v) for v in sd_full.tolist()),
            coef=tuple(float(v) for v in clf_final.coef_[0].tolist()),
            intercept=float(clf_final.intercept_[0]),
            logit_train_mean=tr_mu,
            logit_train_std=tr_sd,
        )
        return Success((fitted_model, cal_final))

    def _predict(
        test_cohort: MultiOmicCohort,
        model: FittedSupervisedPanelModel,
        cal: CalibrationParams,
    ) -> Result[PredictionResult, str]:
        def _project_panel(
            pair: tuple[list[str], npt.NDArray[np.float64]],
        ) -> PredictionResult:
            sids, x_te = pair
            mu_arr = np.asarray(model.scaler_mean, dtype=np.float64)
            sd_arr = np.maximum(np.asarray(model.scaler_scale, dtype=np.float64), 1e-6)
            beta = np.asarray(model.coef, dtype=np.float64)
            x_std = (x_te - mu_arr) / sd_arr
            te_logits = x_std @ beta + model.intercept
            te_logits_z = (te_logits - model.logit_train_mean) / max(model.logit_train_std, 1e-6)
            return build_calibrated_prediction_result(
                predictor_name=predictor_name,
                category=category,
                sample_ids=sids,
                raw_scores=te_logits_z.tolist(),
                calibration=cal,
            )

        return _extract_panel_features(test_cohort, dedup_genes, model.include_tmb).map(_project_panel)

    return ClassifierSpec(
        predictor_name=predictor_name,
        category=category,
        required_modality=modality,
        required_genes=frozenset(dedup_genes),
        fit_fn=_fit,
        predict_fn=_predict,
        model_type=FittedSupervisedPanelModel,
    )


def build_supervised_panel_classifiers() -> tuple[ClassifierSpec[FittedSupervisedPanelModel], ...]:
    """Build supervised L2-regularized LogisticRegression variants of curated multi-gene TME panels."""
    tide_all = (
        *CTL_GENES,
        *CAF_EXCLUSION_GENES,
        *MDSC_EXCLUSION_GENES,
        *TAM_M2_EXCLUSION_GENES,
    )
    mcp_all = tuple(dict.fromkeys(g for m_genes in MCP_MARKERS.values() for g in m_genes))
    cristescu_all = (*CRISTESCU_GEP_WEIGHTS.keys(), "PSMB9")

    return (
        make_supervised_gene_panel_classifier("Supervised_Ayers_GEP", tuple(AYERS_T_CELL_INFLAMED_GEP.genes)),
        make_supervised_gene_panel_classifier("Supervised_Cristescu_GEP", cristescu_all),
        make_supervised_gene_panel_classifier("Supervised_Davoli_CIS", DAVOLI_CIS_GENES),
        make_supervised_gene_panel_classifier("Supervised_Fehrenbacher_Teff", FEHRENBACHER_TEFF_GENES),
        make_supervised_gene_panel_classifier("Supervised_Ayers_IFNG_6", AYERS_IFNG6_GENES),
        make_supervised_gene_panel_classifier("Supervised_Jiang_CTLs", JIANG_CTLS_GENES),
        make_supervised_gene_panel_classifier("Supervised_Messina_CKS", MESSINA_CKS_GENES),
        make_supervised_gene_panel_classifier("Supervised_Wu_MIAS", WU_MIAS_GENES),
        make_supervised_gene_panel_classifier("Supervised_Roh_IS", ROH_IS_GENES),
        make_supervised_gene_panel_classifier("Supervised_Huang_NRS", HUANG_NRS_GENES),
        make_supervised_gene_panel_classifier("Supervised_IPRES", IPRES_CORE_GENES),
        make_supervised_gene_panel_classifier("Supervised_Nurmik_CAFs", NURMIK_CAFS_GENES),
        make_supervised_gene_panel_classifier("Supervised_TIDE_Panel", tide_all, category=PredictorCategory.SYSTEMS_MODEL),
        make_supervised_gene_panel_classifier("Supervised_MCP_Lineages", mcp_all, category=PredictorCategory.CELL_DECONVOLUTION),
        make_supervised_gene_panel_classifier(
            "Supervised_Ayers_GEP_TMB",
            tuple(AYERS_T_CELL_INFLAMED_GEP.genes),
            category=PredictorCategory.COMPOSITE_SYNERGY,
            include_tmb=True,
        ),
    )
