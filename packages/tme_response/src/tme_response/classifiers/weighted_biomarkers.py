"""Multi-learner weighted biomarker classifiers (`L2`, `ElasticNet`, and `RandomForest`).

Provides strict zero-leakage out-of-sample `ClassifierSpec` builders across all 25 multi-feature
published biomarkers, 2 Simple Competitor panels (`Simple_RNA_Panel`, `Simple_MultiOmic_Panel`),
and `Consensus-Meta42` single-cell deconvolution:
  1. Dense L2 Logistic (`Supervised_<Panel>`): smooth shrinkage across all panel features.
  2. Sparse L1/ElasticNet (`ElasticNet_<Panel>`): automatic gene/feature selection + shrinkage (`saga`).
  3. Non-Linear Random Forest (`RF_<Panel>`): shallow regularized trees capturing gene x gene and
     DNA x RNA interactions, mapped via OOF log-odds into `CalibrationParams`.
"""

from __future__ import annotations

from typing import Callable, Final, Literal, Mapping, Sequence, assert_never
import warnings
import numpy as np
import numpy.typing as npt
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success
from sklearn.ensemble import RandomForestClassifier  # type: ignore[import-untyped]
from sklearn.linear_model import LogisticRegression  # type: ignore[import-untyped]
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
    CD8_DUO_GENES,
    CRISTESCU_GEP_WEIGHTS,
    DAVOLI_CIS_GENES,
    FEHRENBACHER_TEFF_GENES,
    FREEMAN_PGM_GENES,
    GENEBIO_TARGET_GENES,
    HUANG_NRS_GENES,
    JIANG_CTLS_GENES,
    JIANG_TAMS_GENES,
    JIANG_TEXH_GENES,
    KONG_NETBIO_PD1_GENES,
    MESSINA_CKS_GENES,
    NURMIK_CAFS_GENES,
    ROH_IS_GENES,
    WU_MIAS_GENES,
)
from ..signatures.impres import IMPRES_PAIRS
from ..signatures.ipres import IPRES_CORE_GENES
from ..types import PredictorCategory
from .deconvolution import (
    DECONV_PREDICTOR_ID,
    SHARED_SUPERVISED_C_GRID,
    DeconvClassifierResources,
    FittedDeconvPlatformStats,
    _build_deconv_sample_map,
    _deconvolve_cohort_with_frozen_stats,
    _fit_and_deconvolve_training_cohorts,
    _fractions_to_pointwise_features,
    _lookup_cached_fractions,
    fit_l2_logistic_model,
    prepare_symmetric_scaler_and_weights,
)
from .protocol import (
    BiomarkerClassifier,
    CalibrationParams,
    ClassifierSpec,
    ModalityRequirement,
    build_calibrated_prediction_result,
    fit_calibration_head,
)
from .supervised_panels import (
    FittedSupervisedPanelModel,
    build_supervised_panel_classifiers,
)

PanelFeatureMode = Literal["rna", "rna_tmb", "impres_pairs", "rna_ap_mutations"]
WeightLearnerKind = Literal["l2", "elasticnet", "rf"]

ELASTICNET_GRID: Final[tuple[tuple[float, float], ...]] = (
    (0.5, 0.08),
    (0.5, 0.25),
    (0.5, 0.80),
    (0.5, 2.00),
    (1.0, 0.15),
    (1.0, 0.50),
    (1.0, 1.50),
)

RF_PARAM_GRID: Final[tuple[tuple[int, int], ...]] = (
    (2, 4),
    (2, 8),
    (4, 3),
    (4, 7),
)

AP_GATING_GENES: Final[tuple[str, ...]] = ("B2M", "JAK1", "JAK2")
SIMPLE_PANEL_GENES: Final[tuple[str, ...]] = (
    "CD274",
    "PDCD1",
    "CD8A",
    "CXCL9",
    "GZMA",
    "PRF1",
)
ELASTICNET_DECONV_ID: Final[str] = "ElasticNet_Deconvolution_Meta42"
RF_DECONV_ID: Final[str] = "RF_Deconvolution_Meta42"


class BiomarkerPanelDefinition(BaseModel):
    """Immutable specification of a multi-feature biomarker's genes, modality, and base IDs."""

    model_config = ConfigDict(frozen=True)

    panel_id: str
    genes: tuple[str, ...]
    feature_mode: PanelFeatureMode = "rna"
    category: PredictorCategory = PredictorCategory.SIGNATURE
    base_predictor_names: tuple[str, ...] = ()
    in_legacy_supervised_15: bool = False


class FittedElasticNetPanelModel(BaseModel):
    """Frozen sparse L1/ElasticNet model weights, selected penalties, and training logit scale."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    feature_names: tuple[str, ...]
    scaler_mean: tuple[float, ...]
    scaler_scale: tuple[float, ...]
    coef: tuple[float, ...]
    intercept: float
    l1_ratio: float
    best_c: float
    n_nonzero: int
    logit_train_mean: float
    logit_train_std: float
    platform_stats: Maybe[FittedDeconvPlatformStats] = Nothing


class FittedRandomForestPanelModel(BaseModel):
    """Frozen Random Forest ensemble, feature importances, and training log-odds scale."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    feature_names: tuple[str, ...]
    estimator: RandomForestClassifier
    max_depth: int
    min_samples_leaf: int
    feature_importances: tuple[float, ...]
    logit_train_mean: float
    logit_train_std: float
    platform_stats: Maybe[FittedDeconvPlatformStats] = Nothing


def _build_canonical_panel_definitions() -> tuple[BiomarkerPanelDefinition, ...]:
    """Construct all 27 multi-feature biomarker panel definitions (2 simple + 25 published)."""
    tide_all = tuple(dict.fromkeys((
        *CTL_GENES,
        *CAF_EXCLUSION_GENES,
        *MDSC_EXCLUSION_GENES,
        *TAM_M2_EXCLUSION_GENES,
    )))
    mcp_all = tuple(dict.fromkeys(g for m_genes in MCP_MARKERS.values() for g in m_genes))
    cristescu_all = tuple(dict.fromkeys((*CRISTESCU_GEP_WEIGHTS.keys(), "PSMB9")))
    impres_genes = tuple(dict.fromkeys(g for pair in IMPRES_PAIRS for g in pair))
    ayers_gep = tuple(AYERS_T_CELL_INFLAMED_GEP.genes)

    return (
        # 1. Simple Competitor Weighted Panels (2)
        BiomarkerPanelDefinition(
            panel_id="Simple_RNA_Panel",
            genes=SIMPLE_PANEL_GENES,
            feature_mode="rna",
            category=PredictorCategory.SIGNATURE,
            base_predictor_names=("Gene_CD274", "Gene_PDCD1", "Gene_CD8A", "Gene_CXCL9", "CYT"),
        ),
        BiomarkerPanelDefinition(
            panel_id="Simple_MultiOmic_Panel",
            genes=SIMPLE_PANEL_GENES,
            feature_mode="rna_tmb",
            category=PredictorCategory.COMPOSITE_SYNERGY,
            base_predictor_names=("TMB_Genomic", "Simple_RNA_Panel"),
        ),
        # 2. Existing 15 Supervised Panels (marked in_legacy_supervised_15=True)
        BiomarkerPanelDefinition(
            panel_id="Ayers_GEP",
            genes=ayers_gep,
            base_predictor_names=("Ayers_GEP",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="Cristescu_GEP",
            genes=cristescu_all,
            base_predictor_names=("Cristescu_GEP",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="Davoli_CIS",
            genes=DAVOLI_CIS_GENES,
            base_predictor_names=("Davoli_CIS",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="Fehrenbacher_Teff",
            genes=FEHRENBACHER_TEFF_GENES,
            base_predictor_names=("Fehrenbacher_Teff",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="Ayers_IFNG_6",
            genes=AYERS_IFNG6_GENES,
            base_predictor_names=("Ayers_IFNG_6",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="Jiang_CTLs",
            genes=JIANG_CTLS_GENES,
            base_predictor_names=("Jiang_CTLs",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="Messina_CKS",
            genes=MESSINA_CKS_GENES,
            base_predictor_names=("Messina_CKS",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="Wu_MIAS",
            genes=WU_MIAS_GENES,
            base_predictor_names=("Wu_MIAS",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="Roh_IS",
            genes=ROH_IS_GENES,
            base_predictor_names=("Roh_IS",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="Huang_NRS",
            genes=HUANG_NRS_GENES,
            base_predictor_names=("Huang_NRS",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="IPRES",
            genes=IPRES_CORE_GENES,
            base_predictor_names=("IPRES_Inverted",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="Nurmik_CAFs",
            genes=NURMIK_CAFS_GENES,
            base_predictor_names=("Nurmik_CAFs_Inverted",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="TIDE_Panel",
            genes=tide_all,
            category=PredictorCategory.SYSTEMS_MODEL,
            base_predictor_names=("TIDE_Inverted",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="MCP_Lineages",
            genes=mcp_all,
            category=PredictorCategory.CELL_DECONVOLUTION,
            base_predictor_names=("MCP_CD8_T_cells",),
            in_legacy_supervised_15=True,
        ),
        BiomarkerPanelDefinition(
            panel_id="Ayers_GEP_TMB",
            genes=ayers_gep,
            feature_mode="rna_tmb",
            category=PredictorCategory.COMPOSITE_SYNERGY,
            base_predictor_names=("Composite_Ayers_GEP_TMB",),
            in_legacy_supervised_15=True,
        ),
        # 3. Remaining 10 Multi-Feature Published Biomarkers
        BiomarkerPanelDefinition(
            panel_id="CYT",
            genes=("GZMA", "PRF1"),
            base_predictor_names=("CYT",),
        ),
        BiomarkerPanelDefinition(
            panel_id="CD8_Duo",
            genes=CD8_DUO_GENES,
            base_predictor_names=("Gene_CD8_Duo", "MCP_CD8_T_cells"),
        ),
        BiomarkerPanelDefinition(
            panel_id="Freeman_PGM",
            genes=FREEMAN_PGM_GENES,
            base_predictor_names=("Freeman_PGM",),
        ),
        BiomarkerPanelDefinition(
            panel_id="GeneBio_TargetComposite",
            genes=GENEBIO_TARGET_GENES,
            base_predictor_names=("GeneBio_TargetComposite",),
        ),
        BiomarkerPanelDefinition(
            panel_id="IMPRES",
            genes=impres_genes,
            feature_mode="impres_pairs",
            base_predictor_names=("IMPRES",),
        ),
        BiomarkerPanelDefinition(
            panel_id="Jiang_TAMs",
            genes=JIANG_TAMS_GENES,
            base_predictor_names=("Jiang_TAMs_Inverted",),
        ),
        BiomarkerPanelDefinition(
            panel_id="Jiang_Texh",
            genes=JIANG_TEXH_GENES,
            base_predictor_names=("Jiang_Texh",),
        ),
        BiomarkerPanelDefinition(
            panel_id="Kong_NetBio_PD1",
            genes=KONG_NETBIO_PD1_GENES,
            base_predictor_names=("Kong_NetBio_PD1",),
        ),
        BiomarkerPanelDefinition(
            panel_id="CXCL9_TMB",
            genes=("CXCL9",),
            feature_mode="rna_tmb",
            category=PredictorCategory.COMPOSITE_SYNERGY,
            base_predictor_names=("Composite_Gene_CXCL9_TMB",),
        ),
        BiomarkerPanelDefinition(
            panel_id="CXCL9_AP_Gated",
            genes=("CXCL9",),
            feature_mode="rna_ap_mutations",
            category=PredictorCategory.COMPOSITE_SYNERGY,
            base_predictor_names=("Gene_CXCL9_AP_Gated",),
        ),
    )


CANONICAL_BIOMARKER_PANELS: Final[tuple[BiomarkerPanelDefinition, ...]] = _build_canonical_panel_definitions()


def _panel_modality(mode: PanelFeatureMode) -> ModalityRequirement:
    match mode:
        case "rna" | "impres_pairs":
            return "rna"
        case "rna_tmb":
            return "rna_tmb"
        case "rna_ap_mutations":
            return "rna_mutations"
        case _ as unreachable:
            assert_never(unreachable)


def _panel_feature_names(panel: BiomarkerPanelDefinition) -> tuple[str, ...]:
    dedup = tuple(dict.fromkeys(panel.genes))
    rel = tuple(f"{g}_rel" for g in dedup)
    match panel.feature_mode:
        case "rna":
            return (*dedup, *rel)
        case "rna_tmb":
            return (*dedup, *rel, "log10_TMB")
        case "impres_pairs":
            pair_diff = tuple(f"{a}_minus_{b}" for a, b in IMPRES_PAIRS)
            pair_gt = tuple(f"{a}_gt_{b}" for a, b in IMPRES_PAIRS)
            return (*dedup, *pair_diff, *pair_gt)
        case "rna_ap_mutations":
            mut_cols = tuple(f"inact_{g}" for g in AP_GATING_GENES)
            return (*dedup, *mut_cols, "any_ap_inact", "cxcl9_intact_ap")
        case _ as unreachable:
            assert_never(unreachable)


def extract_panel_design_matrix(
    cohort: MultiOmicCohort,
    panel: BiomarkerPanelDefinition,
) -> Result[tuple[list[str], npt.NDArray[np.float64]], str]:
    """Extract strictly pointwise per-sample features for a `BiomarkerPanelDefinition`."""
    if cohort.expression_tpm.is_empty():
        return Failure(f"Cohort '{cohort.cohort_id}' has empty expression matrix.")

    dedup = tuple(dict.fromkeys(panel.genes))
    cols = set(cohort.expression_tpm.columns)
    if not any(g in cols for g in dedup):
        return Failure(f"None of panel '{panel.panel_id}' genes present in '{cohort.cohort_id}'.")

    expr_df = cohort.expression_tpm.select(
        ["sample_id", *dedup]
        if all(g in cols for g in dedup)
        else [
            pl.col("sample_id"),
            *(pl.col(g) if g in cols else pl.lit(0.0).alias(g) for g in dedup),
        ]
    )

    match panel.feature_mode:
        case "rna":
            sids = expr_df["sample_id"].to_list()
            g_mat = np.nan_to_num(
                np.log2(np.clip(expr_df.select(list(dedup)).to_numpy().astype(np.float64), 0.0, None) + 1.0),
                nan=0.0,
            )
            g_rel = g_mat - np.mean(g_mat, axis=1, keepdims=True)
            return Success((sids, np.hstack([g_mat, g_rel])))

        case "rna_tmb":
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
                        np.log2(np.clip(joined.select(list(dedup)).to_numpy().astype(np.float64), 0.0, None) + 1.0),
                        nan=0.0,
                    )
                    g_rel = g_mat - np.mean(g_mat, axis=1, keepdims=True)
                    t_vec = np.nan_to_num(
                        np.log10(np.clip(joined["tmb_per_mb"].to_numpy().astype(np.float64), 0.0, None) + 1.0).reshape(
                            -1, 1
                        ),
                        nan=0.0,
                    )
                    return Success((sids, np.hstack([g_mat, g_rel, t_vec])))
                case _:
                    return Failure(f"Cohort '{cohort.cohort_id}' lacks TMB scores.")

        case "impres_pairs":
            sids = expr_df["sample_id"].to_list()
            g_idx = {g: idx for idx, g in enumerate(dedup)}
            raw_tpm = np.clip(
                np.nan_to_num(expr_df.select(list(dedup)).to_numpy().astype(np.float64), nan=0.0),
                0.0,
                None,
            )
            g_log = np.log2(raw_tpm + 1.0)
            diffs: list[npt.NDArray[np.float64]] = []
            indicators: list[npt.NDArray[np.float64]] = []
            for ga, gb in IMPRES_PAIRS:
                ia, ib = g_idx[ga], g_idx[gb]
                diffs.append(g_log[:, ia] - g_log[:, ib])
                indicators.append((raw_tpm[:, ia] > raw_tpm[:, ib]).astype(np.float64))
            return Success((sids, np.hstack([g_log, np.column_stack(diffs), np.column_stack(indicators)])))

        case "rna_ap_mutations":
            match cohort.driver_mutations:
                case Some(drv_df):
                    sids = expr_df["sample_id"].to_list()
                    g_mat = np.nan_to_num(
                        np.log2(np.clip(expr_df.select(list(dedup)).to_numpy().astype(np.float64), 0.0, None) + 1.0),
                        nan=0.0,
                    )
                    inact_sub = (
                        drv_df.filter(
                            pl.col("gene").is_in(list(AP_GATING_GENES)) & (pl.col("is_inactivating") == True)
                        )
                        if not drv_df.is_empty() and {"gene", "is_inactivating", "sample_id"}.issubset(set(drv_df.columns))
                        else pl.DataFrame({"sample_id": [], "gene": []})
                    )
                    mut_cols_list: list[npt.NDArray[np.float64]] = []
                    for ap_gene in AP_GATING_GENES:
                        s_mut = (
                            set(inact_sub.filter(pl.col("gene") == ap_gene)["sample_id"].to_list())
                            if not inact_sub.is_empty()
                            else set()
                        )
                        mut_cols_list.append(
                            np.asarray([1.0 if sid in s_mut else 0.0 for sid in sids], dtype=np.float64)
                        )
                    mut_mat = np.column_stack(mut_cols_list)
                    any_inact = (np.sum(mut_mat, axis=1, keepdims=True) > 0.0).astype(np.float64)
                    intact_inter = g_mat[:, :1] * (1.0 - any_inact)
                    return Success((sids, np.hstack([g_mat, mut_mat, any_inact, intact_inter])))
                case _:
                    return Failure(f"Cohort '{cohort.cohort_id}' lacks driver mutation annotations.")

        case _ as unreachable:
            assert_never(unreachable)


def _stack_labeled_cohorts(
    train_cohorts: Sequence[MultiOmicCohort],
    extractor: Callable[[MultiOmicCohort], Result[tuple[list[str], npt.NDArray[np.float64]], str]],
) -> Result[tuple[npt.NDArray[np.float64], npt.NDArray[np.int32], npt.NDArray[np.int32]], str]:
    """Assemble `(x_tr, y_tr, g_tr)` across training cohorts for inner CV & fitting."""
    x_blocks: list[npt.NDArray[np.float64]] = []
    y_blocks: list[npt.NDArray[np.int32]] = []
    g_blocks: list[npt.NDArray[np.int32]] = []
    group_map: dict[str, int] = {}

    for tc in train_cohorts:
        match extractor(tc):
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
                keep = [i for i, sid in enumerate(sids) if sid in y_lookup]
                if not keep:
                    continue
                x_blocks.append(x_mat[keep])
                y_blocks.append(np.asarray([int(round(float(y_lookup[sids[i]]))) for i in keep], dtype=np.int32))
                g_ids: list[int] = []
                for i in keep:
                    g_name = str(src_lookup.get(sids[i], tc.cohort_id))
                    if g_name not in group_map:
                        group_map[g_name] = len(group_map)
                    g_ids.append(group_map[g_name])
                g_blocks.append(np.asarray(g_ids, dtype=np.int32))

    if not x_blocks:
        return Failure("No valid labeled training samples found.")
    x_tr = np.vstack(x_blocks)
    y_tr = np.concatenate(y_blocks)
    g_tr = np.concatenate(g_blocks)
    n_pos = int(np.sum(y_tr == 1))
    n_neg = int(np.sum(y_tr == 0))
    if n_pos < 2 or n_neg < 2:
        return Failure(f"Insufficient binary class counts ({n_pos}+ / {n_neg}-).")
    return Success((x_tr, y_tr, g_tr))


def _score_inner_oof_auc(
    y_tr: npt.NDArray[np.int32],
    g_tr: npt.NDArray[np.int32],
    oof_covered: npt.NDArray[np.bool_],
    cand_scores: npt.NDArray[np.float64],
    is_multi_cohort: bool,
) -> float:
    uniq_groups = np.unique(g_tr)
    if is_multi_cohort:
        g_aucs = [
            float(roc_auc_score(y_tr[(g_tr == gid) & oof_covered], cand_scores[(g_tr == gid) & oof_covered]))
            for gid in uniq_groups
            if len(np.unique(y_tr[(g_tr == gid) & oof_covered])) == 2
        ]
        return float(np.mean(g_aucs)) if g_aucs else 0.5
    return float(roc_auc_score(y_tr[oof_covered], cand_scores[oof_covered]))


def _fit_elasticnet_logistic(
    x_std: npt.NDArray[np.float64],
    y_tr: npt.NDArray[np.int32],
    l1_ratio: float,
    c_val: float,
    weights_maybe: Maybe[npt.NDArray[np.float64]],
    seed: int,
) -> LogisticRegression:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        match weights_maybe:
            case Some(w_arr):
                clf = LogisticRegression(
                    C=c_val,
                    l1_ratio=l1_ratio,
                    solver="saga",
                    tol=1e-3,
                    max_iter=350,
                    random_state=seed,
                )
                clf.fit(x_std, y_tr, sample_weight=w_arr)
                return clf
            case _:
                clf = LogisticRegression(
                    C=c_val,
                    l1_ratio=l1_ratio,
                    solver="saga",
                    class_weight="balanced",
                    tol=1e-3,
                    max_iter=350,
                    random_state=seed,
                )
                clf.fit(x_std, y_tr)
                return clf


def _fit_elasticnet_core(
    x_tr: npt.NDArray[np.float64],
    y_tr: npt.NDArray[np.int32],
    g_tr: npt.NDArray[np.int32],
    feat_names: tuple[str, ...],
    platform_stats: Maybe[FittedDeconvPlatformStats],
    seed: int = 42,
) -> tuple[FittedElasticNetPanelModel, CalibrationParams]:
    uniq_groups = np.unique(g_tr)
    n_pos = int(np.sum(y_tr == 1))
    n_neg = int(np.sum(y_tr == 0))
    is_multi_cohort = len(uniq_groups) >= 2
    weight_opts = (False, True) if is_multi_cohort else (False,)

    best_l1 = 0.5
    best_c = 0.25
    best_cbw = is_multi_cohort
    best_oof: Maybe[npt.NDArray[np.float64]] = Nothing

    if len(y_tr) >= 12 and n_pos >= 3 and n_neg >= 3:
        oof_map: dict[tuple[bool, float, float], npt.NDArray[np.float64]] = {
            (cbw, l1_r, cv): np.zeros(len(y_tr), dtype=np.float64)
            for cbw in weight_opts
            for l1_r, cv in ELASTICNET_GRID
        }
        oof_covered = np.zeros(len(y_tr), dtype=bool)
        splits = (
            list(GroupKFold(n_splits=min(len(uniq_groups), 8)).split(x_tr, y_tr, g_tr))
            if is_multi_cohort
            else list(StratifiedKFold(n_splits=min(3, n_pos, n_neg), shuffle=True, random_state=seed).split(x_tr, y_tr))
        )

        for itr, iva in splits:
            if len(np.unique(y_tr[itr])) < 2:
                continue
            oof_covered[iva] = True
            for cbw in weight_opts:
                xi_std, mu_i, sd_i, wi_m = prepare_symmetric_scaler_and_weights(
                    x_tr[itr], y_tr[itr], g_tr[itr], cbw
                )
                xva_std = (x_tr[iva] - mu_i) / sd_i
                for l1_r, cv in ELASTICNET_GRID:
                    clf_i = _fit_elasticnet_logistic(xi_std, y_tr[itr], l1_r, cv, wi_m, seed)
                    ltr = clf_i.decision_function(xi_std)
                    lva = clf_i.decision_function(xva_std)
                    oof_map[(cbw, l1_r, cv)][iva] = (lva - float(np.mean(ltr))) / max(float(np.std(ltr)), 1e-6)

        if int(np.sum(oof_covered)) >= 8 and len(np.unique(y_tr[oof_covered])) == 2:
            best_auc = -1.0
            for cbw in weight_opts:
                for l1_r, cv in ELASTICNET_GRID:
                    cand = oof_map[(cbw, l1_r, cv)]
                    if float(np.std(cand[oof_covered])) <= 1e-8:
                        continue
                    score_i = _score_inner_oof_auc(y_tr, g_tr, oof_covered, cand, is_multi_cohort)
                    if score_i > best_auc:
                        best_auc = score_i
                        best_cbw = cbw
                        best_l1 = l1_r
                        best_c = cv
                        best_oof = Some(cand[oof_covered])

    x_full_std, mu_full, sd_full, w_full_m = prepare_symmetric_scaler_and_weights(
        x_tr, y_tr, g_tr, best_cbw
    )
    clf_final = _fit_elasticnet_logistic(x_full_std, y_tr, best_l1, best_c, w_full_m, seed)
    # Guard small training splits against complete L1 zeroing
    if int(np.sum(np.abs(clf_final.coef_[0]) > 1e-8)) == 0:
        for fallback_l1, fallback_c in ((0.5, 2.5), (0.2, 3.0), (0.0, 0.25)):
            clf_try = _fit_elasticnet_logistic(x_full_std, y_tr, fallback_l1, fallback_c, w_full_m, seed)
            if int(np.sum(np.abs(clf_try.coef_[0]) > 1e-8)) > 0:
                clf_final = clf_try
                best_l1 = fallback_l1
                best_c = fallback_c
                break

    coef_vec = clf_final.coef_[0]
    tr_logits = clf_final.decision_function(x_full_std)
    tr_mu = float(np.mean(tr_logits))
    tr_sd = max(float(np.std(tr_logits)), 1e-6)
    tr_logits_z = (tr_logits - tr_mu) / tr_sd

    cal_source = best_oof.unwrap() if (isinstance(best_oof, Some) and len(best_oof.unwrap()) == len(y_tr)) else tr_logits_z
    cal = fit_calibration_head(y_tr.astype(np.float64).tolist(), cal_source.tolist())

    model = FittedElasticNetPanelModel(
        feature_names=feat_names,
        scaler_mean=tuple(float(v) for v in mu_full.tolist()),
        scaler_scale=tuple(float(v) for v in sd_full.tolist()),
        coef=tuple(float(v) for v in coef_vec.tolist()),
        intercept=float(clf_final.intercept_[0]),
        l1_ratio=best_l1,
        best_c=best_c,
        n_nonzero=int(np.sum(np.abs(coef_vec) > 1e-8)),
        logit_train_mean=tr_mu,
        logit_train_std=tr_sd,
        platform_stats=platform_stats,
    )
    return (model, cal)


def _probs_to_log_odds(probs: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    clipped = np.clip(probs, 1e-4, 1.0 - 1e-4)
    return np.log(clipped / (1.0 - clipped))


def _fit_rf_estimator(
    x_mat: npt.NDArray[np.float64],
    y_tr: npt.NDArray[np.int32],
    max_depth: int,
    min_samples_leaf: int,
    n_estimators: int,
    weights_maybe: Maybe[npt.NDArray[np.float64]],
    seed: int,
) -> RandomForestClassifier:
    eff_leaf = max(1, min(min_samples_leaf, len(y_tr) // 4))
    match weights_maybe:
        case Some(w_arr):
            rf = RandomForestClassifier(
                n_estimators=n_estimators,
                max_depth=max_depth,
                min_samples_leaf=eff_leaf,
                max_features="sqrt",
                random_state=seed,
                n_jobs=1,
            )
            rf.fit(x_mat, y_tr, sample_weight=w_arr)
            return rf
        case _:
            rf = RandomForestClassifier(
                n_estimators=n_estimators,
                max_depth=max_depth,
                min_samples_leaf=eff_leaf,
                max_features="sqrt",
                class_weight="balanced_subsample",
                random_state=seed,
                n_jobs=1,
            )
            rf.fit(x_mat, y_tr)
            return rf


def _fit_random_forest_core(
    x_tr: npt.NDArray[np.float64],
    y_tr: npt.NDArray[np.int32],
    g_tr: npt.NDArray[np.int32],
    feat_names: tuple[str, ...],
    platform_stats: Maybe[FittedDeconvPlatformStats],
    seed: int = 42,
) -> tuple[FittedRandomForestPanelModel, CalibrationParams]:
    uniq_groups = np.unique(g_tr)
    n_pos = int(np.sum(y_tr == 1))
    n_neg = int(np.sum(y_tr == 0))
    is_multi_cohort = len(uniq_groups) >= 2
    weight_opts = (False, True) if is_multi_cohort else (False,)

    best_depth = 2
    best_leaf = 4
    best_cbw = is_multi_cohort
    best_oof: Maybe[npt.NDArray[np.float64]] = Nothing

    if len(y_tr) >= 12 and n_pos >= 3 and n_neg >= 3:
        oof_map: dict[tuple[bool, int, int], npt.NDArray[np.float64]] = {
            (cbw, dp, lf): np.zeros(len(y_tr), dtype=np.float64)
            for cbw in weight_opts
            for dp, lf in RF_PARAM_GRID
        }
        oof_covered = np.zeros(len(y_tr), dtype=bool)
        splits = (
            list(GroupKFold(n_splits=min(len(uniq_groups), 8)).split(x_tr, y_tr, g_tr))
            if is_multi_cohort
            else list(StratifiedKFold(n_splits=min(3, n_pos, n_neg), shuffle=True, random_state=seed).split(x_tr, y_tr))
        )

        for itr, iva in splits:
            if len(np.unique(y_tr[itr])) < 2:
                continue
            oof_covered[iva] = True
            for cbw in weight_opts:
                _, _, _, wi_m = prepare_symmetric_scaler_and_weights(
                    x_tr[itr], y_tr[itr], g_tr[itr], cbw
                )
                for dp, lf in RF_PARAM_GRID:
                    rf_i = _fit_rf_estimator(x_tr[itr], y_tr[itr], dp, lf, 60, wi_m, seed)
                    ptr = _probs_to_log_odds(rf_i.predict_proba(x_tr[itr])[:, 1])
                    pva = _probs_to_log_odds(rf_i.predict_proba(x_tr[iva])[:, 1])
                    oof_map[(cbw, dp, lf)][iva] = (pva - float(np.mean(ptr))) / max(float(np.std(ptr)), 1e-6)

        if int(np.sum(oof_covered)) >= 8 and len(np.unique(y_tr[oof_covered])) == 2:
            best_auc = -1.0
            for cbw in weight_opts:
                for dp, lf in RF_PARAM_GRID:
                    cand = oof_map[(cbw, dp, lf)]
                    score_i = _score_inner_oof_auc(y_tr, g_tr, oof_covered, cand, is_multi_cohort)
                    if score_i > best_auc:
                        best_auc = score_i
                        best_cbw = cbw
                        best_depth = dp
                        best_leaf = lf
                        best_oof = Some(cand[oof_covered])

    _, _, _, w_full_m = prepare_symmetric_scaler_and_weights(x_tr, y_tr, g_tr, best_cbw)
    rf_final = _fit_rf_estimator(x_tr, y_tr, best_depth, best_leaf, 150, w_full_m, seed)
    tr_logits = _probs_to_log_odds(rf_final.predict_proba(x_tr)[:, 1])
    tr_mu = float(np.mean(tr_logits))
    tr_sd = max(float(np.std(tr_logits)), 1e-6)
    tr_logits_z = (tr_logits - tr_mu) / tr_sd

    cal_source = best_oof.unwrap() if (isinstance(best_oof, Some) and len(best_oof.unwrap()) == len(y_tr)) else tr_logits_z
    cal = fit_calibration_head(y_tr.astype(np.float64).tolist(), cal_source.tolist())

    model = FittedRandomForestPanelModel(
        feature_names=feat_names,
        estimator=rf_final,
        max_depth=best_depth,
        min_samples_leaf=best_leaf,
        feature_importances=tuple(float(v) for v in rf_final.feature_importances_.tolist()),
        logit_train_mean=tr_mu,
        logit_train_std=tr_sd,
        platform_stats=platform_stats,
    )
    return (model, cal)


def make_l2_biomarker_panel_classifier(
    panel: BiomarkerPanelDefinition,
    predictor_name: str = "",
    c_grid: tuple[float, ...] = SHARED_SUPERVISED_C_GRID,
    seed: int = 42,
) -> ClassifierSpec[FittedSupervisedPanelModel]:
    """Build a dense L2-regularized LogisticRegression classifier over any `BiomarkerPanelDefinition`."""
    pred_id = predictor_name or f"Supervised_{panel.panel_id}"
    modality = _panel_modality(panel.feature_mode)
    feat_names = _panel_feature_names(panel)
    req_genes = frozenset(dict.fromkeys(panel.genes))

    def _fit(
        train_cohorts: Sequence[MultiOmicCohort],
    ) -> Result[tuple[FittedSupervisedPanelModel, CalibrationParams], str]:
        if not train_cohorts:
            return Failure(f"Cannot fit '{pred_id}' on empty training cohorts.")

        match _stack_labeled_cohorts(train_cohorts, lambda c: extract_panel_design_matrix(c, panel)):
            case Failure(err):
                return Failure(f"'{pred_id}': {err}")
            case Success((x_tr, y_tr, g_tr)):
                pass

        uniq_groups = np.unique(g_tr)
        n_pos = int(np.sum(y_tr == 1))
        n_neg = int(np.sum(y_tr == 0))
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
            splits = (
                list(GroupKFold(n_splits=min(len(uniq_groups), 8)).split(x_tr, y_tr, g_tr))
                if is_multi_cohort
                else list(StratifiedKFold(n_splits=min(3, n_pos, n_neg), shuffle=True, random_state=seed).split(x_tr, y_tr))
            )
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
                        score_i = _score_inner_oof_auc(y_tr, g_tr, oof_covered, cand, is_multi_cohort)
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

        cal_source = best_oof.unwrap() if (isinstance(best_oof, Some) and len(best_oof.unwrap()) == len(y_tr)) else tr_logits_z
        cal = fit_calibration_head(y_tr.astype(np.float64).tolist(), cal_source.tolist())
        fitted = FittedSupervisedPanelModel(
            feature_names=feat_names,
            include_tmb=panel.feature_mode == "rna_tmb",
            scaler_mean=tuple(float(v) for v in mu_full.tolist()),
            scaler_scale=tuple(float(v) for v in sd_full.tolist()),
            coef=tuple(float(v) for v in clf_final.coef_[0].tolist()),
            intercept=float(clf_final.intercept_[0]),
            logit_train_mean=tr_mu,
            logit_train_std=tr_sd,
        )
        return Success((fitted, cal))

    def _predict(
        test_cohort: MultiOmicCohort,
        model: FittedSupervisedPanelModel,
        cal: CalibrationParams,
    ) -> Result[PredictionResult, str]:
        mu_arr = np.asarray(model.scaler_mean, dtype=np.float64)
        sd_arr = np.maximum(np.asarray(model.scaler_scale, dtype=np.float64), 1e-6)
        beta = np.asarray(model.coef, dtype=np.float64)

        def _project(pair: tuple[list[str], npt.NDArray[np.float64]]) -> PredictionResult:
            sids, x_te = pair
            te_logits = ((x_te - mu_arr) / sd_arr) @ beta + model.intercept
            te_z = (te_logits - model.logit_train_mean) / max(model.logit_train_std, 1e-6)
            return build_calibrated_prediction_result(pred_id, panel.category, sids, te_z.tolist(), cal)

        return extract_panel_design_matrix(test_cohort, panel).map(_project)

    return ClassifierSpec(
        predictor_name=pred_id,
        category=panel.category,
        required_modality=modality,
        required_genes=req_genes,
        fit_fn=_fit,
        predict_fn=_predict,
        model_type=FittedSupervisedPanelModel,
    )


def make_elasticnet_biomarker_panel_classifier(
    panel: BiomarkerPanelDefinition,
    predictor_name: str = "",
    seed: int = 42,
) -> ClassifierSpec[FittedElasticNetPanelModel]:
    """Build a sparse L1/ElasticNet classifier over any `BiomarkerPanelDefinition`."""
    pred_id = predictor_name or f"ElasticNet_{panel.panel_id}"
    modality = _panel_modality(panel.feature_mode)
    feat_names = _panel_feature_names(panel)
    req_genes = frozenset(dict.fromkeys(panel.genes))

    def _fit(
        train_cohorts: Sequence[MultiOmicCohort],
    ) -> Result[tuple[FittedElasticNetPanelModel, CalibrationParams], str]:
        if not train_cohorts:
            return Failure(f"Cannot fit '{pred_id}' on empty training cohorts.")
        return _stack_labeled_cohorts(
            train_cohorts, lambda c: extract_panel_design_matrix(c, panel)
        ).map(lambda tup: _fit_elasticnet_core(tup[0], tup[1], tup[2], feat_names, Nothing, seed=seed))

    def _predict(
        test_cohort: MultiOmicCohort,
        model: FittedElasticNetPanelModel,
        cal: CalibrationParams,
    ) -> Result[PredictionResult, str]:
        mu_arr = np.asarray(model.scaler_mean, dtype=np.float64)
        sd_arr = np.maximum(np.asarray(model.scaler_scale, dtype=np.float64), 1e-6)
        beta = np.asarray(model.coef, dtype=np.float64)

        def _project(pair: tuple[list[str], npt.NDArray[np.float64]]) -> PredictionResult:
            sids, x_te = pair
            te_logits = ((x_te - mu_arr) / sd_arr) @ beta + model.intercept
            te_z = (te_logits - model.logit_train_mean) / max(model.logit_train_std, 1e-6)
            return build_calibrated_prediction_result(pred_id, panel.category, sids, te_z.tolist(), cal)

        return extract_panel_design_matrix(test_cohort, panel).map(_project)

    return ClassifierSpec(
        predictor_name=pred_id,
        category=panel.category,
        required_modality=modality,
        required_genes=req_genes,
        fit_fn=_fit,
        predict_fn=_predict,
        model_type=FittedElasticNetPanelModel,
    )


def make_random_forest_biomarker_panel_classifier(
    panel: BiomarkerPanelDefinition,
    predictor_name: str = "",
    seed: int = 42,
) -> ClassifierSpec[FittedRandomForestPanelModel]:
    """Build a shallow regularized Random Forest classifier over any `BiomarkerPanelDefinition`."""
    pred_id = predictor_name or f"RF_{panel.panel_id}"
    modality = _panel_modality(panel.feature_mode)
    feat_names = _panel_feature_names(panel)
    req_genes = frozenset(dict.fromkeys(panel.genes))

    def _fit(
        train_cohorts: Sequence[MultiOmicCohort],
    ) -> Result[tuple[FittedRandomForestPanelModel, CalibrationParams], str]:
        if not train_cohorts:
            return Failure(f"Cannot fit '{pred_id}' on empty training cohorts.")
        return _stack_labeled_cohorts(
            train_cohorts, lambda c: extract_panel_design_matrix(c, panel)
        ).map(lambda tup: _fit_random_forest_core(tup[0], tup[1], tup[2], feat_names, Nothing, seed=seed))

    def _predict(
        test_cohort: MultiOmicCohort,
        model: FittedRandomForestPanelModel,
        cal: CalibrationParams,
    ) -> Result[PredictionResult, str]:
        def _project(pair: tuple[list[str], npt.NDArray[np.float64]]) -> PredictionResult:
            sids, x_te = pair
            te_probs = model.estimator.predict_proba(x_te)[:, 1]
            te_logits = _probs_to_log_odds(np.asarray(te_probs, dtype=np.float64))
            te_z = (te_logits - model.logit_train_mean) / max(model.logit_train_std, 1e-6)
            return build_calibrated_prediction_result(pred_id, panel.category, sids, te_z.tolist(), cal)

        return extract_panel_design_matrix(test_cohort, panel).map(_project)

    return ClassifierSpec(
        predictor_name=pred_id,
        category=panel.category,
        required_modality=modality,
        required_genes=req_genes,
        fit_fn=_fit,
        predict_fn=_predict,
        model_type=FittedRandomForestPanelModel,
    )


def _deconv_metadata(
    resources: DeconvClassifierResources,
) -> tuple[frozenset[str], ModalityRequirement, Maybe[Mapping[str, frozenset[str]]], tuple[str, ...]]:
    st = resources.state_cols
    feat_names = (
        *tuple(f"{s}_clr" for s in st),
        *tuple(f"{s}_vst" for s in st),
        "sc_clr_prior",
        "antag_clr",
    )
    match resources.reference_matrix:
        case Some(ref_mat):
            return (frozenset(ref_mat.gene_names), "rna", Nothing, feat_names)
        case _:
            return (frozenset(), "deconvolution", Some(_build_deconv_sample_map(resources.fractions_df)), feat_names)


def _prepare_deconv_training_matrix(
    train_cohorts: Sequence[MultiOmicCohort],
    resources: DeconvClassifierResources,
) -> Result[
    tuple[
        npt.NDArray[np.float64],
        npt.NDArray[np.int32],
        npt.NDArray[np.int32],
        Maybe[FittedDeconvPlatformStats],
    ],
    str,
]:
    plat_maybe: Maybe[FittedDeconvPlatformStats] = Nothing
    train_deconv_map: dict[int, tuple[list[str], npt.NDArray[np.float64]]] = {}
    match resources.reference_matrix:
        case Some(ref_mat):
            match _fit_and_deconvolve_training_cohorts(train_cohorts, ref_mat):
                case Failure(err):
                    return Failure(err)
                case Success((p_stats, tr_map)):
                    plat_maybe = Some(p_stats)
                    train_deconv_map = tr_map
        case _:
            pass

    def _extract_tc(tc: MultiOmicCohort) -> Result[tuple[list[str], npt.NDArray[np.float64]], str]:
        if id(tc) in train_deconv_map:
            sids_c, theta_c = train_deconv_map[id(tc)]
            return _fractions_to_pointwise_features(tc, sids_c, theta_c, resources, False).map(
                lambda t: (t[0], t[1])
            )
        match resources.reference_matrix:
            case Some(ref_mat):
                match plat_maybe:
                    case Some(ps):
                        return _deconvolve_cohort_with_frozen_stats(tc, ref_mat, ps).bind(
                            lambda pr: _fractions_to_pointwise_features(tc, pr[0], pr[1], resources, False).map(
                                lambda t: (t[0], t[1])
                            )
                        )
                    case _:
                        return Failure("Missing deconvolution platform stats.")
            case _:
                return _lookup_cached_fractions(tc, resources).bind(
                    lambda pr: _fractions_to_pointwise_features(tc, pr[0], pr[1], resources, False).map(
                        lambda t: (t[0], t[1])
                    )
                )

    return _stack_labeled_cohorts(train_cohorts, _extract_tc).map(
        lambda tup: (tup[0], tup[1], tup[2], plat_maybe)
    )


def _extract_deconv_test_matrix(
    test_cohort: MultiOmicCohort,
    resources: DeconvClassifierResources,
    plat_maybe: Maybe[FittedDeconvPlatformStats],
) -> Result[tuple[list[str], npt.NDArray[np.float64]], str]:
    match resources.reference_matrix:
        case Some(ref_mat):
            match plat_maybe:
                case Some(ps):
                    frac_res = _deconvolve_cohort_with_frozen_stats(test_cohort, ref_mat, ps)
                case _:
                    return Failure("Missing fitted platform_stats for deconvolution test projection.")
        case _:
            frac_res = _lookup_cached_fractions(test_cohort, resources)

    return frac_res.bind(
        lambda pr: _fractions_to_pointwise_features(test_cohort, pr[0], pr[1], resources, False).map(
            lambda t: (t[0], t[1])
        )
    )


def make_elasticnet_meta42_classifier(
    resources: DeconvClassifierResources,
    predictor_name: str = ELASTICNET_DECONV_ID,
    seed: int = 42,
) -> ClassifierSpec[FittedElasticNetPanelModel]:
    """Build a sparse L1/ElasticNet classifier over `Consensus-Meta42` deconvoluted cell-state fractions."""
    req_genes, req_mod, smap_maybe, feat_names = _deconv_metadata(resources)

    def _fit(
        train_cohorts: Sequence[MultiOmicCohort],
    ) -> Result[tuple[FittedElasticNetPanelModel, CalibrationParams], str]:
        if not train_cohorts:
            return Failure(f"Cannot fit '{predictor_name}' on empty training cohorts.")
        return _prepare_deconv_training_matrix(train_cohorts, resources).map(
            lambda q: _fit_elasticnet_core(q[0], q[1], q[2], feat_names, q[3], seed=seed)
        )

    def _predict(
        test_cohort: MultiOmicCohort,
        model: FittedElasticNetPanelModel,
        cal: CalibrationParams,
    ) -> Result[PredictionResult, str]:
        mu_arr = np.asarray(model.scaler_mean, dtype=np.float64)
        sd_arr = np.maximum(np.asarray(model.scaler_scale, dtype=np.float64), 1e-6)
        beta = np.asarray(model.coef, dtype=np.float64)

        def _project(pair: tuple[list[str], npt.NDArray[np.float64]]) -> PredictionResult:
            sids, x_te = pair
            te_logits = ((x_te - mu_arr) / sd_arr) @ beta + model.intercept
            te_z = (te_logits - model.logit_train_mean) / max(model.logit_train_std, 1e-6)
            return build_calibrated_prediction_result(
                predictor_name, PredictorCategory.CELL_DECONVOLUTION, sids, te_z.tolist(), cal
            )

        return _extract_deconv_test_matrix(test_cohort, resources, model.platform_stats).map(_project)

    return ClassifierSpec(
        predictor_name=predictor_name,
        category=PredictorCategory.CELL_DECONVOLUTION,
        required_modality=req_mod,
        required_genes=req_genes,
        fit_fn=_fit,
        predict_fn=_predict,
        model_type=FittedElasticNetPanelModel,
        deconv_sample_map=smap_maybe,
    )


def make_rf_meta42_classifier(
    resources: DeconvClassifierResources,
    predictor_name: str = RF_DECONV_ID,
    seed: int = 42,
) -> ClassifierSpec[FittedRandomForestPanelModel]:
    """Build a non-linear Random Forest classifier over `Consensus-Meta42` deconvoluted cell-state fractions."""
    req_genes, req_mod, smap_maybe, feat_names = _deconv_metadata(resources)

    def _fit(
        train_cohorts: Sequence[MultiOmicCohort],
    ) -> Result[tuple[FittedRandomForestPanelModel, CalibrationParams], str]:
        if not train_cohorts:
            return Failure(f"Cannot fit '{predictor_name}' on empty training cohorts.")
        return _prepare_deconv_training_matrix(train_cohorts, resources).map(
            lambda q: _fit_random_forest_core(q[0], q[1], q[2], feat_names, q[3], seed=seed)
        )

    def _predict(
        test_cohort: MultiOmicCohort,
        model: FittedRandomForestPanelModel,
        cal: CalibrationParams,
    ) -> Result[PredictionResult, str]:
        def _project(pair: tuple[list[str], npt.NDArray[np.float64]]) -> PredictionResult:
            sids, x_te = pair
            te_probs = model.estimator.predict_proba(x_te)[:, 1]
            te_logits = _probs_to_log_odds(np.asarray(te_probs, dtype=np.float64))
            te_z = (te_logits - model.logit_train_mean) / max(model.logit_train_std, 1e-6)
            return build_calibrated_prediction_result(
                predictor_name, PredictorCategory.CELL_DECONVOLUTION, sids, te_z.tolist(), cal
            )

        return _extract_deconv_test_matrix(test_cohort, resources, model.platform_stats).map(_project)

    return ClassifierSpec(
        predictor_name=predictor_name,
        category=PredictorCategory.CELL_DECONVOLUTION,
        required_modality=req_mod,
        required_genes=req_genes,
        fit_fn=_fit,
        predict_fn=_predict,
        model_type=FittedRandomForestPanelModel,
        deconv_sample_map=smap_maybe,
    )


def build_simple_weighted_panel_classifiers() -> tuple[BiomarkerClassifier, ...]:
    """Construct the 6 fast weighted Simple Competitor panels (L2, ElasticNet, RF x {RNA, MultiOmic})."""
    simple_panels = tuple(p for p in CANONICAL_BIOMARKER_PANELS if p.panel_id.startswith("Simple_"))
    out: list[BiomarkerClassifier] = []
    for p in simple_panels:
        out.append(make_l2_biomarker_panel_classifier(p))
        out.append(make_elasticnet_biomarker_panel_classifier(p))
        out.append(make_random_forest_biomarker_panel_classifier(p))
    return tuple(out)


def build_all_l2_panel_classifiers() -> tuple[BiomarkerClassifier, ...]:
    """Construct all 27 dense L2-weighted panels (preserving the 15 legacy Supervised_* panels + 12 new panels)."""
    legacy_15: tuple[BiomarkerClassifier, ...] = build_supervised_panel_classifiers()
    extra_12: tuple[BiomarkerClassifier, ...] = tuple(
        make_l2_biomarker_panel_classifier(p)
        for p in CANONICAL_BIOMARKER_PANELS
        if not p.in_legacy_supervised_15
    )
    return (*legacy_15, *extra_12)


def build_elasticnet_panel_classifiers(
    deconv_resources: Maybe[DeconvClassifierResources] = Nothing,
) -> tuple[BiomarkerClassifier, ...]:
    """Construct all sparse L1/ElasticNet weighted biomarker panels (+ Meta42 deconvolution when provided)."""
    panels: tuple[BiomarkerClassifier, ...] = tuple(
        make_elasticnet_biomarker_panel_classifier(p) for p in CANONICAL_BIOMARKER_PANELS
    )
    return deconv_resources.map(
        lambda res: (*panels, make_elasticnet_meta42_classifier(res))
    ).value_or(panels)


def build_rf_panel_classifiers(
    deconv_resources: Maybe[DeconvClassifierResources] = Nothing,
) -> tuple[BiomarkerClassifier, ...]:
    """Construct all non-linear Random Forest weighted biomarker panels (+ Meta42 deconvolution when provided)."""
    panels: tuple[BiomarkerClassifier, ...] = tuple(
        make_random_forest_biomarker_panel_classifier(p) for p in CANONICAL_BIOMARKER_PANELS
    )
    return deconv_resources.map(
        lambda res: (*panels, make_rf_meta42_classifier(res))
    ).value_or(panels)


def expand_with_weighted_variant_names(
    target_names: Sequence[str],
    known_predictor_names: frozenset[str] = frozenset(),
) -> tuple[str, ...]:
    """Expand each requested biomarker or panel ID with its matching `(Supervised_*, ElasticNet_*, RF_*)` variants."""
    expanded: list[str] = []

    def _add(name: str) -> None:
        if name not in expanded:
            expanded.append(name)

    panel_by_id = {p.panel_id: p for p in CANONICAL_BIOMARKER_PANELS}
    panels_by_base: dict[str, list[BiomarkerPanelDefinition]] = {}
    for p in CANONICAL_BIOMARKER_PANELS:
        for base_name in p.base_predictor_names:
            panels_by_base.setdefault(base_name, []).append(p)

    for raw in target_names:
        clean = raw.strip()
        if not clean:
            continue

        if clean in (DECONV_PREDICTOR_ID, ELASTICNET_DECONV_ID, RF_DECONV_ID):
            _add(DECONV_PREDICTOR_ID)
            _add(ELASTICNET_DECONV_ID)
            _add(RF_DECONV_ID)
            continue

        stripped = (
            clean.removeprefix("Supervised_")
            .removeprefix("ElasticNet_")
            .removeprefix("RF_")
        )
        matched_panels: list[BiomarkerPanelDefinition] = []
        if clean in panels_by_base:
            matched_panels.extend(panels_by_base[clean])
        if stripped in panel_by_id and panel_by_id[stripped] not in matched_panels:
            matched_panels.append(panel_by_id[stripped])

        # Only add `clean` directly if it is a concrete predictor (not a bare panel_id like 'Simple_MultiOmic_Panel')
        is_bare_panel_only = (clean in panel_by_id) and (
            (bool(known_predictor_names) and clean not in known_predictor_names)
            or clean not in panels_by_base
        )
        if not is_bare_panel_only:
            _add(clean)

        for mp in matched_panels:
            for base_n in mp.base_predictor_names:
                if (not known_predictor_names) or (base_n in known_predictor_names):
                    if base_n != "Simple_RNA_Panel":
                        _add(base_n)
            _add(f"Supervised_{mp.panel_id}")
            _add(f"ElasticNet_{mp.panel_id}")
            _add(f"RF_{mp.panel_id}")

    return tuple(expanded)
