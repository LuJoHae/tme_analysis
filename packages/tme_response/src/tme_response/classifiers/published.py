"""Pure `ClassifierSpec` wrappers for all 31 published transcriptomic, genomic, and multi-omic biomarkers."""

from __future__ import annotations

from typing import Callable, Sequence
import numpy as np
from numpy.typing import NDArray
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success
from sklearn.decomposition import PCA  # type: ignore[import-untyped]

from tme_datasets.genesets.collections import AYERS_T_CELL_INFLAMED_GEP

from ..deconvolution.wrapper import MCP_MARKERS, compute_cd8_infiltrate_predictor
from ..models.tide import (
    CAF_EXCLUSION_GENES,
    CTL_GENES,
    MDSC_EXCLUSION_GENES,
    TAM_M2_EXCLUSION_GENES,
    compute_tide_score,
)
from ..schemas import FittedSignatureReference, MultiOmicCohort, PredictionResult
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
    compute_ayers_ifng6_score,
    compute_cd8_duo_score,
    compute_cristescu_gep_score,
    compute_davoli_cis_score,
    compute_fehrenbacher_teff_score,
    compute_freeman_pgm_score,
    compute_genebio_target_score,
    compute_huang_nrs_score,
    compute_jiang_ctls_score,
    compute_jiang_tams_score,
    compute_jiang_texh_score,
    compute_kong_netbio_score,
    compute_messina_cks_score,
    compute_nurmik_cafs_score,
    compute_roh_is_score,
    compute_wu_mias_score,
)
from ..signatures.cyt import compute_cyt_score
from ..signatures.gep import compute_gep_score
from ..signatures.impres import IMPRES_PAIRS, compute_impres_score
from ..signatures.ipres import IPRES_CORE_GENES, compute_ipres_score
from ..signatures.single_gene import compute_single_gene_score
from ..synergy.dna_rna import compute_dna_rna_composite
from ..synergy.gating import apply_antigen_presentation_gating
from ..types import PredictorCategory
from .protocol import (
    CalibrationParams,
    ClassifierSpec,
    ModalityRequirement,
    build_calibrated_prediction_result,
    fit_calibration_head,
)


class FittedPublishedModel(BaseModel):
    """Frozen fitted reference state for a published signature or genomic biomarker."""
    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    reference: Maybe[FittedSignatureReference] = Nothing


def _extract_labeled_scores(
    cohorts: Sequence[MultiOmicCohort],
    scorer: Callable[[MultiOmicCohort], Result[PredictionResult, str]],
) -> Result[tuple[list[float], list[float]], str]:
    """Score training cohorts and pair finite scores with finite `response_binary` labels."""
    y_all: list[float] = []
    s_all: list[float] = []
    for tc in cohorts:
        match scorer(tc):
            case Success(pred):
                joined = (
                    pred.predictions.select(["sample_id", "score"])
                    .join(
                        tc.clinical_annotations.select(["sample_id", "response_binary"]),
                        on="sample_id",
                        how="inner",
                    )
                    .filter(pl.col("score").is_finite() & pl.col("response_binary").is_finite())
                )
                if not joined.is_empty():
                    y_all.extend(joined["response_binary"].to_list())
                    s_all.extend(joined["score"].to_list())
            case Failure(_):
                continue

    return (
        Failure("No finite labeled training samples available to calibrate biomarker.")
        if not s_all
        else Success((y_all, s_all))
    )


def _fit_scoped_reference(
    train_cohorts: Sequence[MultiOmicCohort],
    genes: frozenset[str],
    fit_messina_pca: bool = False,
    fit_tide_stats: bool = False,
    fit_tmb_stats: bool = False,
    rna_composite_kind: str = "",
    fit_cxcl9_ap_floor: bool = False,
) -> Result[FittedSignatureReference, str]:
    """Fit a slim `FittedSignatureReference` touching ONLY the biomarker's required genes on `train_cohorts`."""
    if not train_cohorts:
        return Failure("Cannot fit signature reference on empty training cohorts.")

    gene_means: dict[str, float] = {}
    gene_stds: dict[str, float] = {}
    sorted_genes = sorted(genes)

    if sorted_genes:
        frames: list[pl.DataFrame] = []
        for tc in train_cohorts:
            if not tc.expression_tpm.is_empty():
                avail = [g for g in sorted_genes if g in tc.expression_tpm.columns]
                if avail:
                    frames.append(tc.expression_tpm.select(avail))
        if frames:
            pooled = pl.concat(frames, how="diagonal_relaxed")
            for g in pooled.columns:
                vals = pooled[g].drop_nulls().to_numpy()
                if len(vals) > 0:
                    log_v = np.log2(np.clip(vals.astype(np.float64), 0.0, None) + 1.0)
                    mu = float(np.nanmean(log_v))
                    sd = float(np.nanstd(log_v, ddof=0))
                    gene_means[g] = mu
                    gene_stds[g] = sd if sd > 1e-9 else 1.0

    messina_avail: tuple[str, ...] = ()
    messina_weights: tuple[float, ...] = ()
    messina_sign = 1.0
    if fit_messina_pca:
        messina_avail = tuple(
            g
            for g in MESSINA_CKS_GENES
            if all(g in tc.expression_tpm.columns for tc in train_cohorts if not tc.expression_tpm.is_empty())
        )
        if len(messina_avail) < 4:
            messina_avail = tuple(g for g in MESSINA_CKS_GENES if g in gene_means)
        if len(messina_avail) >= 4:
            m_frames = [
                tc.expression_tpm.select(list(messina_avail))
                for tc in train_cohorts
                if not tc.expression_tpm.is_empty()
                and all(g in tc.expression_tpm.columns for g in messina_avail)
            ]
            if m_frames:
                m_sub = pl.concat(m_frames, how="vertical").drop_nulls()
                if m_sub.height >= 4:
                    log_mat = np.log2(np.clip(m_sub.to_numpy().astype(np.float64), 0.0, None) + 1.0)
                    mu_vec = np.asarray([gene_means[g] for g in messina_avail], dtype=np.float64).reshape(1, -1)
                    sd_vec = np.asarray([gene_stds[g] for g in messina_avail], dtype=np.float64).reshape(1, -1)
                    z_mat = np.nan_to_num((log_mat - mu_vec) / sd_vec, nan=0.0)
                    pca = PCA(n_components=1)
                    pc1 = pca.fit_transform(z_mat).flatten()
                    comp = pca.components_[0].astype(np.float64)
                    ref_gene = (
                        "CXCL9"
                        if "CXCL9" in messina_avail
                        else ("CXCL10" if "CXCL10" in messina_avail else messina_avail[0])
                    )
                    ref_vec = log_mat[:, messina_avail.index(ref_gene)]
                    if np.std(pc1) > 1e-9 and np.std(ref_vec) > 1e-9:
                        if float(np.corrcoef(pc1, ref_vec)[0, 1]) < 0.0:
                            messina_sign = -1.0
                    messina_weights = tuple(float(v) for v in comp)

    tide_ctl_mean = 0.0
    tide_ctl_std = 1.0
    tide_excl_mean = 0.0
    tide_excl_std = 1.0
    if fit_tide_stats:
        ctl_list: list[NDArray[np.float64]] = []
        excl_list: list[NDArray[np.float64]] = []
        excl_genes_all = CAF_EXCLUSION_GENES + MDSC_EXCLUSION_GENES + TAM_M2_EXCLUSION_GENES
        for tc in train_cohorts:
            cols = set(tc.expression_tpm.columns)
            a_ctl = [g for g in CTL_GENES if g in cols]
            a_excl = [g for g in excl_genes_all if g in cols]
            if a_ctl:
                c_mat = np.log2(np.clip(tc.expression_tpm.select(a_ctl).to_numpy().astype(np.float64), 0.0, None) + 1.0)
                ctl_list.append(np.nanmean(c_mat, axis=1))
            if a_excl:
                e_mat = np.log2(np.clip(tc.expression_tpm.select(a_excl).to_numpy().astype(np.float64), 0.0, None) + 1.0)
                excl_list.append(np.nanmean(e_mat, axis=1))
        if ctl_list:
            ctl_cat = np.concatenate(ctl_list)
            tide_ctl_mean = float(np.nanmean(ctl_cat))
            c_sd = float(np.nanstd(ctl_cat, ddof=0))
            tide_ctl_std = c_sd if c_sd > 1e-9 else 1.0
        if excl_list:
            excl_cat = np.concatenate(excl_list)
            tide_excl_mean = float(np.nanmean(excl_cat))
            e_sd = float(np.nanstd(excl_cat, ddof=0))
            tide_excl_std = e_sd if e_sd > 1e-9 else 1.0

    tmb_log10_mean = 0.0
    tmb_log10_std = 1.0
    if fit_tmb_stats:
        tmb_logs: list[NDArray[np.float64]] = []
        for tc in train_cohorts:
            match tc.tmb_scores:
                case Some(tmb_df) if not tmb_df.is_empty() and "tmb_per_mb" in tmb_df.columns:
                    raw_t = tmb_df["tmb_per_mb"].drop_nulls().to_numpy().astype(np.float64)
                    if len(raw_t) > 0:
                        tmb_logs.append(np.log10(np.clip(raw_t, 0.0, None) + 1.0))
                case _:
                    pass
        if tmb_logs:
            t_all = np.concatenate(tmb_logs)
            tmb_log10_mean = float(np.nanmean(t_all))
            t_sd = float(np.nanstd(t_all, ddof=0))
            tmb_log10_std = t_sd if t_sd > 1e-9 else 1.0

    prelim_ref = FittedSignatureReference(
        gene_log2_means=gene_means,
        gene_log2_stds=gene_stds,
        messina_genes=messina_avail,
        messina_pc1_weights=messina_weights,
        messina_sign=messina_sign,
        tide_ctl_mean=tide_ctl_mean,
        tide_ctl_std=tide_ctl_std,
        tide_excl_mean=tide_excl_mean,
        tide_excl_std=tide_excl_std,
        tmb_log10_mean=tmb_log10_mean,
        tmb_log10_std=tmb_log10_std,
    )

    rna_means: dict[str, float] = {}
    rna_stds: dict[str, float] = {}
    ap_floors: dict[str, float] = {}

    if rna_composite_kind == "cxcl9" or fit_cxcl9_ap_floor:
        cx_list: list[NDArray[np.float64]] = []
        for tc in train_cohorts:
            match compute_single_gene_score(tc, "CXCL9"):
                case Success(pc):
                    cx_list.append(pc.predictions["score"].to_numpy().astype(np.float64))
                case Failure(_):
                    pass
        if cx_list:
            cx_arr = np.concatenate(cx_list)
            cx_sd = float(np.nanstd(cx_arr, ddof=0))
            rna_means["Gene_CXCL9"] = float(np.nanmean(cx_arr))
            rna_stds["Gene_CXCL9"] = cx_sd if cx_sd > 1e-9 else 1.0
            ap_floors["Gene_CXCL9"] = float(np.nanmin(cx_arr))

    if rna_composite_kind == "gep":
        gep_list: list[NDArray[np.float64]] = []
        for tc in train_cohorts:
            match compute_gep_score(tc, reference=Some(prelim_ref)):
                case Success(pg):
                    gep_list.append(pg.predictions["score"].to_numpy().astype(np.float64))
                case Failure(_):
                    pass
        if gep_list:
            gep_arr = np.concatenate(gep_list)
            gep_sd = float(np.nanstd(gep_arr, ddof=0))
            rna_means["Ayers_GEP"] = float(np.nanmean(gep_arr))
            rna_stds["Ayers_GEP"] = gep_sd if gep_sd > 1e-9 else 1.0

    return Success(
        FittedSignatureReference(
            gene_log2_means=gene_means,
            gene_log2_stds=gene_stds,
            messina_genes=messina_avail,
            messina_pc1_weights=messina_weights,
            messina_sign=messina_sign,
            tide_ctl_mean=prelim_ref.tide_ctl_mean,
            tide_ctl_std=prelim_ref.tide_ctl_std,
            tide_excl_mean=prelim_ref.tide_excl_mean,
            tide_excl_std=prelim_ref.tide_excl_std,
            tmb_log10_mean=prelim_ref.tmb_log10_mean,
            tmb_log10_std=prelim_ref.tmb_log10_std,
            rna_score_means=rna_means,
            rna_score_stds=rna_stds,
            ap_gating_floors=ap_floors,
        )
    )


def _make_samplewise_classifier(
    predictor_name: str,
    category: PredictorCategory,
    modality: ModalityRequirement,
    required_genes: frozenset[str],
    raw_scorer: Callable[[MultiOmicCohort], Result[PredictionResult, str]],
) -> ClassifierSpec[FittedPublishedModel]:
    """Wrap a 0-parameter sample-wise scorer with strict training-only calibration."""

    def _fit(train_cohorts: Sequence[MultiOmicCohort]) -> Result[tuple[FittedPublishedModel, CalibrationParams], str]:
        return _extract_labeled_scores(train_cohorts, raw_scorer).map(
            lambda pair: (FittedPublishedModel(reference=Nothing), fit_calibration_head(pair[0], pair[1]))
        )

    def _predict(
        test_cohort: MultiOmicCohort,
        _model: FittedPublishedModel,
        cal: CalibrationParams,
    ) -> Result[PredictionResult, str]:
        return raw_scorer(test_cohort).map(
            lambda raw_pred: build_calibrated_prediction_result(
                predictor_name=predictor_name,
                category=category,
                sample_ids=raw_pred.predictions["sample_id"].to_list(),
                raw_scores=raw_pred.predictions["score"].to_list(),
                calibration=cal,
            )
        )

    return ClassifierSpec(
        predictor_name=predictor_name,
        category=category,
        required_modality=modality,
        required_genes=required_genes,
        fit_fn=_fit,
        predict_fn=_predict,
        model_type=FittedPublishedModel,
    )


def _make_ref_classifier(
    predictor_name: str,
    category: PredictorCategory,
    modality: ModalityRequirement,
    required_genes: frozenset[str],
    ref_builder: Callable[[Sequence[MultiOmicCohort]], Result[FittedSignatureReference, str]],
    ref_scorer: Callable[[MultiOmicCohort, Maybe[FittedSignatureReference]], Result[PredictionResult, str]],
) -> ClassifierSpec[FittedPublishedModel]:
    """Wrap a reference-dependent signature/composite scorer with strict training-only reference + calibration."""

    def _fit(train_cohorts: Sequence[MultiOmicCohort]) -> Result[tuple[FittedPublishedModel, CalibrationParams], str]:
        def _calibrate_with_ref(
            fitted_ref: FittedSignatureReference,
        ) -> Result[tuple[FittedPublishedModel, CalibrationParams], str]:
            ref_some: Maybe[FittedSignatureReference] = Some(fitted_ref)
            return _extract_labeled_scores(
                train_cohorts, lambda c: ref_scorer(c, ref_some)
            ).map(
                lambda pair: (
                    FittedPublishedModel(reference=ref_some),
                    fit_calibration_head(pair[0], pair[1]),
                )
            )

        return ref_builder(train_cohorts).bind(_calibrate_with_ref)

    def _predict(
        test_cohort: MultiOmicCohort,
        model: FittedPublishedModel,
        cal: CalibrationParams,
    ) -> Result[PredictionResult, str]:
        return ref_scorer(test_cohort, model.reference).map(
            lambda raw_pred: build_calibrated_prediction_result(
                predictor_name=predictor_name,
                category=category,
                sample_ids=raw_pred.predictions["sample_id"].to_list(),
                raw_scores=raw_pred.predictions["score"].to_list(),
                calibration=cal,
            )
        )

    return ClassifierSpec(
        predictor_name=predictor_name,
        category=category,
        required_modality=modality,
        required_genes=required_genes,
        fit_fn=_fit,
        predict_fn=_predict,
        model_type=FittedPublishedModel,
    )


def _score_tmb_genomic(cohort: MultiOmicCohort) -> Result[PredictionResult, str]:
    match cohort.tmb_scores:
        case Some(tmb_df) if not tmb_df.is_empty() and "tmb_per_mb" in tmb_df.columns:
            clean = tmb_df.filter(pl.col("tmb_per_mb").is_finite())
            if clean.is_empty():
                return Failure(f"No finite TMB scores in {cohort.cohort_id}.")
            return Success(
                PredictionResult(
                    predictor_name="TMB_Genomic",
                    category=PredictorCategory.GENOMIC,
                    predictions=clean.select([
                        pl.col("sample_id"),
                        pl.col("tmb_per_mb").alias("score"),
                    ]),
                )
            )
        case _:
            return Failure(f"No TMB scores available in {cohort.cohort_id}.")


def _make_single_gene_scorer(
    gene: str,
) -> Callable[[MultiOmicCohort], Result[PredictionResult, str]]:
    return lambda c: compute_single_gene_score(c, gene)


def build_comparator_classifiers() -> tuple[ClassifierSpec[FittedPublishedModel], ...]:
    """Construct all 31 published transcriptomic, genomic, systems, and composite classifiers."""
    single_genes = tuple(
        _make_samplewise_classifier(
            predictor_name=f"Gene_{g}",
            category=PredictorCategory.SIGNATURE,
            modality="rna",
            required_genes=frozenset({g}),
            raw_scorer=_make_single_gene_scorer(g),
        )
        for g in ("CXCL9", "CD8A", "PDCD1", "CD274", "CTLA4")
    )

    impres_genes = frozenset(g for pair in IMPRES_PAIRS for g in pair)
    mcp_cd8_genes = frozenset(MCP_MARKERS["CD8_T_cells"])
    cristescu_genes = frozenset({*CRISTESCU_GEP_WEIGHTS.keys(), "PSMB9"})
    ayers_gep_genes = frozenset(AYERS_T_CELL_INFLAMED_GEP.genes)
    tide_genes = frozenset({
        *CTL_GENES,
        *CAF_EXCLUSION_GENES,
        *MDSC_EXCLUSION_GENES,
        *TAM_M2_EXCLUSION_GENES,
    })

    samplewise_others: tuple[ClassifierSpec[FittedPublishedModel], ...] = (
        _make_samplewise_classifier("CYT", PredictorCategory.SIGNATURE, "rna", frozenset({"GZMA", "PRF1"}), compute_cyt_score),
        _make_samplewise_classifier("IMPRES", PredictorCategory.SIGNATURE, "rna", impres_genes, compute_impres_score),
        _make_samplewise_classifier("GeneBio_TargetComposite", PredictorCategory.SIGNATURE, "rna", frozenset(GENEBIO_TARGET_GENES), compute_genebio_target_score),
        _make_samplewise_classifier("Gene_CD8_Duo", PredictorCategory.SIGNATURE, "rna", frozenset(CD8_DUO_GENES), compute_cd8_duo_score),
        _make_samplewise_classifier("Davoli_CIS", PredictorCategory.SIGNATURE, "rna", frozenset(DAVOLI_CIS_GENES), compute_davoli_cis_score),
        _make_samplewise_classifier("Fehrenbacher_Teff", PredictorCategory.SIGNATURE, "rna", frozenset(FEHRENBACHER_TEFF_GENES), compute_fehrenbacher_teff_score),
        _make_samplewise_classifier("Freeman_PGM", PredictorCategory.SIGNATURE, "rna", frozenset(FREEMAN_PGM_GENES), compute_freeman_pgm_score),
        _make_samplewise_classifier("Huang_NRS", PredictorCategory.SIGNATURE, "rna", frozenset(HUANG_NRS_GENES), compute_huang_nrs_score),
        _make_samplewise_classifier("Ayers_IFNG_6", PredictorCategory.SIGNATURE, "rna", frozenset(AYERS_IFNG6_GENES), compute_ayers_ifng6_score),
        _make_samplewise_classifier("Jiang_CTLs", PredictorCategory.SIGNATURE, "rna", frozenset(JIANG_CTLS_GENES), compute_jiang_ctls_score),
        _make_samplewise_classifier(
            "Jiang_TAMs_Inverted",
            PredictorCategory.SIGNATURE,
            "rna",
            frozenset(JIANG_TAMS_GENES),
            lambda c: compute_jiang_tams_score(c, invert_for_response=True),
        ),
        _make_samplewise_classifier(
            "Jiang_Texh",
            PredictorCategory.SIGNATURE,
            "rna",
            frozenset(JIANG_TEXH_GENES),
            lambda c: compute_jiang_texh_score(c, invert_for_response=False),
        ),
        _make_samplewise_classifier(
            "Nurmik_CAFs_Inverted",
            PredictorCategory.SIGNATURE,
            "rna",
            frozenset({*NURMIK_CAFS_GENES, "TN-C"}),
            lambda c: compute_nurmik_cafs_score(c, invert_for_response=True),
        ),
        _make_samplewise_classifier("Roh_IS", PredictorCategory.SIGNATURE, "rna", frozenset(ROH_IS_GENES), compute_roh_is_score),
        _make_samplewise_classifier("Kong_NetBio_PD1", PredictorCategory.SIGNATURE, "rna", frozenset(KONG_NETBIO_PD1_GENES), compute_kong_netbio_score),
        _make_samplewise_classifier("MCP_CD8_T_cells", PredictorCategory.CELL_DECONVOLUTION, "rna", mcp_cd8_genes, compute_cd8_infiltrate_predictor),
        _make_samplewise_classifier("TMB_Genomic", PredictorCategory.GENOMIC, "tmb", frozenset(), _score_tmb_genomic),
    )

    ref_classifiers: tuple[ClassifierSpec[FittedPublishedModel], ...] = (
        _make_ref_classifier(
            "Ayers_GEP",
            PredictorCategory.SIGNATURE,
            "rna",
            ayers_gep_genes,
            lambda tr: _fit_scoped_reference(tr, ayers_gep_genes),
            compute_gep_score,
        ),
        _make_ref_classifier(
            "IPRES_Inverted",
            PredictorCategory.SIGNATURE,
            "rna",
            frozenset(IPRES_CORE_GENES),
            lambda tr: _fit_scoped_reference(tr, frozenset(IPRES_CORE_GENES)),
            lambda c, ref: compute_ipres_score(c, invert_for_response=True, reference=ref),
        ),
        _make_ref_classifier(
            "Messina_CKS",
            PredictorCategory.SIGNATURE,
            "rna",
            frozenset(MESSINA_CKS_GENES),
            lambda tr: _fit_scoped_reference(tr, frozenset(MESSINA_CKS_GENES), fit_messina_pca=True),
            compute_messina_cks_score,
        ),
        _make_ref_classifier(
            "Wu_MIAS",
            PredictorCategory.SIGNATURE,
            "rna",
            frozenset(WU_MIAS_GENES),
            lambda tr: _fit_scoped_reference(tr, frozenset(WU_MIAS_GENES)),
            compute_wu_mias_score,
        ),
        _make_ref_classifier(
            "Cristescu_GEP",
            PredictorCategory.SIGNATURE,
            "rna",
            cristescu_genes,
            lambda tr: _fit_scoped_reference(tr, cristescu_genes),
            compute_cristescu_gep_score,
        ),
        _make_ref_classifier(
            "TIDE_Inverted",
            PredictorCategory.SYSTEMS_MODEL,
            "rna",
            tide_genes,
            lambda tr: _fit_scoped_reference(tr, frozenset(), fit_tide_stats=True),
            lambda c, ref: compute_tide_score(c, invert_for_response=True, reference=ref),
        ),
        _make_ref_classifier(
            "Composite_Gene_CXCL9_TMB",
            PredictorCategory.COMPOSITE_SYNERGY,
            "rna_tmb",
            frozenset({"CXCL9"}),
            lambda tr: _fit_scoped_reference(tr, frozenset({"CXCL9"}), fit_tmb_stats=True, rna_composite_kind="cxcl9"),
            lambda c, ref: compute_single_gene_score(c, "CXCL9").bind(
                lambda cx: compute_dna_rna_composite(c, cx, reference=ref)
            ),
        ),
        _make_ref_classifier(
            "Composite_Ayers_GEP_TMB",
            PredictorCategory.COMPOSITE_SYNERGY,
            "rna_tmb",
            ayers_gep_genes,
            lambda tr: _fit_scoped_reference(tr, ayers_gep_genes, fit_tmb_stats=True, rna_composite_kind="gep"),
            lambda c, ref: compute_gep_score(c, reference=ref).bind(
                lambda gp: compute_dna_rna_composite(c, gp, reference=ref)
            ),
        ),
        _make_ref_classifier(
            "Gene_CXCL9_AP_Gated",
            PredictorCategory.COMPOSITE_SYNERGY,
            "rna_mutations",
            frozenset({"CXCL9"}),
            lambda tr: _fit_scoped_reference(tr, frozenset({"CXCL9"}), fit_cxcl9_ap_floor=True),
            lambda c, ref: compute_single_gene_score(c, "CXCL9").bind(
                lambda cx: apply_antigen_presentation_gating(c, cx, reference=ref)
            ),
        ),
    )

    return (*single_genes, *samplewise_others, *ref_classifiers)
