"""Unified signature computation, LOCO reference fitting, and consolidation engine."""

from __future__ import annotations

from typing import Callable, Sequence
import numpy as np
from numpy.typing import NDArray
import polars as pl
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success
from sklearn.decomposition import PCA  # type: ignore[import-untyped]

from tme_datasets.genesets.collections import AYERS_T_CELL_INFLAMED_GEP

from ..models.tide import (
    CAF_EXCLUSION_GENES,
    CTL_GENES,
    MDSC_EXCLUSION_GENES,
    TAM_M2_EXCLUSION_GENES,
)
from ..schemas import FittedSignatureReference, MultiOmicCohort, PredictionResult
from .compass_baselines import (
    CRISTESCU_GEP_WEIGHTS,
    MESSINA_CKS_GENES,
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
from .cyt import compute_cyt_score
from .gep import compute_gep_score
from .impres import compute_impres_score
from .ipres import IPRES_CORE_GENES, compute_ipres_score
from .single_gene import compute_single_gene_score


def fit_signature_reference(
    train_cohorts: Sequence[MultiOmicCohort],
) -> Result[FittedSignatureReference, str]:
    """Fit unsupervised gene/TMB standardization, PCA loadings, and gating floors strictly on training cohorts."""
    if not train_cohorts:
        return Failure("Cannot fit signature reference on an empty training cohort sequence.")

    try:
        tracked_genes = sorted({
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
        })

        expr_frames: list[pl.DataFrame] = []
        for tc in train_cohorts:
            if tc.expression_tpm.is_empty():
                continue
            avail = [g for g in tracked_genes if g in tc.expression_tpm.columns]
            if avail:
                expr_frames.append(tc.expression_tpm.select(avail))

        if not expr_frames:
            return Failure("Training cohorts contain no tracked signature expression columns.")

        pooled_expr = pl.concat(expr_frames, how="diagonal_relaxed")
        gene_means: dict[str, float] = {}
        gene_stds: dict[str, float] = {}

        for g in pooled_expr.columns:
            vals = pooled_expr[g].drop_nulls().to_numpy()
            if len(vals) > 0:
                log_v = np.log2(np.clip(vals.astype(np.float64), 0.0, None) + 1.0)
                mu = float(np.nanmean(log_v))
                sd = float(np.nanstd(log_v, ddof=0))
                gene_means[g] = mu
                gene_stds[g] = sd if sd > 1e-9 else 1.0

        # Fit Messina CKS PC1 weights on rows with complete available Messina chemokines
        messina_avail = tuple(
            g
            for g in MESSINA_CKS_GENES
            if all(g in tc.expression_tpm.columns for tc in train_cohorts if not tc.expression_tpm.is_empty())
        )
        if len(messina_avail) < 4:
            messina_avail = tuple(g for g in MESSINA_CKS_GENES if g in gene_means)

        messina_weights: tuple[float, ...] = ()
        messina_sign = 1.0
        if len(messina_avail) >= 4:
            m_sub = pooled_expr.select(list(messina_avail)).drop_nulls()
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
                ref_idx = messina_avail.index(ref_gene)
                ref_vec = log_mat[:, ref_idx]
                if np.std(pc1) > 1e-9 and np.std(ref_vec) > 1e-9:
                    if float(np.corrcoef(pc1, ref_vec)[0, 1]) < 0.0:
                        messina_sign = -1.0
                messina_weights = tuple(float(v) for v in comp)

        # Fit TIDE CTL and Exclusion reference means & stds across training samples
        ctl_vals_list: list[NDArray[np.float64]] = []
        excl_vals_list: list[NDArray[np.float64]] = []
        excl_candidates = CAF_EXCLUSION_GENES + MDSC_EXCLUSION_GENES + TAM_M2_EXCLUSION_GENES
        for tc in train_cohorts:
            cols = set(tc.expression_tpm.columns)
            a_ctl = [g for g in CTL_GENES if g in cols]
            a_excl = [g for g in excl_candidates if g in cols]
            if a_ctl:
                c_mat = np.log2(np.clip(tc.expression_tpm.select(a_ctl).to_numpy().astype(np.float64), 0.0, None) + 1.0)
                ctl_vals_list.append(np.nanmean(c_mat, axis=1))
            if a_excl:
                e_mat = np.log2(np.clip(tc.expression_tpm.select(a_excl).to_numpy().astype(np.float64), 0.0, None) + 1.0)
                excl_vals_list.append(np.nanmean(e_mat, axis=1))

        ctl_all = np.concatenate(ctl_vals_list) if ctl_vals_list else np.zeros(1, dtype=np.float64)
        excl_all = np.concatenate(excl_vals_list) if excl_vals_list else np.zeros(1, dtype=np.float64)
        tide_ctl_mean = float(np.nanmean(ctl_all))
        tide_ctl_std = float(np.nanstd(ctl_all, ddof=0))
        tide_excl_mean = float(np.nanmean(excl_all))
        tide_excl_std = float(np.nanstd(excl_all, ddof=0))

        # Fit TMB log10 reference across training cohorts with TMB available
        tmb_logs: list[NDArray[np.float64]] = []
        for tc in train_cohorts:
            match tc.tmb_scores:
                case Some(tmb_df) if not tmb_df.is_empty() and "tmb_per_mb" in tmb_df.columns:
                    raw_t = tmb_df["tmb_per_mb"].drop_nulls().to_numpy().astype(np.float64)
                    if len(raw_t) > 0:
                        tmb_logs.append(np.log10(np.clip(raw_t, 0.0, None) + 1.0))
                case _:
                    pass

        tmb_all = np.concatenate(tmb_logs) if tmb_logs else np.zeros(1, dtype=np.float64)
        tmb_log10_mean = float(np.nanmean(tmb_all))
        tmb_log10_std = float(np.nanstd(tmb_all, ddof=0))

        # Bootstrap base reference so RNA score means/stds & AP gating floors use exact training distributions
        prelim_ref = FittedSignatureReference(
            gene_log2_means=gene_means,
            gene_log2_stds=gene_stds,
            messina_genes=messina_avail,
            messina_pc1_weights=messina_weights,
            messina_sign=messina_sign,
            tide_ctl_mean=tide_ctl_mean,
            tide_ctl_std=tide_ctl_std if tide_ctl_std > 1e-9 else 1.0,
            tide_excl_mean=tide_excl_mean,
            tide_excl_std=tide_excl_std if tide_excl_std > 1e-9 else 1.0,
            tmb_log10_mean=tmb_log10_mean,
            tmb_log10_std=tmb_log10_std if tmb_log10_std > 1e-9 else 1.0,
        )

        cxcl9_scores: list[NDArray[np.float64]] = []
        gep_scores: list[NDArray[np.float64]] = []
        for tc in train_cohorts:
            match compute_single_gene_score(tc, "CXCL9"):
                case Success(pred_c):
                    cxcl9_scores.append(pred_c.predictions["score"].to_numpy().astype(np.float64))
                case Failure(_):
                    pass
            match compute_gep_score(tc, reference=Some(prelim_ref)):
                case Success(pred_g):
                    gep_scores.append(pred_g.predictions["score"].to_numpy().astype(np.float64))
                case Failure(_):
                    pass

        rna_means: dict[str, float] = {}
        rna_stds: dict[str, float] = {}
        ap_floors: dict[str, float] = {}

        if cxcl9_scores:
            c_arr = np.concatenate(cxcl9_scores)
            c_sd = float(np.nanstd(c_arr, ddof=0))
            rna_means["Gene_CXCL9"] = float(np.nanmean(c_arr))
            rna_stds["Gene_CXCL9"] = c_sd if c_sd > 1e-9 else 1.0
            ap_floors["Gene_CXCL9"] = float(np.nanmin(c_arr))

        if gep_scores:
            g_arr = np.concatenate(gep_scores)
            g_sd = float(np.nanstd(g_arr, ddof=0))
            rna_means["Ayers_GEP"] = float(np.nanmean(g_arr))
            rna_stds["Ayers_GEP"] = g_sd if g_sd > 1e-9 else 1.0
            ap_floors["Ayers_GEP"] = float(np.nanmin(g_arr))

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
    except Exception as exc:
        return Failure(f"Failed to fit signature reference: {exc}")


def compute_standard_signatures(
    cohort: MultiOmicCohort,
    reference: Maybe[FittedSignatureReference] = Nothing,
) -> Result[pl.DataFrame, str]:
    """Compute all standard transcriptomic signatures for a cohort and return an aligned Polars DataFrame."""
    try:
        base_df = pl.DataFrame({"sample_id": list(cohort.sample_ids)})

        signature_funcs: list[tuple[str, Callable[[], Result[PredictionResult, str]]]] = [
            ("score_CYT", lambda: compute_cyt_score(cohort)),
            ("score_IMPRES", lambda: compute_impres_score(cohort)),
            ("score_Ayers_GEP", lambda: compute_gep_score(cohort, reference=reference)),
            ("score_CXCL9", lambda: compute_single_gene_score(cohort, "CXCL9")),
            ("score_CD8A", lambda: compute_single_gene_score(cohort, "CD8A")),
            ("score_PDCD1", lambda: compute_single_gene_score(cohort, "PDCD1")),
            ("score_CD274", lambda: compute_single_gene_score(cohort, "CD274")),
            ("score_CTLA4", lambda: compute_single_gene_score(cohort, "CTLA4")),
            ("score_IPRES", lambda: compute_ipres_score(cohort, invert_for_response=True, reference=reference)),
            ("score_GeneBio", lambda: compute_genebio_target_score(cohort)),
            ("score_CD8_Duo", lambda: compute_cd8_duo_score(cohort)),
            ("score_Davoli_CIS", lambda: compute_davoli_cis_score(cohort)),
            ("score_Fehrenbacher_Teff", lambda: compute_fehrenbacher_teff_score(cohort)),
            ("score_Freeman_PGM", lambda: compute_freeman_pgm_score(cohort)),
            ("score_Huang_NRS", lambda: compute_huang_nrs_score(cohort)),
            ("score_Ayers_IFNG_6", lambda: compute_ayers_ifng6_score(cohort)),
            ("score_Jiang_CTLs", lambda: compute_jiang_ctls_score(cohort)),
            ("score_Jiang_TAMs_Inverted", lambda: compute_jiang_tams_score(cohort, invert_for_response=True)),
            ("score_Jiang_Texh", lambda: compute_jiang_texh_score(cohort, invert_for_response=False)),
            ("score_Messina_CKS", lambda: compute_messina_cks_score(cohort, reference=reference)),
            ("score_Nurmik_CAFs_Inverted", lambda: compute_nurmik_cafs_score(cohort, invert_for_response=True)),
            ("score_Roh_IS", lambda: compute_roh_is_score(cohort)),
            ("score_Wu_MIAS", lambda: compute_wu_mias_score(cohort, reference=reference)),
            ("score_Cristescu_GEP", lambda: compute_cristescu_gep_score(cohort, reference=reference)),
            ("score_Kong_NetBio_PD1", lambda: compute_kong_netbio_score(cohort)),
        ]

        for col_name, func in signature_funcs:
            match func():
                case Success(pred):
                    base_df = base_df.join(
                        pred.predictions.rename({"score": col_name}),
                        on="sample_id",
                        how="left",
                    )
                case Failure(_):
                    pass

        return Success(base_df)
    except Exception as exc:
        return Failure(f"Failed to consolidate signatures for {cohort.cohort_id}: {exc}")
