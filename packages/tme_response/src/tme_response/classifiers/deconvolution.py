"""First-class `ClassifierSpec` implementation for 42-state `Consensus-Meta42` (`Deconvolution_Inference_Our`).

Guarantees strict zero-leakage out-of-sample evaluation:
1. When `SingleCellReferenceMatrix` is loaded (standard from Stage 3b `unified_reference_phi_meta.parquet`),
   gene-level platform capture statistics `(gene_log2_mean, gene_log2_std)` are fitted strictly on
   `train_cohorts` inside `fit()`, and row-independent vectorized InstaPrism multiplicative EM deconvolution
   runs pointwise per sample inside `predict()` (0.0 test-peer dependence and native perturbation support).
2. Default `include_rna_markers=False` restricts features strictly to the 42 deconvoluted cell-state fractions
   plus bulk-outcome-free single-cell `Milopy` differential abundance priors (zero raw bulk gene shortcuts).
"""

from __future__ import annotations

from pathlib import Path
from typing import Final, Mapping, Sequence
import warnings
import numpy as np
import numpy.typing as npt
import polars as pl
from pydantic import BaseModel, ConfigDict, Field
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success
from sklearn.linear_model import LogisticRegression  # type: ignore[import-untyped]
from sklearn.metrics import roc_auc_score  # type: ignore[import-untyped]
from sklearn.model_selection import GroupKFold, StratifiedKFold  # type: ignore[import-untyped]

from ..schemas import MultiOmicCohort, PredictionResult
from ..types import PredictorCategory
from .protocol import (
    CalibrationParams,
    ClassifierSpec,
    ModalityRequirement,
    build_calibrated_prediction_result,
    fit_calibration_head,
)

DECONV_PREDICTOR_ID: Final[str] = "Deconvolution_Inference_Our"
DECONV_HYBRID_PREDICTOR_ID: Final[str] = "Deconvolution_Hybrid_RNA"
META42_STATE_COLS: Final[tuple[str, ...]] = tuple(f"M{i:02d}" for i in range(1, 43))
SHARED_SUPERVISED_C_GRID: Final[tuple[float, ...]] = (0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 1.0)


class SingleCellReferenceMatrix(BaseModel):
    """Bulk-outcome-free single-cell reference signature matrix (K states x G genes)."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    state_cols: tuple[str, ...]
    gene_names: tuple[str, ...]
    phi_matrix: npt.NDArray[np.float64]
    deconv_iters: int = 60


class DeconvClassifierResources(BaseModel):
    """Immutable single-cell reference and external single-cell atlas priors for Meta42 deconvolution."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    sc_weights: tuple[float, ...]
    state_cols: tuple[str, ...] = META42_STATE_COLS
    reference_matrix: Maybe[SingleCellReferenceMatrix] = Nothing
    fractions_df: pl.DataFrame = Field(default_factory=pl.DataFrame)
    state_markers: Mapping[str, tuple[str, ...]] = Field(default_factory=dict)


class FittedDeconvPlatformStats(BaseModel):
    """Frozen training-only gene log2 means and SDs for single-sample InstaPrism platform alignment."""

    model_config = ConfigDict(frozen=True)

    shared_genes: tuple[str, ...]
    ref_gene_indices: tuple[int, ...]
    gene_log2_mean: tuple[float, ...]
    gene_log2_std: tuple[float, ...]


class FittedDeconvMeta42Model(BaseModel):
    """Frozen fitted `Consensus-Meta42` classifier weights, scalers, platform stats, and prior blend."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    scaler_mean: tuple[float, ...]
    scaler_scale: tuple[float, ...]
    coef: tuple[float, ...]
    intercept: float
    logit_train_mean: float
    logit_train_std: float
    prior_train_mean: float
    prior_train_std: float
    alpha_blend: float
    platform_stats: Maybe[FittedDeconvPlatformStats] = Nothing


def _compute_sc_weights_from_stage3b(conc_pq: Path, state_cols: Sequence[str]) -> npt.NDArray[np.float64]:
    """Derive 42-state precision-weighted Milopy priors strictly from single-cell Stage 3b concordance."""
    conc_df = pl.read_parquet(conc_pq)
    w_map: dict[str, float] = {}
    for st_name in state_cols:
        sub = conc_df.filter(pl.col("meta_state") == st_name)
        if sub.is_empty():
            w_map[st_name] = 0.0
            continue
        milo_arr = sub["milo_mean_logfc"].to_numpy().astype(np.float64)
        se_arr = np.maximum(sub["milo_std_logfc"].to_numpy().astype(np.float64), 0.05)
        inv_var = 1.0 / (se_arr * se_arr + 0.05)
        inv_var /= max(float(np.sum(inv_var)), 1e-12)
        meta_milo = float(np.sum(milo_arr * inv_var))
        meta_se = max(float(np.sqrt(1.0 / max(float(np.sum(1.0 / (se_arr * se_arr + 0.05))), 1e-6))), 0.08)
        w_map[st_name] = float(np.clip(meta_milo / meta_se, -2.5, 2.5))

    sc_w = np.asarray([w_map.get(s, 0.0) for s in state_cols], dtype=np.float64)
    sd_w = float(np.std(sc_w))
    return (sc_w - float(np.mean(sc_w))) / sd_w if sd_w > 1e-8 else sc_w


def _resolve_stage3b_phi_parquet(stage3c_dir: Path) -> Maybe[Path]:
    """Locate `unified_reference_phi_meta.parquet` relative to `stage3c_dir`."""
    candidates = (
        stage3c_dir / "unified_reference_phi_meta.parquet",
        stage3c_dir.parent / "3b_pan_cohort_unified_deconv_benchmark" / "unified_reference_phi_meta.parquet",
    )
    for cand in candidates:
        if cand.exists():
            return Some(cand)
    return Nothing


def load_consensus_meta42_resources(stage3c_dir: Path) -> Result[DeconvClassifierResources, str]:
    """Load pure single-cell `Consensus-Meta42` reference matrix and external `Milopy` SC priors."""
    try:
        ref_maybe: Maybe[SingleCellReferenceMatrix] = Nothing
        match _resolve_stage3b_phi_parquet(stage3c_dir):
            case Some(phi_pq):
                phi_df = pl.read_parquet(phi_pq)
                st_cols = tuple(str(x) for x in phi_df["cluster"].to_list())
                g_cols = tuple(c for c in phi_df.columns if c != "cluster")
                phi_mat = phi_df.select(list(g_cols)).to_numpy().astype(np.float64)
                ref_maybe = Some(
                    SingleCellReferenceMatrix(
                        state_cols=st_cols,
                        gene_names=g_cols,
                        phi_matrix=np.clip(phi_mat, 0.0, None),
                        deconv_iters=60,
                    )
                )
            case _:
                pass

        frac_pq = stage3c_dir / "fractions" / "raw_instaprism_Consensus-Meta42_on_PanCancer-Combined.parquet"
        frac_df = pl.read_parquet(frac_pq) if frac_pq.exists() else pl.DataFrame()
        if ref_maybe == Nothing and frac_df.is_empty():
            return Failure(
                f"Neither Stage 3b unified_reference_phi_meta.parquet nor Stage 3c fractions found near {stage3c_dir}"
            )

        active_states = ref_maybe.map(lambda r: r.state_cols).value_or(META42_STATE_COLS)

        stage3b_conc_pq = (
            stage3c_dir.parent
            / "3b_pan_cohort_unified_deconv_benchmark"
            / "unified_all_states_detailed_concordance.parquet"
        )
        milo_pq = stage3c_dir / "milopy_iatlas_state_effects.parquet"
        sc_w = np.zeros(len(active_states), dtype=np.float64)
        if stage3b_conc_pq.exists():
            sc_w = _compute_sc_weights_from_stage3b(stage3b_conc_pq, active_states)
        elif milo_pq.exists():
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
            sc_w = np.asarray([w_map.get(s, 0.0) for s in active_states], dtype=np.float64)
            if float(np.std(sc_w)) > 1e-8:
                sc_w = (sc_w - float(np.mean(sc_w))) / float(np.std(sc_w))

        deg_pq = stage3c_dir / "consensus_metastate_all42_top_degs.parquet"
        state_markers: dict[str, tuple[str, ...]] = {s: () for s in active_states}
        if deg_pq.exists():
            deg_df = pl.read_parquet(deg_pq).sort(["cell_state", "gene_rank"])
            for s in active_states:
                genes = deg_df.filter(pl.col("cell_state") == s)["gene"].to_list()
                state_markers[s] = tuple(str(g) for g in genes[:4])

        return Success(
            DeconvClassifierResources(
                sc_weights=tuple(float(v) for v in sc_w.tolist()),
                state_cols=active_states,
                reference_matrix=ref_maybe,
                fractions_df=frac_df,
                state_markers=state_markers,
            )
        )
    except Exception as exc:
        return Failure(f"Failed loading Consensus-Meta42 resources from {stage3c_dir}: {exc}")


def deconvolve_rows_instaprism_em(
    y_calibrated: npt.NDArray[np.float64],
    phi_sub: npt.NDArray[np.float64],
    n_iter: int = 60,
) -> npt.NDArray[np.float64]:
    """Row-independent vectorized InstaPrism multiplicative EM deconvolution (0.0 cross-sample coupling).

    Each row `n` of `y_calibrated` (shape `N x G`) updates strictly from its own gene vector and
    `phi_sub` (shape `K x G`), guaranteeing bit-for-bit invariance to peer rows `m != n`.
    """
    n_samples = y_calibrated.shape[0]
    k_states = phi_sub.shape[0]
    if n_samples == 0:
        return np.empty((0, k_states), dtype=np.float64)

    s_k = np.maximum(np.sum(phi_sub, axis=1), 1e-12)
    norm_phi = phi_sub / s_k[:, None]
    norm_phi_t = np.ascontiguousarray(norm_phi.T)

    y_clean = np.clip(np.nan_to_num(y_calibrated, nan=0.0, posinf=0.0, neginf=0.0), 0.0, None)
    row_totals = np.sum(y_clean, axis=1)
    theta = np.full((n_samples, k_states), 1.0 / float(k_states), dtype=np.float64)

    for _ in range(max(n_iter, 1)):
        recon = np.maximum(theta @ norm_phi, 1e-15)
        ratio = y_clean / recon
        updated = theta * (ratio @ norm_phi_t)
        u_sum = np.maximum(np.sum(updated, axis=1, keepdims=True), 1e-15)
        theta = updated / u_sum

    corr = theta / s_k[None, :]
    c_sum = np.sum(corr, axis=1, keepdims=True)
    valid_rows = (row_totals > 0.0) & np.isfinite(c_sum[:, 0]) & (c_sum[:, 0] > 0.0)
    uniform = np.full((n_samples, k_states), 1.0 / float(k_states), dtype=np.float64)
    return np.asarray(
        np.where(valid_rows[:, None], corr / np.maximum(c_sum, 1e-15), uniform),
        dtype=np.float64,
    )


def _fit_and_deconvolve_training_cohorts(
    train_cohorts: Sequence[MultiOmicCohort],
    ref: SingleCellReferenceMatrix,
) -> Result[tuple[FittedDeconvPlatformStats, dict[int, tuple[list[str], npt.NDArray[np.float64]]]], str]:
    """Fit gene-level log2(TPM + 1) platform baseline strictly across `train_cohorts` and deconvolve them in one pass."""
    non_empty = [tc for tc in train_cohorts if not tc.expression_tpm.is_empty()]
    if not non_empty:
        return Failure("No non-empty training expression matrices available for deconvolution.")

    common_cols = set(non_empty[0].expression_tpm.columns) - {"sample_id"}
    for tc in non_empty[1:]:
        common_cols &= set(tc.expression_tpm.columns) - {"sample_id"}

    ref_idx_list: list[int] = []
    shared_genes: list[str] = []
    for idx, g in enumerate(ref.gene_names):
        if g in common_cols:
            ref_idx_list.append(idx)
            shared_genes.append(g)

    if len(shared_genes) < 8:
        return Failure(
            f"Too few shared genes ({len(shared_genes)}) between training cohorts and single-cell reference."
        )

    per_cohort_log: list[tuple[int, list[str], npt.NDArray[np.float64]]] = []
    for tc in non_empty:
        sids_tc = tc.expression_tpm["sample_id"].to_list()
        raw_tc = tc.expression_tpm.select(shared_genes).to_numpy().astype(np.float64)
        log_tc = np.log2(np.clip(np.nan_to_num(raw_tc, nan=0.0), 0.0, None) + 1.0)
        per_cohort_log.append((id(tc), sids_tc, log_tc))

    pooled_log = np.vstack([blk for _, _, blk in per_cohort_log])
    mu = np.nan_to_num(np.nanmean(pooled_log, axis=0), nan=0.0)
    sd = np.maximum(np.nan_to_num(np.nanstd(pooled_log, axis=0, ddof=0), nan=1.0), 1e-6)

    phi_sub = ref.phi_matrix[:, ref_idx_list]
    row_sums = np.maximum(np.sum(phi_sub, axis=1, keepdims=True), 1e-12)
    ref_gene_baseline = np.mean(phi_sub / row_sums, axis=0, keepdims=True)

    z_pooled = (pooled_log - mu[None, :]) / sd[None, :]
    y_cal_pooled = ref_gene_baseline * np.exp2(0.70 * np.clip(z_pooled, -4.0, 4.0))
    theta_pooled = deconvolve_rows_instaprism_em(y_cal_pooled, phi_sub, n_iter=ref.deconv_iters)

    deconv_by_obj: dict[int, tuple[list[str], npt.NDArray[np.float64]]] = {}
    offset = 0
    for obj_id, sids_tc, _ in per_cohort_log:
        n_c = len(sids_tc)
        deconv_by_obj[obj_id] = (sids_tc, theta_pooled[offset : offset + n_c])
        offset += n_c

    stats = FittedDeconvPlatformStats(
        shared_genes=tuple(shared_genes),
        ref_gene_indices=tuple(ref_idx_list),
        gene_log2_mean=tuple(float(v) for v in mu.tolist()),
        gene_log2_std=tuple(float(v) for v in sd.tolist()),
    )
    return Success((stats, deconv_by_obj))


def _deconvolve_cohort_with_frozen_stats(
    cohort: MultiOmicCohort,
    ref: SingleCellReferenceMatrix,
    stats: FittedDeconvPlatformStats,
) -> Result[tuple[list[str], npt.NDArray[np.float64]], str]:
    """Deconvolve `cohort` strictly pointwise using frozen training `FittedDeconvPlatformStats`."""
    if cohort.expression_tpm.is_empty():
        return Failure(f"Cohort '{cohort.cohort_id}' has empty expression matrix.")

    cols = set(cohort.expression_tpm.columns)
    present_mask = [g in cols for g in stats.shared_genes]
    if sum(present_mask) < 8:
        return Failure(
            f"Too few reference genes ({sum(present_mask)}) present in cohort '{cohort.cohort_id}'."
        )

    sids = cohort.expression_tpm["sample_id"].to_list()
    active_genes = [g for g, ok in zip(stats.shared_genes, present_mask) if ok]
    active_ref_idx = [r_i for r_i, ok in zip(stats.ref_gene_indices, present_mask) if ok]
    mu_arr = np.asarray([m for m, ok in zip(stats.gene_log2_mean, present_mask) if ok], dtype=np.float64)
    sd_arr = np.maximum(
        np.asarray([s for s, ok in zip(stats.gene_log2_std, present_mask) if ok], dtype=np.float64),
        1e-6,
    )

    raw_tpm = cohort.expression_tpm.select(active_genes).to_numpy().astype(np.float64)
    log_expr = np.log2(np.clip(np.nan_to_num(raw_tpm, nan=0.0), 0.0, None) + 1.0)
    z_train_anchored = (log_expr - mu_arr[None, :]) / sd_arr[None, :]

    phi_sub = ref.phi_matrix[:, active_ref_idx]
    row_sums = np.maximum(np.sum(phi_sub, axis=1, keepdims=True), 1e-12)
    ref_gene_baseline = np.mean(phi_sub / row_sums, axis=0, keepdims=True)
    y_calibrated = ref_gene_baseline * np.exp2(0.70 * np.clip(z_train_anchored, -4.0, 4.0))

    theta_mat = deconvolve_rows_instaprism_em(y_calibrated, phi_sub, n_iter=ref.deconv_iters)
    return Success((sids, theta_mat))


def _build_deconv_sample_map(frac_df: pl.DataFrame) -> dict[str, frozenset[str]]:
    """Map each `cohort_id` to its set of stripped `sample_id`s present in `fractions_df`."""
    out: dict[str, frozenset[str]] = {}
    if frac_df.is_empty() or "cohort" not in frac_df.columns or "sample_id" not in frac_df.columns:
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


def _lookup_cached_fractions(
    cohort: MultiOmicCohort,
    resources: DeconvClassifierResources,
) -> Result[tuple[list[str], npt.NDArray[np.float64]], str]:
    """Extract pre-supplied fraction rows when `reference_matrix` is `Nothing` (synthetic test fallback)."""
    state_cols = list(resources.state_cols)
    if resources.fractions_df.is_empty():
        return Failure("No single-cell reference_matrix or fractions_df configured.")

    if "_source_cohort" in cohort.clinical_annotations.columns:
        src_df = cohort.clinical_annotations.select(["sample_id", "_source_cohort"]).unique(
            subset=["sample_id"], maintain_order=True
        )
        key_rows: list[pl.DataFrame] = []
        for src_cid in src_df["_source_cohort"].unique().to_list():
            c_str = str(src_cid)
            pfx_raw = f"{c_str}__"
            pfx_join = f"{c_str}::"
            sub_f = (
                resources.fractions_df.filter(pl.col("cohort") == c_str)
                .with_columns(
                    pl.concat_str([pl.lit(pfx_join), pl.col("sample_id").str.replace(f"^{pfx_raw}", "")]).alias(
                        "sample_id"
                    )
                )
                .select(["sample_id", *state_cols])
            )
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

    order_df = pl.DataFrame({"sample_id": list(cohort.sample_ids)})
    joined = order_df.join(cohort_frac, on="sample_id", how="inner")
    if joined.is_empty():
        return Failure(f"Zero intersecting samples in '{cohort.cohort_id}'.")
    return Success((joined["sample_id"].to_list(), joined.select(state_cols).to_numpy().astype(np.float64)))


def _fractions_to_pointwise_features(
    cohort: MultiOmicCohort,
    sample_ids: Sequence[str],
    theta_mat: npt.NDArray[np.float64],
    resources: DeconvClassifierResources,
    include_rna_markers: bool,
) -> Result[tuple[list[str], npt.NDArray[np.float64], npt.NDArray[np.float64]], str]:
    """Map per-sample simplex proportions `theta_mat` into strictly sample-centered compositional features."""
    sc_weights = np.asarray(resources.sc_weights, dtype=np.float64)
    sids_list = list(sample_ids)

    log2_theta = np.log2(np.clip(theta_mat, 0.0, None) + 1e-4)
    clr_mat = log2_theta - np.mean(log2_theta, axis=1, keepdims=True)
    vst_raw = np.arcsin(np.sqrt(np.clip(theta_mat, 0.0, 1.0)))
    vst_rel = vst_raw - np.mean(vst_raw, axis=1, keepdims=True)

    sc_clr_prior = clr_mat @ sc_weights
    pos_mask = sc_weights > 0.35
    neg_mask = sc_weights < -0.35
    antag_clr = (
        (np.mean(clr_mat[:, pos_mask], axis=1) if np.any(pos_mask) else np.zeros(len(sids_list), dtype=np.float64))
        - (np.mean(clr_mat[:, neg_mask], axis=1) if np.any(neg_mask) else np.zeros(len(sids_list), dtype=np.float64))
    )

    if not include_rna_markers:
        x_pure = np.column_stack([clr_mat, vst_rel, sc_clr_prior, antag_clr])
        return Success((sids_list, x_pure, sc_clr_prior))

    needed_deg_genes = sorted({
        g for g_tup in resources.state_markers.values() for g in g_tup if g in cohort.expression_tpm.columns
    })
    expr_slim = cohort.expression_tpm.select(["sample_id", *needed_deg_genes])
    idx_df = pl.DataFrame({"sample_id": sids_list, "_row_idx": list(range(len(sids_list)))})
    joined_expr = idx_df.join(expr_slim, on="sample_id", how="inner")
    if joined_expr.is_empty():
        return Failure(f"Zero intersecting RNA and fraction samples in '{cohort.cohort_id}'.")

    kept_idx = joined_expr["_row_idx"].to_numpy().astype(np.intp)
    kept_sids = joined_expr["sample_id"].to_list()
    clr_sub = clr_mat[kept_idx]
    vst_sub = vst_rel[kept_idx]
    sc_clr_sub = sc_clr_prior[kept_idx]
    antag_clr_sub = antag_clr[kept_idx]

    expr_cols = set(joined_expr.columns)
    marker_cols: list[npt.NDArray[np.float64]] = []
    for s in resources.state_cols:
        avail_g = [g for g in resources.state_markers.get(s, ()) if g in expr_cols]
        if avail_g:
            g_mat = np.log2(np.clip(joined_expr.select(avail_g).to_numpy().astype(np.float64), 0.0, None) + 1.0)
            marker_cols.append(np.mean(g_mat, axis=1))
        else:
            marker_cols.append(np.zeros(len(kept_sids), dtype=np.float64))
    marker_mat = np.column_stack(marker_cols)
    marker_rel = marker_mat - np.mean(marker_mat, axis=1, keepdims=True)
    sc_marker_prior = marker_rel @ sc_weights
    antag_marker = (
        (np.mean(marker_rel[:, pos_mask], axis=1) if np.any(pos_mask) else np.zeros(len(kept_sids), dtype=np.float64))
        - (np.mean(marker_rel[:, neg_mask], axis=1) if np.any(neg_mask) else np.zeros(len(kept_sids), dtype=np.float64))
    )
    x_hybrid = np.column_stack([
        clr_sub,
        vst_sub,
        marker_rel,
        sc_clr_sub,
        sc_marker_prior,
        antag_clr_sub,
        antag_marker,
    ])
    raw_prior = 0.5 * sc_clr_sub + 0.5 * sc_marker_prior
    return Success((kept_sids, x_hybrid, raw_prior))


def prepare_symmetric_scaler_and_weights(
    x_tr: npt.NDArray[np.float64],
    y_tr: npt.NDArray[np.int32],
    g_tr: npt.NDArray[np.int32],
    cohort_balanced_weights: bool,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.float64], Maybe[npt.NDArray[np.float64]]]:
    """Compute strictly symmetric train/test scaler `(mu_tr, sd_tr)` and optional within-cohort class weights.

    Unlike within-cohort feature demeaning (which centers training cohorts to 0 while leaving test cohorts
    centered at `mu_grand`), `(x - mu_tr) / sd_tr` is applied identically at train and test time, while
    within-cohort balanced `sample_weight` eliminates prevalence-by-cohort confounding on `y_tr`.
    """
    mu = np.mean(x_tr, axis=0)
    sd = np.maximum(np.std(x_tr, axis=0), 1e-6)
    x_std = (x_tr - mu) / sd

    uniq_g = np.unique(g_tr)
    if not cohort_balanced_weights or len(uniq_g) < 2:
        return x_std, mu, sd, Nothing

    w_c = np.ones(len(y_tr), dtype=np.float64)
    for gid in uniq_g:
        m = g_tr == gid
        yg = y_tr[m]
        n1 = max(int(np.sum(yg == 1)), 1)
        n0 = max(int(np.sum(yg == 0)), 1)
        w_c[m] = np.where(yg == 1, 0.5 * float(len(yg)) / float(n1), 0.5 * float(len(yg)) / float(n0))
    return x_std, mu, sd, Some(w_c)


def fit_l2_logistic_model(
    x_std: npt.NDArray[np.float64],
    y_tr: npt.NDArray[np.int32],
    c_val: float,
    weights_maybe: Maybe[npt.NDArray[np.float64]],
    seed: int,
) -> LogisticRegression:
    """Fit L2-regularized LogisticRegression identically across deconvolution and supervised panel models."""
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
    include_rna_markers: bool = False,
    c_grid: tuple[float, ...] = SHARED_SUPERVISED_C_GRID,
    seed: int = 42,
) -> ClassifierSpec[FittedDeconvMeta42Model]:
    """Create the `Deconvolution_Inference_Our` (`Consensus-Meta42`) strict train->test `ClassifierSpec`."""
    marker_genes = (
        frozenset(g for tup in resources.state_markers.values() for g in tup)
        if include_rna_markers
        else frozenset()
    )
    match resources.reference_matrix:
        case Some(ref_mat):
            req_genes = frozenset(ref_mat.gene_names) | marker_genes
            req_modality: ModalityRequirement = "rna"
            sample_map_maybe: Maybe[Mapping[str, frozenset[str]]] = Nothing
        case _:
            req_genes = marker_genes
            req_modality = "deconvolution"
            sample_map_maybe = Some(_build_deconv_sample_map(resources.fractions_df))

    def _extract_features(
        cohort: MultiOmicCohort,
        plat_maybe: Maybe[FittedDeconvPlatformStats],
    ) -> Result[tuple[list[str], npt.NDArray[np.float64], npt.NDArray[np.float64]], str]:
        match resources.reference_matrix:
            case Some(ref_mat):
                match plat_maybe:
                    case Some(plat_stats):
                        frac_res = _deconvolve_cohort_with_frozen_stats(cohort, ref_mat, plat_stats)
                    case _:
                        return Failure("Missing fitted platform_stats for reference_matrix deconvolution.")
            case _:
                frac_res = _lookup_cached_fractions(cohort, resources)

        return frac_res.bind(
            lambda pair: _fractions_to_pointwise_features(
                cohort, pair[0], pair[1], resources, include_rna_markers
            )
        )

    def _fit(
        train_cohorts: Sequence[MultiOmicCohort],
    ) -> Result[tuple[FittedDeconvMeta42Model, CalibrationParams], str]:
        if not train_cohorts:
            return Failure(f"Cannot fit '{predictor_name}' on empty training cohorts.")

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

        x_blocks: list[npt.NDArray[np.float64]] = []
        pr_blocks: list[npt.NDArray[np.float64]] = []
        y_blocks: list[npt.NDArray[np.int32]] = []
        g_blocks: list[npt.NDArray[np.int32]] = []
        group_map: dict[str, int] = {}

        for tc in train_cohorts:
            feat_res = (
                _fractions_to_pointwise_features(
                    tc,
                    train_deconv_map[id(tc)][0],
                    train_deconv_map[id(tc)][1],
                    resources,
                    include_rna_markers,
                )
                if id(tc) in train_deconv_map
                else _extract_features(tc, plat_maybe)
            )
            match feat_res:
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
        is_multi_cohort = len(train_cohorts) >= 2 and len(uniq_groups) >= 2
        alpha_grid: tuple[float, ...] = (0.0, 0.25, 0.50, 0.75, 1.0)
        weight_opts: tuple[bool, ...] = (False, True) if len(uniq_groups) >= 2 else (False,)
        best_c = 0.025
        best_alpha = 0.50
        best_cbw = len(uniq_groups) >= 2

        oof_best_maybe: Maybe[npt.NDArray[np.float64]] = Nothing

        if n_pos >= 3 and n_neg >= 3 and len(y_tr) >= 12:
            oof_lg: dict[tuple[bool, float], npt.NDArray[np.float64]] = {
                (cbw, cv): np.zeros(len(y_tr), dtype=np.float64)
                for cbw in weight_opts
                for cv in c_grid
            }
            oof_pr = np.zeros(len(y_tr), dtype=np.float64)
            oof_covered = np.zeros(len(y_tr), dtype=bool)

            splits: list[tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]]]
            if is_multi_cohort:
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
                        oof_lg[(cbw, cv)][iva] = (lva - float(np.mean(ltr))) / max(float(np.std(ltr)), 1e-6)

            if int(np.sum(oof_covered)) >= 8 and len(np.unique(y_tr[oof_covered])) == 2:
                best_score = -1.0
                for cbw in weight_opts:
                    for cv in c_grid:
                        for al in alpha_grid:
                            comb = al * oof_lg[(cbw, cv)] + (1.0 - al) * oof_pr
                            if is_multi_cohort:
                                fold_aucs = [
                                    float(roc_auc_score(y_tr[(g_tr == gid) & oof_covered], comb[(g_tr == gid) & oof_covered]))
                                    for gid in uniq_groups
                                    if len(np.unique(y_tr[(g_tr == gid) & oof_covered])) == 2
                                ]
                                score_val = float(np.mean(fold_aucs)) if fold_aucs else 0.5
                            else:
                                score_val = float(roc_auc_score(y_tr[oof_covered], comb[oof_covered]))
                            if score_val > best_score:
                                best_score = score_val
                                best_cbw = cbw
                                best_c = cv
                                best_alpha = al
                                oof_best_maybe = Some(comb[oof_covered])

        x_full_std, mu_full, sd_full, w_full_m = prepare_symmetric_scaler_and_weights(
            x_tr, y_tr, g_tr, best_cbw
        )
        clf_final = fit_l2_logistic_model(x_full_std, y_tr, best_c, w_full_m, seed)
        tr_logits = clf_final.decision_function(x_full_std)
        lg_mu = float(np.mean(tr_logits))
        lg_sd = max(float(np.std(tr_logits)), 1e-6)
        pr_mu = float(np.mean(pr_tr))
        pr_sd = max(float(np.std(pr_tr)), 1e-6)

        tr_comb_z = best_alpha * ((tr_logits - lg_mu) / lg_sd) + (1.0 - best_alpha) * ((pr_tr - pr_mu) / pr_sd)
        match oof_best_maybe:
            case Some(oof_vec) if len(oof_vec) == len(y_tr):
                cal_y = y_tr.astype(np.float64).tolist()
                cal_s = oof_vec.tolist()
            case _:
                cal_y = y_tr.astype(np.float64).tolist()
                cal_s = tr_comb_z.tolist()
        cal_params = fit_calibration_head(cal_y, cal_s)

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
            platform_stats=plat_maybe,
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

        return _extract_features(test_cohort, model.platform_stats).map(_project_deconv)

    return ClassifierSpec(
        predictor_name=predictor_name,
        category=PredictorCategory.CELL_DECONVOLUTION,
        required_modality=req_modality,
        required_genes=req_genes,
        fit_fn=_fit,
        predict_fn=_predict,
        model_type=FittedDeconvMeta42Model,
        deconv_sample_map=sample_map_maybe,
    )


def make_consensus_meta42_hybrid_classifier(
    resources: DeconvClassifierResources,
    predictor_name: str = DECONV_HYBRID_PREDICTOR_ID,
    seed: int = 42,
) -> ClassifierSpec[FittedDeconvMeta42Model]:
    """Optional ablation classifier combining Meta42 deconvoluted fractions with bulk RNA state markers."""
    return make_consensus_meta42_classifier(
        resources=resources,
        predictor_name=predictor_name,
        include_rna_markers=True,
        seed=seed,
    )
