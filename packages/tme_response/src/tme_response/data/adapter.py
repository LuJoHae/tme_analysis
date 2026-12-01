"""Data adapter bridging tme_datasets AnnData objects into MultiOmicCohort models."""

from __future__ import annotations

from pathlib import Path
from typing import Mapping
import numpy as np
import numpy.typing as npt
import polars as pl
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success

from tme_datasets.paths import find_repo_root, get_raw_dataset_dir
from tme_datasets.preprocessing.metadata import harmonize_obs_metadata
from tme_datasets.query import load_dataset
from tme_datasets.registry import get_dataset_spec, resolve_dataset_id

from ..schemas import MultiOmicCohort
from .filters import filter_baseline_samples
from .genomics import parse_cna_file, parse_maf_mutations


def linearize_samplewise_tpm(
    raw_mat: npt.NDArray[np.float64],
    uns_meta: Mapping[str, object],
) -> npt.NDArray[np.float64]:
    """Convert log-normalized expression to strictly per-sample linear TPM (10^6 row sum, zero peer leakage)."""
    if raw_mat.size == 0:
        return np.asarray(raw_mat, dtype=np.float64)

    clean = np.nan_to_num(np.asarray(raw_mat, dtype=np.float64), nan=0.0, posinf=0.0, neginf=0.0)
    norm_obj = uns_meta.get("normalization")
    norm_scale = (
        str(norm_obj.get("scale", "")).lower()
        if isinstance(norm_obj, Mapping)
        else ""
    )
    norm_method = str(uns_meta.get("normalization_method", "")).lower()
    expr_type = str(uns_meta.get("expression_type", "")).lower()
    explicit_log_flag = bool(uns_meta.get("log1p_transformed")) or ("log1p" in uns_meta)
    log_base_val = uns_meta.get("log_base")

    meta_says_log = (
        explicit_log_flag
        or ("log" in norm_scale)
        or ("log" in norm_method)
        or ("log" in expr_type)
    )
    meta_says_linear = norm_scale in {"linear", "raw_counts"} or norm_method in {
        "tpm",
        "fpkm",
        "rpkm",
        "cpm",
        "raw_counts",
    }
    max_val = float(np.max(clean))
    min_val = float(np.min(clean))
    is_log_scale = meta_says_log or (
        not meta_says_linear and clean.shape[1] >= 200 and max_val < 40.0 and min_val >= -1e-6
    )

    explicit_base2 = str(log_base_val) in {"2", "2.0"} or ("log2" in norm_scale) or ("log2" in norm_method)
    is_natural_log = (
        is_log_scale
        and not explicit_base2
        and (
            any(tok in f"{norm_scale} {norm_method}" for tok in ("log1p", "ln"))
            or (explicit_log_flag and log_base_val is None)
        )
    )
    lin_mat = (
        np.maximum(np.expm1(np.clip(clean, 0.0, 22.0)), 0.0)
        if is_natural_log
        else (
            np.maximum(np.exp2(np.clip(clean, 0.0, 32.0)) - 1.0, 0.0)
            if is_log_scale
            else np.maximum(clean, 0.0)
        )
    )

    if is_log_scale or norm_method in {"upper_quartile_counts", "fpkm", "rpkm", "cpm", "raw_counts"}:
        row_sums = np.sum(lin_mat, axis=1, keepdims=True)
        return np.asarray(
            np.where(row_sums > 1e-12, (lin_mat / np.maximum(row_sums, 1e-12)) * 1e6, 0.0),
            dtype=np.float64,
        )
    return np.asarray(lin_mat, dtype=np.float64)


def _extract_obs_tmb_fallback(
    clinical_df: pl.DataFrame,
    sample_names: tuple[str, ...],
) -> Maybe[pl.DataFrame]:
    """Extract sample-level TMB from harmonized clinical `.obs` columns when raw MAF files are absent."""
    lower_map = {c.lower(): c for c in clinical_df.columns}
    cand_col = next(
        (
            lower_map[k]
            for k in ("tmb_per_mb", "tmb_nonsynonymous", "tmb")
            if k in lower_map
        ),
        "",
    )
    if not cand_col or "sample_id" not in clinical_df.columns:
        return Nothing

    parsed = (
        clinical_df.select([
            pl.col("sample_id").cast(pl.String),
            pl.col(cand_col).cast(pl.Float64, strict=False).alias("tmb_per_mb"),
        ])
        .filter(
            pl.col("sample_id").is_in(list(sample_names))
            & pl.col("tmb_per_mb").is_not_null()
            & pl.col("tmb_per_mb").is_finite()
        )
        .unique(subset=["sample_id"], maintain_order=True)
    )
    return Nothing if parsed.is_empty() else Some(parsed)


def load_multi_omic_cohort(
    cohort_id: str,
    repo_root: Path | None = None,
    filter_baseline: bool = True,
    data_dir: Maybe[Path] = Nothing,
) -> Result[MultiOmicCohort, str]:
    """Load a synchronized bulk multi-omic cohort from tme_datasets.

    Ingests:
      1. Bulk RNA expression matrix (TPM)
      2. Harmonized clinical annotations (RECIST, binary response, timepoint)
      3. Genomic somatic mutations / TMB (if available in raw cache)
      4. Copy number alterations / CNA (if available in raw cache)
    """
    root = repo_root or find_repo_root()
    canonical_id = resolve_dataset_id(cohort_id)

    # 1. Load AnnData from tme_datasets (preserve HUGO gene symbols for signatures)
    match load_dataset(cohort_id, base_dir=root, normalize_ensembl=False, data_dir=data_dir):
        case Failure(err):
            return Failure(f"Failed to load dataset '{cohort_id}': {err}")
        case Success(raw_adata):
            pass

    # 2. Harmonize clinical observations (inject sample_id prior to harmonization so patient_id fallback works)
    obs_with_sid = pl.from_pandas(raw_adata.obs).with_columns(
        pl.Series("sample_id", [str(x) for x in raw_adata.obs_names])
    )
    match harmonize_obs_metadata(obs_with_sid):
        case Failure(err):
            return Failure(f"Failed to harmonize metadata for '{cohort_id}': {err}")
        case Success(harmonized_obs):
            pass

    if "patient_id" not in harmonized_obs.columns:
        harmonized_obs = harmonized_obs.with_columns(pl.col("sample_id").alias("patient_id"))

    # 3. Filter baseline if requested
    if filter_baseline:
        match filter_baseline_samples(harmonized_obs):
            case Failure(err):
                return Failure(f"Baseline filtering failed for '{cohort_id}': {err}")
            case Success(filtered_clinical):
                pass
    else:
        filtered_clinical = harmonized_obs

    valid_samples = set(filtered_clinical["sample_id"].to_list())
    sample_indices = [
        idx for idx, name in enumerate(raw_adata.obs_names)
        if str(name) in valid_samples
    ]

    if not sample_indices:
        return Failure(f"No matching samples after filtering for cohort {cohort_id}")

    # 4. Extract expression matrix (samples x genes), linearize per-sample to 10^6 TPM, and sum duplicate HGNC symbols
    sample_names = tuple(str(raw_adata.obs_names[i]) for i in sample_indices)

    symbol_col = next(
        (c for c in ("gene_name", "hugo_symbol", "original_id") if c in raw_adata.var.columns),
        None,
    )
    raw_genes = (
        tuple(str(g).strip() for g in raw_adata.var[symbol_col])
        if symbol_col
        else tuple(str(g).strip() for g in raw_adata.var_names)
    )

    X_sub = raw_adata.X[sample_indices, :]
    X_dense = X_sub.toarray() if hasattr(X_sub, "toarray") else np.asarray(X_sub, dtype=np.float64)
    uns_map: Mapping[str, object] = raw_adata.uns if isinstance(raw_adata.uns, Mapping) else {}
    X_tpm = linearize_samplewise_tpm(np.asarray(X_dense, dtype=np.float64), uns_map)

    unique_genes: list[str] = []
    gene_to_u_idx: dict[str, int] = {}
    col_src_indices: list[int] = []
    col_dst_indices: list[int] = []
    for g_idx, g_name in enumerate(raw_genes):
        if not g_name or g_name.lower() in {"nan", "none", "<na>"}:
            continue
        if g_name not in gene_to_u_idx:
            gene_to_u_idx[g_name] = len(unique_genes)
            unique_genes.append(g_name)
        col_src_indices.append(g_idx)
        col_dst_indices.append(gene_to_u_idx[g_name])

    if len(unique_genes) == len(raw_genes):
        dedup_tpm = X_tpm
        final_genes = list(raw_genes)
    else:
        dedup_tpm = np.zeros((len(sample_names), len(unique_genes)), dtype=np.float64)
        np.add.at(
            dedup_tpm.T,
            np.asarray(col_dst_indices, dtype=np.intp),
            X_tpm[:, col_src_indices].T,
        )
        final_genes = unique_genes

    expr_schema_cols: dict[str, object] = {"sample_id": list(sample_names)}
    for u_idx, u_name in enumerate(final_genes):
        expr_schema_cols[u_name] = dedup_tpm[:, u_idx]
    expr_df = pl.DataFrame(expr_schema_cols)

    # Cast any categorical columns in filtered_clinical to String to prevent concatenation errors
    filtered_clinical = filtered_clinical.with_columns([
        pl.col(c).cast(pl.String)
        for c, dtype in zip(filtered_clinical.columns, filtered_clinical.dtypes)
        if dtype == pl.Categorical
    ])

    # 5. Extract genomic data from raw download cache if present, with .obs TMB fallback
    raw_dir = get_raw_dataset_dir(canonical_id, repo_root=root, data_dir=data_dir)
    tmb_scores: Maybe[pl.DataFrame] = Nothing
    driver_mutations: Maybe[pl.DataFrame] = Nothing
    cna_scores: Maybe[pl.DataFrame] = Nothing

    if raw_dir.is_dir():
        mut_files = list(raw_dir.rglob("data_mutations.txt")) + list(raw_dir.rglob("*.maf"))
        if mut_files:
            match parse_maf_mutations(mut_files[0]):
                case Success((tmb_df, drv_df)):
                    tmb_sub = tmb_df.filter(pl.col("sample_id").is_in(list(sample_names)))
                    if not tmb_sub.is_empty():
                        tmb_scores = Some(tmb_sub)
                    driver_mutations = Some(drv_df.filter(pl.col("sample_id").is_in(list(sample_names))))
                case Failure(_):
                    pass

        cna_files = list(raw_dir.rglob("data_cna.txt")) + list(raw_dir.rglob("data_linear_cna.txt"))
        if cna_files:
            match parse_cna_file(cna_files[0]):
                case Success(cna_df):
                    cna_scores = Some(cna_df.filter(pl.col("sample_id").is_in(list(sample_names))))
                case Failure(_):
                    pass

    if tmb_scores == Nothing:
        tmb_scores = _extract_obs_tmb_fallback(filtered_clinical, sample_names)

    # Resolve cancer type from spec
    spec_res = get_dataset_spec(cohort_id)
    cancer_type = spec_res.map(lambda s: s.cancer_type).value_or("Pan-Cancer")

    return Success(
        MultiOmicCohort(
            cohort_id=cohort_id,
            cancer_type=cancer_type,
            sample_ids=sample_names,
            expression_tpm=expr_df,
            clinical_annotations=filtered_clinical,
            tmb_scores=tmb_scores,
            driver_mutations=driver_mutations,
            cna_scores=cna_scores,
        )
    )
