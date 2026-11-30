"""Immutable data models and schemas for multi-omic cohorts, predictors, and benchmark results."""

from __future__ import annotations

from typing import Mapping, Sequence
from pydantic import BaseModel, ConfigDict
import polars as pl
from returns.maybe import Maybe, Nothing

from .types import PredictorCategory


class GenomicVariant(BaseModel):
    """Immutable representation of a genomic somatic alteration."""
    model_config = ConfigDict(frozen=True)

    sample_id: str
    gene: str
    variant_classification: str
    is_frameshift: bool
    is_inactivating: bool


class MultiOmicCohort(BaseModel):
    """Synchronized multi-omic cohort containing bulk transcriptomics and genomics."""
    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    cohort_id: str
    cancer_type: str
    sample_ids: tuple[str, ...]
    expression_tpm: pl.DataFrame          # [sample_id, gene_1, gene_2, ...]
    clinical_annotations: pl.DataFrame    # [sample_id, response_binary, response_recist, biopsy_timepoint]
    tmb_scores: Maybe[pl.DataFrame]       # [sample_id, tmb_per_mb, n_nonsynonymous]
    driver_mutations: Maybe[pl.DataFrame] # [sample_id, gene, variant_classification, is_inactivating]
    cna_scores: Maybe[pl.DataFrame]       # [sample_id, cdkn2a_loss, aneuploidy_score]


class PredictionResult(BaseModel):
    """Immutable output from a response predictor."""
    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    predictor_name: str
    category: PredictorCategory
    predictions: pl.DataFrame  # [sample_id, score, Maybe[probability], Maybe[binary_call]]


class CohortBenchmarkResult(BaseModel):
    """Consolidated performance evaluation for a predictor on a specific cohort."""
    model_config = ConfigDict(frozen=True)

    cohort_id: str
    cancer_type: str
    predictor_name: str
    category: PredictorCategory
    n_samples: int
    n_responders: int
    n_non_responders: int
    time_stratum: str = "Pre"
    response_stratum: str = "Standard"
    roc_auc: float
    roc_auc_ci_lower: float = 0.5
    roc_auc_ci_upper: float = 0.5
    p_value_vs_half: float = 1.0
    pr_auc: float
    pr_auc_ci_lower: float = 0.0
    pr_auc_ci_upper: float = 1.0
    baseline_prevalence: float = 0.5
    delta_pr_auc: float = 0.0
    p_value_prauc: float = 1.0
    accuracy: float = 0.5
    accuracy_ci_lower: float = 0.5
    accuracy_ci_upper: float = 0.5
    p_value_accuracy: float = 1.0
    precision: float = 0.5
    precision_ci_lower: float = 0.0
    precision_ci_upper: float = 1.0
    delta_precision: float = 0.0
    p_value_precision: float = 1.0
    recall: float = 0.5
    recall_ci_lower: float = 0.0
    recall_ci_upper: float = 1.0
    p_value_recall: float = 1.0
    f2_score: float = 0.0
    f2_ci_lower: float = 0.0
    f2_ci_upper: float = 1.0
    f2_baseline: float = 0.388
    delta_f2_score: float = 0.0
    p_value_f2: float = 1.0
    mcc: float = 0.0
    mcc_ci_lower: float = 0.0
    mcc_ci_upper: float = 0.0
    p_value_mcc: float = 1.0
    eval_protocol: str = "loco"
    pooling_strategy: str = "cohort"
    brier_score: float


class CohortPredictabilityResult(BaseModel):
    """Consolidated intrinsic predictability metrics for a cohort across predictors."""
    model_config = ConfigDict(frozen=True)

    cohort_id: str
    cancer_type: str
    time_stratum: str = "Pre"
    response_stratum: str = "Standard"
    pooling_strategy: str = "cohort"
    n_samples: int
    n_responders: int
    baseline_prevalence: float
    mean_roc_auc_rna: float
    median_roc_auc_rna: float
    std_roc_auc_rna: float
    mean_pr_auc_rna: float
    mean_delta_pr_auc_rna: float
    best_predictor_rna: str
    max_roc_auc_rna: float
    mean_roc_auc_all: float
    best_predictor_all: str
    max_roc_auc_all: float
    n_predictors_evaluated: int


class SynergyConfig(BaseModel):
    """Configuration for composite multi-omic DNA-RNA models."""
    model_config = ConfigDict(frozen=True)

    rna_weight: float = 1.0
    tmb_weight: float = 0.5
    enable_antigen_presentation_gating: bool = True
    gating_genes: tuple[str, ...] = ("B2M", "JAK1", "JAK2")


class FittedSignatureReference(BaseModel):
    """Frozen out-of-cohort training statistics for zero-leakage LOCO signature projection."""
    model_config = ConfigDict(frozen=True)

    gene_log2_means: Mapping[str, float]
    gene_log2_stds: Mapping[str, float]
    messina_genes: tuple[str, ...]
    messina_pc1_weights: tuple[float, ...]
    messina_sign: float = 1.0
    tide_ctl_mean: float = 0.0
    tide_ctl_std: float = 1.0
    tide_excl_mean: float = 0.0
    tide_excl_std: float = 1.0
    tmb_log10_mean: float = 0.0
    tmb_log10_std: float = 1.0
    rna_score_means: Mapping[str, float] = {}
    rna_score_stds: Mapping[str, float] = {}
    ap_gating_floors: Mapping[str, float] = {}


def extract_sample_to_patient_map(cohort: MultiOmicCohort) -> dict[str, str]:
    """Map each `sample_id` in `cohort` to a globally canonical `cohort_id::patient_id` key."""
    clin = cohort.clinical_annotations
    cols = set(clin.columns)
    has_src_coh = "_source_cohort" in cols
    pat_col = (
        "_source_patient_id"
        if "_source_patient_id" in cols
        else ("patient_id" if "patient_id" in cols else "")
    )

    select_cols = ["sample_id"]
    if has_src_coh:
        select_cols.append("_source_cohort")
    if pat_col:
        select_cols.append(pat_col)

    lookup: dict[str, str] = {}
    if "sample_id" in cols and not clin.is_empty():
        for row in clin.select(select_cols).iter_rows(named=True):
            sid = str(row["sample_id"])
            src_c = str(row["_source_cohort"]) if has_src_coh and row.get("_source_cohort") else cohort.cohort_id
            clean_sid = sid.removeprefix(f"{src_c}::")
            raw_p = str(row[pat_col]).strip() if pat_col and row.get(pat_col) is not None else ""
            clean_p = raw_p.removeprefix(f"{src_c}::")
            final_p = (
                clean_sid
                if not clean_p or clean_p.lower() in {"nan", "none", "na", "null"}
                else clean_p
            )
            lookup[sid] = f"{src_c}::{final_p}"

    for sid in cohort.sample_ids:
        if sid not in lookup:
            clean_s = sid.removeprefix(f"{cohort.cohort_id}::")
            lookup[sid] = f"{cohort.cohort_id}::{clean_s}"
    return lookup


def extract_canonical_patient_keys(cohort: MultiOmicCohort) -> frozenset[str]:
    """Return globally unique `cohort_id::patient_id` identifiers across all samples in `cohort`."""
    return frozenset(extract_sample_to_patient_map(cohort).values())


def slice_cohort_to_samples(
    cohort: MultiOmicCohort,
    sample_ids: Sequence[str],
) -> MultiOmicCohort:
    """Purely slice all modalities of a MultiOmicCohort to an explicit subset of sample_ids."""
    allowed = set(sample_ids)
    kept_ids = tuple(sid for sid in cohort.sample_ids if sid in allowed)
    if (
        kept_ids == cohort.sample_ids
        and cohort.expression_tpm.height == len(kept_ids)
        and cohort.clinical_annotations.height == len(kept_ids)
    ):
        return cohort
    kept_list = list(kept_ids)

    return MultiOmicCohort(
        cohort_id=cohort.cohort_id,
        cancer_type=cohort.cancer_type,
        sample_ids=kept_ids,
        expression_tpm=cohort.expression_tpm.filter(pl.col("sample_id").is_in(kept_list)),
        clinical_annotations=cohort.clinical_annotations.filter(
            pl.col("sample_id").is_in(kept_list)
        ),
        tmb_scores=cohort.tmb_scores.map(
            lambda df: df.filter(pl.col("sample_id").is_in(kept_list))
        ),
        driver_mutations=cohort.driver_mutations.map(
            lambda df: df.filter(pl.col("sample_id").is_in(kept_list))
        ),
        cna_scores=cohort.cna_scores.map(
            lambda df: df.filter(pl.col("sample_id").is_in(kept_list))
        ),
    )
