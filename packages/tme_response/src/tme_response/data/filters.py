"""Pure functional sample filtering, combinatorial stratum slicing, and cohort concatenation."""

from __future__ import annotations

from typing import Sequence
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success

from ..schemas import MultiOmicCohort, slice_cohort_to_samples
from ..types import BiopsyTimepoint


class StratumFilterConfig(BaseModel):
    """Immutable configuration for combinatorial clinical stratum slicing."""
    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    min_samples: int = 10
    min_class_samples: int = 3
    selected_strata: Maybe[tuple[str, ...]] = Nothing


def _deduplicate_single_biopsy_per_patient(clinical_df: pl.DataFrame) -> pl.DataFrame:
    """Retain at most one biopsy per patient deterministically when `patient_id` is present."""
    if "patient_id" not in clinical_df.columns or clinical_df.is_empty():
        return clinical_df
    dedup_key = (
        pl.format("{}::{}", pl.col("_source_cohort"), pl.col("patient_id"))
        if "_source_cohort" in clinical_df.columns
        else pl.col("patient_id").cast(pl.String)
    )
    return (
        clinical_df.with_columns(dedup_key.alias("_pat_dedup_key"))
        .unique(subset=["_pat_dedup_key"], maintain_order=True)
        .drop("_pat_dedup_key")
    )


def filter_baseline_samples(
    clinical_df: pl.DataFrame,
    allow_unknown_timepoint: bool = True,
) -> Result[pl.DataFrame, str]:
    """Filter clinical annotations to keep one pre-treatment sample per patient with known response."""
    try:
        required_cols = {"sample_id", "response_binary"}
        missing = required_cols - set(clinical_df.columns)
        if missing:
            return Failure(f"Missing required columns in clinical annotations: {missing}")

        has_tp = "biopsy_timepoint" in clinical_df.columns
        has_explicit_tp = (
            bool(
                clinical_df["biopsy_timepoint"]
                .cast(pl.String)
                .is_in([
                    BiopsyTimepoint.PRE.value,
                    BiopsyTimepoint.ON_TREATMENT.value,
                    BiopsyTimepoint.POST.value,
                ])
                .any()
            )
            if has_tp and not clinical_df.is_empty()
            else False
        )

        allowed_timepoints = [BiopsyTimepoint.PRE.value]
        if allow_unknown_timepoint and not has_explicit_tp:
            allowed_timepoints.append(BiopsyTimepoint.UNKNOWN.value)

        filtered_raw = clinical_df.filter(
            pl.col("response_binary").is_not_null()
            & pl.col("response_binary").cast(pl.Float64).is_finite()
            & (
                (
                    pl.col("biopsy_timepoint").is_in(allowed_timepoints)
                    | (
                        pl.col("biopsy_timepoint").is_null()
                        if (allow_unknown_timepoint and not has_explicit_tp)
                        else pl.lit(False)
                    )
                )
                if has_tp
                else pl.lit(True)
            )
        )
        filtered = _deduplicate_single_biopsy_per_patient(filtered_raw)

        return (
            Failure("No baseline pre-treatment samples with valid response were found.")
            if filtered.is_empty()
            else Success(filtered)
        )
    except Exception as exc:
        return Failure(f"Error filtering baseline samples: {exc}")


def generate_combinatorial_strata(
    clinical_df: pl.DataFrame,
    min_samples: int = 10,
    min_class_samples: int = 3,
    selected_strata: Maybe[tuple[str, ...]] = Nothing,
) -> dict[str, pl.DataFrame]:
    """Generate valid combinatorial strata of biopsy timepoints x response definitions."""
    strata: dict[str, pl.DataFrame] = {}

    has_tp = "biopsy_timepoint" in clinical_df.columns
    has_recist = "response_recist" in clinical_df.columns
    has_explicit_tp = (
        bool(
            clinical_df["biopsy_timepoint"]
            .cast(pl.String)
            .is_in(["Pre", "On-Treatment", "Post"])
            .any()
        )
        if has_tp and not clinical_df.is_empty()
        else False
    )

    time_filters = {
        "Pre": (
            (
                pl.col("biopsy_timepoint") == "Pre"
                if has_explicit_tp
                else (
                    pl.col("biopsy_timepoint").is_in(["Pre", "Unknown"])
                    | pl.col("biopsy_timepoint").is_null()
                )
            )
            if has_tp
            else pl.lit(True)
        ),
        "On": (
            pl.col("biopsy_timepoint").is_in(["On-Treatment", "Post"])
            if has_tp
            else pl.lit(False)
        ),
        "All": pl.lit(True),
    }

    resp_filters = {
        "Standard": pl.col("response_binary").is_finite(),
        "Extreme": (
            pl.col("response_recist").is_in(["CR", "PR", "PD"])
            if has_recist
            else pl.col("response_binary").is_finite()
        ),
    }

    allowed_keys: set[str] = selected_strata.map(set).value_or(set())

    for t_name, t_cond in time_filters.items():
        for r_name, r_cond in resp_filters.items():
            skey = f"{t_name}_{r_name}"
            if allowed_keys and skey not in allowed_keys:
                continue
            sub = clinical_df.filter(t_cond & r_cond)
            if sub.is_empty():
                continue

            if t_name in ("Pre", "On"):
                sub = _deduplicate_single_biopsy_per_patient(sub)

            if r_name == "Extreme" and has_recist:
                sub = sub.with_columns(
                    pl.when(pl.col("response_recist").is_in(["CR", "PR"]))
                    .then(1.0)
                    .otherwise(0.0)
                    .alias("response_binary")
                )

            n_total = len(sub)
            n_resp = int(sub["response_binary"].sum() or 0)
            n_non = n_total - n_resp

            if (
                n_total >= min_samples
                and n_resp >= min_class_samples
                and n_non >= min_class_samples
            ):
                strata[skey] = sub

    return strata


def slice_cohorts_by_strata(
    cohorts: Sequence[MultiOmicCohort],
    config: StratumFilterConfig = StratumFilterConfig(),
) -> dict[str, tuple[MultiOmicCohort, ...]]:
    """Purely slice a sequence of cohorts into aligned per-stratum MultiOmicCohort tuples."""
    by_stratum: dict[str, list[MultiOmicCohort]] = {}
    for cohort in cohorts:
        strata_clin = generate_combinatorial_strata(
            cohort.clinical_annotations,
            min_samples=config.min_samples,
            min_class_samples=config.min_class_samples,
            selected_strata=config.selected_strata,
        )
        for skey, sclin in strata_clin.items():
            sliced = slice_cohort_to_samples(cohort, sclin["sample_id"].to_list())
            by_stratum.setdefault(skey, []).append(
                MultiOmicCohort(
                    cohort_id=sliced.cohort_id,
                    cancer_type=sliced.cancer_type,
                    sample_ids=sliced.sample_ids,
                    expression_tpm=sliced.expression_tpm,
                    clinical_annotations=sclin,
                    tmb_scores=sliced.tmb_scores,
                    driver_mutations=sliced.driver_mutations,
                    cna_scores=sliced.cna_scores,
                )
            )
    return {k: tuple(v) for k, v in sorted(by_stratum.items())}


def concat_cohorts_with_prefix(
    cohorts: Sequence[MultiOmicCohort],
    combined_id: str,
    cancer_type: str,
) -> MultiOmicCohort:
    """Pure concatenation of multiple MultiOmicCohorts using `cohort_id::sample_id` keys."""
    shared_expr_cols = set(cohorts[0].expression_tpm.columns)
    for c in cohorts[1:]:
        shared_expr_cols &= set(c.expression_tpm.columns)
    ordered_expr = ["sample_id", *sorted(shared_expr_cols - {"sample_id"})]

    expr_dfs: list[pl.DataFrame] = []
    clin_dfs: list[pl.DataFrame] = []
    tmb_dfs: list[pl.DataFrame] = []
    drv_dfs: list[pl.DataFrame] = []
    cna_dfs: list[pl.DataFrame] = []
    all_sids: list[str] = []

    for c in cohorts:
        pfx = f"{c.cohort_id}::"
        all_sids.extend(f"{pfx}{s}" for s in c.sample_ids)
        expr_dfs.append(
            c.expression_tpm.select(ordered_expr).with_columns(
                pl.concat_str([pl.lit(pfx), pl.col("sample_id")]).alias("sample_id")
            )
        )
        raw_pat_expr = (
            pl.col("patient_id").cast(pl.String)
            if "patient_id" in c.clinical_annotations.columns
            else pl.col("sample_id").cast(pl.String)
        )
        clin_clean = c.clinical_annotations.with_columns([
            pl.col(col).cast(pl.String)
            for col, dt in zip(c.clinical_annotations.columns, c.clinical_annotations.dtypes)
            if dt in (pl.Categorical, pl.Object)
        ]).with_columns(
            pl.concat_str([pl.lit(pfx), pl.col("sample_id")]).alias("sample_id"),
            pl.concat_str([pl.lit(pfx), raw_pat_expr]).alias("patient_id"),
            raw_pat_expr.alias("_source_patient_id"),
            pl.lit(c.cohort_id).alias("_source_cohort"),
            pl.lit(c.cancer_type).alias("_source_cancer_type"),
        )
        clin_dfs.append(clin_clean)

        match c.tmb_scores:
            case Some(t_df) if not t_df.is_empty():
                tmb_dfs.append(
                    t_df.with_columns(pl.concat_str([pl.lit(pfx), pl.col("sample_id")]).alias("sample_id"))
                )
            case _:
                pass

        match c.driver_mutations:
            case Some(d_df) if not d_df.is_empty():
                drv_dfs.append(
                    d_df.with_columns(pl.concat_str([pl.lit(pfx), pl.col("sample_id")]).alias("sample_id"))
                )
            case _:
                pass

        match c.cna_scores:
            case Some(cn_df) if not cn_df.is_empty():
                cna_dfs.append(
                    cn_df.with_columns(pl.concat_str([pl.lit(pfx), pl.col("sample_id")]).alias("sample_id"))
                )
            case _:
                pass

    return MultiOmicCohort(
        cohort_id=combined_id,
        cancer_type=cancer_type,
        sample_ids=tuple(all_sids),
        expression_tpm=pl.concat(expr_dfs, how="vertical"),
        clinical_annotations=pl.concat(clin_dfs, how="diagonal_relaxed"),
        tmb_scores=Some(pl.concat(tmb_dfs, how="diagonal_relaxed")) if tmb_dfs else Nothing,
        driver_mutations=Some(pl.concat(drv_dfs, how="diagonal_relaxed")) if drv_dfs else Nothing,
        cna_scores=Some(pl.concat(cna_dfs, how="diagonal_relaxed")) if cna_dfs else Nothing,
    )


def split_prefixed_cohort_by_source(cohort: MultiOmicCohort) -> tuple[MultiOmicCohort, ...]:
    """Split a `concat_cohorts_with_prefix` pool back into constituent per-source MultiOmicCohorts."""
    if "_source_cohort" not in cohort.clinical_annotations.columns:
        return (cohort,)

    source_ids = (
        cohort.clinical_annotations.select("_source_cohort")
        .unique(maintain_order=True)["_source_cohort"]
        .to_list()
    )
    parts: list[MultiOmicCohort] = []
    for src_cid in source_ids:
        pfx = f"{src_cid}::"
        sub_clin = cohort.clinical_annotations.filter(pl.col("_source_cohort") == src_cid)
        if sub_clin.is_empty():
            continue
        prefixed_sids = sub_clin["sample_id"].to_list()
        sliced = slice_cohort_to_samples(cohort, prefixed_sids)
        src_cancer = (
            str(sub_clin["_source_cancer_type"][0])
            if "_source_cancer_type" in sub_clin.columns
            else cohort.cancer_type
        )
        strip_expr = pl.col("sample_id").str.replace(f"^{pfx}", "")
        clean_sids = tuple(s.removeprefix(pfx) for s in sliced.sample_ids)

        def _strip_sid_col(df: pl.DataFrame, expr: pl.Expr = strip_expr) -> pl.DataFrame:
            return df.with_columns(expr.alias("sample_id"))

        clean_clin_part = sub_clin.with_columns(strip_expr.alias("sample_id"))
        if "patient_id" in clean_clin_part.columns:
            clean_clin_part = clean_clin_part.with_columns(
                pl.col("patient_id").cast(pl.String).str.replace(f"^{pfx}", "").alias("patient_id")
            )

        parts.append(
            MultiOmicCohort(
                cohort_id=str(src_cid),
                cancer_type=src_cancer,
                sample_ids=clean_sids,
                expression_tpm=sliced.expression_tpm.with_columns(strip_expr.alias("sample_id")),
                clinical_annotations=clean_clin_part,
                tmb_scores=sliced.tmb_scores.map(_strip_sid_col),
                driver_mutations=sliced.driver_mutations.map(_strip_sid_col),
                cna_scores=sliced.cna_scores.map(_strip_sid_col),
            )
        )
    return tuple(parts) if parts else (cohort,)
