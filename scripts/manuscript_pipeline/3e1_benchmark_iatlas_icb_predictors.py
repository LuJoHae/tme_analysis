#!/usr/bin/env python3
"""benchmark_iatlas_icb_predictors.py: Systematic 9-trial LOCO benchmark of ICB predictors on iAtlas cohorts.

Applies all 31 transcriptomic, systems, and multi-omic comparator predictors from tme_response
to the 9 CRI iAtlas cohorts in tme_datasets.
Under `--eval-mode loco` (default), slices each cohort strictly to the target biopsy/response stratum
BEFORE computing any features and fits all multi-sample standardization, PCA loadings, and gating
bounds strictly on the N-1 training cohorts (`fit_signature_reference`) before projecting onto
the held-out test cohort.
Exports tabular per-cohort, pooled, predictability, and DerSimonian-Laird meta-analytic summaries.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Callable, Sequence
import polars as pl
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success

from tme_datasets.genesets.collections import AYERS_T_CELL_INFLAMED_GEP
from tme_datasets.paths import find_repo_root
from tme_response.deconvolution.wrapper import MCP_MARKERS
from tme_response.models.tide import (
    CAF_EXCLUSION_GENES,
    CTL_GENES,
    MDSC_EXCLUSION_GENES,
    TAM_M2_EXCLUSION_GENES,
)
from tme_response.signatures.compass_baselines import (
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
from tme_response.signatures.impres import IMPRES_PAIRS
from tme_response.signatures.ipres import IPRES_CORE_GENES

BENCHMARK_REQUIRED_GENES: frozenset[str] = frozenset({
    "CXCL9", "CD8A", "PDCD1", "CD274", "CTLA4", "GZMA", "PRF1", "PSMB9", "TN-C",
    *(g for pair in IMPRES_PAIRS for g in pair),
    *AYERS_T_CELL_INFLAMED_GEP.genes,
    *IPRES_CORE_GENES,
    *GENEBIO_TARGET_GENES,
    *CD8_DUO_GENES,
    *DAVOLI_CIS_GENES,
    *FEHRENBACHER_TEFF_GENES,
    *FREEMAN_PGM_GENES,
    *HUANG_NRS_GENES,
    *AYERS_IFNG6_GENES,
    *JIANG_CTLS_GENES,
    *JIANG_TAMS_GENES,
    *JIANG_TEXH_GENES,
    *MESSINA_CKS_GENES,
    *NURMIK_CAFS_GENES,
    *ROH_IS_GENES,
    *WU_MIAS_GENES,
    *CRISTESCU_GEP_WEIGHTS.keys(),
    *KONG_NETBIO_PD1_GENES,
    *CTL_GENES,
    *CAF_EXCLUSION_GENES,
    *MDSC_EXCLUSION_GENES,
    *TAM_M2_EXCLUSION_GENES,
    *(g for markers in MCP_MARKERS.values() for g in markers),
})
from tme_response import (
    FittedSignatureReference,
    MultiOmicCohort,
    PredictionResult,
    PredictorCategory,
    apply_antigen_presentation_gating,
    compute_ayers_ifng6_score,
    compute_cd8_duo_score,
    compute_cd8_infiltrate_predictor,
    compute_cohort_predictability,
    compute_cristescu_gep_score,
    compute_cyt_score,
    compute_davoli_cis_score,
    compute_dna_rna_composite,
    compute_fehrenbacher_teff_score,
    compute_freeman_pgm_score,
    compute_genebio_target_score,
    compute_gep_score,
    compute_huang_nrs_score,
    compute_impres_score,
    compute_ipres_score,
    compute_jiang_ctls_score,
    compute_jiang_tams_score,
    compute_jiang_texh_score,
    compute_kong_netbio_score,
    compute_messina_cks_score,
    compute_nurmik_cafs_score,
    compute_roh_is_score,
    compute_single_gene_score,
    compute_tide_score,
    compute_wu_mias_score,
    evaluate_prediction,
    fit_signature_reference,
    load_multi_omic_cohort,
    pool_cohort_stratum_data,
    pool_loco_predictions,
    slice_cohort_to_samples,
    summarize_cross_cohort_metrics,
    with_display_labels,
)

DEFAULT_IATLAS_COHORTS = (
    "Hugo-iAtlas",
    "Riaz-iAtlas",
    "Liu-iAtlas",
    "Gide-iAtlas",
    "Rosenberg-iAtlas",
    "McDermott-iAtlas",
    "Padron-iAtlas",
    "Anders-iAtlas",
    "Choueiri-iAtlas",
)

COMBINED_COHORT_SPECS: dict[str, dict[str, object]] = {
    "Melanoma-Combined": {
        "cancer_type": "Melanoma",
        "cohort_ids": ["Hugo-iAtlas", "Riaz-iAtlas", "Liu-iAtlas", "Gide-iAtlas"],
    },
    "RenalCell-Combined": {
        "cancer_type": "Renal Cell Carcinoma",
        "cohort_ids": ["McDermott-iAtlas", "Choueiri-iAtlas"],
    },
    "PanCancer-Combined": {
        "cancer_type": "Pan-Cancer",
        "cohort_ids": list(DEFAULT_IATLAS_COHORTS),
    },
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Benchmark ICB response predictors on CRI iAtlas cohorts under 9-trial LOCO CV."
    )
    parser.add_argument(
        "--cohorts",
        type=str,
        default=",".join(DEFAULT_IATLAS_COHORTS),
        help="Comma-separated list of iAtlas cohort IDs to benchmark.",
    )
    parser.add_argument(
        "--eval-mode",
        type=str,
        choices=["loco", "in_cohort"],
        default="loco",
        help="Evaluation mode: 'loco' fits multi-sample signature params on N-1 cohorts (default).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("output/manuscript_pipeline/3e1_benchmark_iatlas_icb_predictors"),
        help="Output directory for tabular benchmark results (.parquet, .csv).",
    )
    parser.add_argument(
        "--n-bootstrap",
        type=int,
        default=1000,
        help="Number of bootstrap resamples for 95%% confidence intervals (default: 1000).",
    )
    parser.add_argument(
        "--min-samples",
        type=int,
        default=10,
        help="Minimum required annotated samples per stratum (default: 10).",
    )
    parser.add_argument(
        "--min-class-samples",
        type=int,
        default=3,
        help="Minimum required samples per binary class (default: 3).",
    )
    parser.add_argument(
        "--enable-combined-pools",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Enable combined cancer-type and pan-cancer cohort pools (default: True).",
    )
    return parser.parse_args()


def generate_combinatorial_strata(
    clinical_df: pl.DataFrame,
    min_samples: int = 10,
    min_class_samples: int = 3,
) -> dict[str, pl.DataFrame]:
    """Generate all valid combinatorial strata of timepoints x response definitions."""
    strata: dict[str, pl.DataFrame] = {}

    has_tp = "biopsy_timepoint" in clinical_df.columns
    has_recist = "response_recist" in clinical_df.columns

    time_filters = {
        "Pre": (
            (pl.col("biopsy_timepoint").is_in(["Pre", "Unknown"]) | pl.col("biopsy_timepoint").is_null())
            if has_tp
            else pl.lit(True)
        ),
        "On": (
            pl.col("biopsy_timepoint") == "On-Treatment"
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

    for t_name, t_cond in time_filters.items():
        for r_name, r_cond in resp_filters.items():
            sub = clinical_df.filter(t_cond & r_cond)
            if sub.is_empty():
                continue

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
                strata[f"{t_name}_{r_name}"] = sub

    return strata


def compute_all_cohort_predictors(
    cohort: MultiOmicCohort,
    reference: Maybe[FittedSignatureReference] = Nothing,
) -> list[PredictionResult]:
    """Compute all 31 transcriptomic, systems, and multi-omic predictors for a stratum-sliced cohort."""
    predictors: list[PredictionResult] = []

    # 1. Single-Gene Transcriptomic Predictors (point-wise per sample)
    for g in ("CXCL9", "CD8A", "PDCD1", "CD274", "CTLA4"):
        match compute_single_gene_score(cohort, g):
            case Success(pred):
                predictors.append(pred)
            case Failure(_):
                pass

    # 2. Curated Transcriptomic & COMPASS Table S2 Baselines
    signature_callers: tuple[Callable[[MultiOmicCohort], Result[PredictionResult, str]], ...] = (
        compute_cyt_score,
        compute_impres_score,
        lambda c: compute_gep_score(c, reference=reference),
        lambda c: compute_ipres_score(c, invert_for_response=True, reference=reference),
        compute_genebio_target_score,
        compute_cd8_duo_score,
        compute_davoli_cis_score,
        compute_fehrenbacher_teff_score,
        compute_freeman_pgm_score,
        compute_huang_nrs_score,
        compute_ayers_ifng6_score,
        compute_jiang_ctls_score,
        lambda c: compute_jiang_tams_score(c, invert_for_response=True),
        lambda c: compute_jiang_texh_score(c, invert_for_response=False),
        lambda c: compute_messina_cks_score(c, reference=reference),
        lambda c: compute_nurmik_cafs_score(c, invert_for_response=True),
        compute_roh_is_score,
        lambda c: compute_wu_mias_score(c, reference=reference),
        lambda c: compute_cristescu_gep_score(c, reference=reference),
        compute_kong_netbio_score,
    )

    for caller in signature_callers:
        match caller(cohort):
            case Success(pred):
                predictors.append(pred)
            case Failure(_):
                pass

    # 3. Systems Evasion Model (TIDE)
    match compute_tide_score(cohort, invert_for_response=True, reference=reference):
        case Success(pred):
            predictors.append(pred)
        case Failure(_):
            pass

    # 4. Cellular Infiltrate (MCP-counter CD8 T cells)
    match compute_cd8_infiltrate_predictor(cohort):
        case Success(pred):
            predictors.append(pred)
        case Failure(_):
            pass

    # 5. Standalone Genomic Baseline: TMB + Multi-Omic DNA-RNA Composites
    match cohort.tmb_scores:
        case Some(tmb_df) if not tmb_df.is_empty():
            tmb_pred = PredictionResult(
                predictor_name="TMB_Genomic",
                category=PredictorCategory.GENOMIC,
                predictions=tmb_df.select([
                    pl.col("sample_id"),
                    pl.col("tmb_per_mb").alias("score"),
                ]),
            )
            predictors.append(tmb_pred)

            match compute_single_gene_score(cohort, "CXCL9"):
                case Success(cxcl9_pred):
                    match compute_dna_rna_composite(cohort, cxcl9_pred, reference=reference):
                        case Success(comp_pred):
                            predictors.append(comp_pred)
                        case Failure(_):
                            pass
                case Failure(_):
                    pass

            match compute_gep_score(cohort, reference=reference):
                case Success(gep_pred):
                    match compute_dna_rna_composite(cohort, gep_pred, reference=reference):
                        case Success(comp_pred):
                            predictors.append(comp_pred)
                        case Failure(_):
                            pass
                case Failure(_):
                    pass
        case _:
            pass

    # 6. Antigen Presentation Gating (B2M / JAK1 / JAK2)
    match cohort.driver_mutations:
        case Some(drv_df) if not drv_df.is_empty():
            match compute_single_gene_score(cohort, "CXCL9"):
                case Success(cxcl9_pred):
                    match apply_antigen_presentation_gating(cohort, cxcl9_pred, reference=reference):
                        case Success(gated_pred):
                            predictors.append(gated_pred)
                        case Failure(_):
                            pass
                case Failure(_):
                    pass
        case _:
            pass

    return predictors


def _record_from_result(res: object) -> dict[str, object]:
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


def main() -> None:
    args = parse_args()
    repo_root = find_repo_root()
    output_dir = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    cohort_list = [c.strip() for c in args.cohorts.split(",") if c.strip()]
    print("=== Starting Systematic ICB Response Benchmark ===")
    print(f"Evaluation Mode: {args.eval_mode.upper()}")
    print(f"Target Individual Cohorts ({len(cohort_list)}): {', '.join(cohort_list)}")
    print(f"Output Directory: {output_dir}")
    print(f"Bootstrap Resamples: {args.n_bootstrap}")

    # 1. Load raw cohorts and slice strictly per combinatorial stratum BEFORE computing predictors
    raw_cohorts: dict[str, MultiOmicCohort] = {}
    stratum_sliced_cohorts: dict[str, dict[str, MultiOmicCohort]] = {}

    for cohort_id in cohort_list:
        print(f"\n--- Loading Cohort: {cohort_id} ---")
        match load_multi_omic_cohort(cohort_id, repo_root=repo_root, filter_baseline=False):
            case Failure(err):
                print(f"  [SKIPPED] Failed to load {cohort_id}: {err}")
                continue
            case Success(full_cohort):
                keep_expr_cols = ["sample_id", *(c for c in full_cohort.expression_tpm.columns if c in BENCHMARK_REQUIRED_GENES)]
                cohort = MultiOmicCohort(
                    cohort_id=full_cohort.cohort_id,
                    cancer_type=full_cohort.cancer_type,
                    sample_ids=full_cohort.sample_ids,
                    expression_tpm=full_cohort.expression_tpm.select(keep_expr_cols),
                    clinical_annotations=full_cohort.clinical_annotations,
                    tmb_scores=full_cohort.tmb_scores,
                    driver_mutations=full_cohort.driver_mutations,
                    cna_scores=full_cohort.cna_scores,
                )
                raw_cohorts[cohort_id] = cohort
                strata_clin = generate_combinatorial_strata(
                    cohort.clinical_annotations,
                    min_samples=args.min_samples,
                    min_class_samples=args.min_class_samples,
                )
                print(
                    f"  Loaded {cohort_id} ({cohort.cancer_type}): "
                    f"{len(cohort.sample_ids)} total samples | Valid Strata: {', '.join(strata_clin.keys())}"
                )
                for skey, sclin in strata_clin.items():
                    sliced = slice_cohort_to_samples(cohort, sclin["sample_id"].to_list())
                    # Preserve stratum-specific binary labels (e.g., Extreme CR/PR vs PD)
                    sliced_with_clin = MultiOmicCohort(
                        cohort_id=sliced.cohort_id,
                        cancer_type=sliced.cancer_type,
                        sample_ids=sliced.sample_ids,
                        expression_tpm=sliced.expression_tpm,
                        clinical_annotations=sclin,
                        tmb_scores=sliced.tmb_scores,
                        driver_mutations=sliced.driver_mutations,
                        cna_scores=sliced.cna_scores,
                    )
                    if skey not in stratum_sliced_cohorts:
                        stratum_sliced_cohorts[skey] = {}
                    stratum_sliced_cohorts[skey][cohort_id] = sliced_with_clin

    all_benchmark_records: list[dict[str, object]] = []
    # stratum_key -> cohort_id -> (clinical_df, list[PredictionResult])
    stratum_pred_cache: dict[str, dict[str, tuple[pl.DataFrame, list[PredictionResult]]]] = {}

    # 2. Evaluate Individual Cohorts (9-Trial LOCO CV by default)
    for stratum_key in sorted(stratum_sliced_cohorts.keys()):
        t_stratum, r_stratum = stratum_key.split("_", 1)
        s_cohorts = stratum_sliced_cohorts[stratum_key]
        stratum_pred_cache[stratum_key] = {}
        print(f"\n=== Scoring Stratum {stratum_key} across {len(s_cohorts)} cohorts (mode={args.eval_mode}) ===")

        for held_out_cid, held_out_cohort in s_cohorts.items():
            ref_maybe: Maybe[FittedSignatureReference] = Nothing
            if args.eval_mode == "loco" and len(s_cohorts) >= 2:
                train_cohorts = [c for cid, c in s_cohorts.items() if cid != held_out_cid]
                match fit_signature_reference(train_cohorts):
                    case Success(fitted_ref):
                        ref_maybe = Some(fitted_ref)
                    case Failure(err):
                        print(f"  [WARN] Failed LOCO ref fit for {held_out_cid} ({stratum_key}): {err}")

            preds = compute_all_cohort_predictors(held_out_cohort, reference=ref_maybe)
            stratum_pred_cache[stratum_key][held_out_cid] = (held_out_cohort.clinical_annotations, preds)

            for pred in preds:
                match evaluate_prediction(
                    prediction=pred,
                    clinical_df=held_out_cohort.clinical_annotations,
                    cohort_id=held_out_cohort.cohort_id,
                    cancer_type=held_out_cohort.cancer_type,
                    time_stratum=t_stratum,
                    response_stratum=r_stratum,
                    pooling_strategy="cohort",
                    n_bootstrap=args.n_bootstrap,
                ):
                    case Success(res):
                        all_benchmark_records.append(_record_from_result(res))
                    case Failure(_):
                        continue

    # 3. Process Combined Cohort Pools (LOCO-Standardized, Intra-Cohort Standardized, and Raw)
    if args.enable_combined_pools and stratum_pred_cache:
        print("\n=== Processing Combined Cohort Pools ===")
        for pool_id, pool_spec in COMBINED_COHORT_SPECS.items():
            pool_cancer_type = str(pool_spec["cancer_type"])
            spec_cids = [str(c) for c in pool_spec["cohort_ids"]]  # type: ignore[attr-defined]

            for stratum_key in sorted(stratum_pred_cache.keys()):
                t_stratum, r_stratum = stratum_key.split("_", 1)
                s_cache = stratum_pred_cache[stratum_key]
                strata_tuples: list[tuple[str, pl.DataFrame, Sequence[PredictionResult]]] = [
                    (cid, s_cache[cid][0], s_cache[cid][1])
                    for cid in spec_cids
                    if cid in s_cache
                ]
                if len(strata_tuples) < 2:
                    continue

                # 3a. Strict LOCO-standardized pooling (training-cohort mean/SD only)
                if args.eval_mode == "loco":
                    match pool_loco_predictions(strata_tuples, group_id=pool_id):
                        case Success((loco_clin, loco_preds)):
                            for p in loco_preds:
                                match evaluate_prediction(
                                    prediction=p,
                                    clinical_df=loco_clin,
                                    cohort_id=pool_id,
                                    cancer_type=pool_cancer_type,
                                    time_stratum=t_stratum,
                                    response_stratum=r_stratum,
                                    pooling_strategy="loco_standardized",
                                    n_bootstrap=args.n_bootstrap,
                                ):
                                    case Success(res):
                                        all_benchmark_records.append(_record_from_result(res))
                                    case Failure(_):
                                        continue
                        case Failure(_):
                            pass

                # 3b. Intra-cohort standardized and raw pooling
                for strategy in ("standardized", "raw"):
                    do_std = strategy == "standardized"
                    match pool_cohort_stratum_data(
                        strata_tuples,
                        group_id=pool_id,
                        cancer_type=pool_cancer_type,
                        standardize=do_std,
                    ):
                        case Failure(err):
                            print(f"    Failed pooling {pool_id} ({stratum_key}, {strategy}): {err}")
                            continue
                        case Success((pooled_clin, pooled_preds)):
                            n_total = len(pooled_clin)
                            n_resp = int(pooled_clin["response_binary"].sum() or 0)
                            n_non = n_total - n_resp
                            if (
                                n_total < args.min_samples
                                or n_resp < args.min_class_samples
                                or n_non < args.min_class_samples
                            ):
                                continue

                            for p in pooled_preds:
                                match evaluate_prediction(
                                    prediction=p,
                                    clinical_df=pooled_clin,
                                    cohort_id=pool_id,
                                    cancer_type=pool_cancer_type,
                                    time_stratum=t_stratum,
                                    response_stratum=r_stratum,
                                    pooling_strategy=strategy,
                                    n_bootstrap=args.n_bootstrap,
                                ):
                                    case Success(res):
                                        all_benchmark_records.append(_record_from_result(res))
                                    case Failure(_):
                                        continue

    if not all_benchmark_records:
        print("\n[ERROR] No valid benchmark results generated across cohorts.")
        return

    results_df = pl.DataFrame(all_benchmark_records)
    print(f"\n=== Benchmark Complete: {len(results_df)} evaluations generated ===")

    parquet_path = output_dir / "iatlas_benchmark_metrics.parquet"
    csv_path = output_dir / "iatlas_benchmark_metrics.csv"
    results_df.write_parquet(parquet_path)
    results_df.write_csv(csv_path)
    print(f"Saved: {parquet_path}")
    print(f"Saved: {csv_path}")

    # Export DerSimonian-Laird Cross-Cohort Meta-Analytic Summary on Pre_Standard
    pre_std_cohorts = results_df.filter(
        (pl.col("time_stratum") == "Pre")
        & (pl.col("response_stratum") == "Standard")
        & (pl.col("pooling_strategy") == "cohort")
        & (~pl.col("cohort_id").str.ends_with("-Combined"))
    )
    match summarize_cross_cohort_metrics(with_display_labels(pre_std_cohorts), method="random_effects"):
        case Success(meta_df):
            meta_pq = output_dir / "iatlas_meta_analytic_summary.parquet"
            meta_csv = output_dir / "iatlas_meta_analytic_summary.csv"
            meta_df.write_parquet(meta_pq)
            meta_df.write_csv(meta_csv)
            print(f"Saved: {meta_pq} ({len(meta_df)} predictors)")
        case Failure(err):
            print(f"Failed to compute meta-analytic summary: {err}")

    match compute_cohort_predictability(results_df):
        case Success(predictability_df):
            pred_parquet = output_dir / "cohort_predictability_metrics.parquet"
            pred_csv = output_dir / "cohort_predictability_metrics.csv"
            predictability_df.write_parquet(pred_parquet)
            predictability_df.write_csv(pred_csv)
            print(f"Saved: {pred_parquet}")
        case Failure(err):
            print(f"Failed to compute cohort predictability: {err}")

    print("\n=== Benchmark Pipeline Finished Successfully ===")


if __name__ == "__main__":
    main()
