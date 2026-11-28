#!/usr/bin/env python3
"""3e1b_benchmark_iatlas_perturbations.py: Strict LOCO Perturbation & Resilience Benchmark.

Executes systematic out-of-sample Leave-One-Cohort-Out (`LOCO`) perturbation sweeps across
all active classifiers (`jitter`, `dropout`, `dilution` applied solely to held-out test expression;
`label_noise` applied solely to training-cohort response labels before refitting) and computes
Predictor Perturbation Resilience Index (`PRI`) metrics across cBioPortal iAtlas baseline cohorts.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import Sequence

import polars as pl
from returns.maybe import Nothing, Some
from returns.result import Failure, Result, Success

REPO_ROOT = Path(__file__).resolve().parents[2]
for extra_path in (
    REPO_ROOT,
    REPO_ROOT / "packages" / "tme_datasets" / "src",
    REPO_ROOT / "packages" / "tme_response" / "src",
):
    if str(extra_path) not in sys.path:
        sys.path.insert(0, str(extra_path))

from tme_datasets.paths import find_repo_root
from tme_response import (
    DEFAULT_IATLAS_COHORTS,
    BiomarkerClassifier,
    MultiOmicCohort,
    StratumFilterConfig,
    build_all_32_classifiers,
    build_all_47_classifiers,
    build_comparator_classifiers,
    build_supervised_panel_classifiers,
    collect_required_genes,
    compute_perturbation_resilience,
    load_consensus_meta42_resources,
    load_multi_omic_cohort,
    run_loco_perturbation_benchmark,
    select_classifiers_by_name,
    slice_cohorts_by_strata,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run strict LOCO perturbation & resilience benchmarks on iAtlas ICB cohorts."
    )
    parser.add_argument(
        "--cohorts",
        type=str,
        default=",".join(DEFAULT_IATLAS_COHORTS),
        help="Comma-separated cohorts to stress-test under LOCO perturbations.",
    )
    parser.add_argument(
        "--classifier-preset",
        type=str,
        choices=["comparators", "all_32", "supervised_panels", "all_32_and_supervised"],
        default="comparators",
        help="Classifier family preset to evaluate uniformly under LOCO perturbations (default: comparators).",
    )
    parser.add_argument(
        "--stage3c-dir",
        type=Path,
        default=Path("data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"),
        help="Stage 3c directory for all_32 presets.",
    )
    parser.add_argument(
        "--predictors",
        type=str,
        default="",
        help="Optional comma-separated subset of predictor_name IDs to run.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("output/manuscript_pipeline/3e1_benchmark_iatlas_icb_predictors"),
        help="Output directory for perturbation .parquet and .csv tables.",
    )
    parser.add_argument(
        "--n-bootstrap",
        type=int,
        default=200,
        help="Number of bootstrap iterations per perturbation point (default: 200).",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        default=False,
        help="Force recomputation even if cached perturbation evaluations exist.",
    )
    return parser.parse_args()


def _resolve_stage3c_dir(explicit: Path, repo_root: Path) -> Result[Path, str]:
    env_data = os.environ.get("TME_DATA_DIR", "").strip()
    candidates: list[Path] = [
        explicit if explicit.is_absolute() else repo_root / explicit,
        repo_root / "output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
        repo_root / "data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
    ]
    if env_data:
        candidates.insert(
            1, Path(env_data) / "output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"
        )
    candidates.append(Path("/storage/halu/data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"))

    for cand in candidates:
        phi_3b = cand.parent / "3b_pan_cohort_unified_deconv_benchmark" / "unified_reference_phi_meta.parquet"
        frac_3c = cand / "fractions" / "raw_instaprism_Consensus-Meta42_on_PanCancer-Combined.parquet"
        if phi_3b.exists() or frac_3c.exists():
            return Success(cand)
    return Failure(f"Could not locate Stage 3b/3c Consensus-Meta42 resources near {explicit}")


def _resolve_classifiers(
    preset: str,
    predictors_csv: str,
    stage3c_dir: Path,
    repo_root: Path,
) -> Result[tuple[BiomarkerClassifier, ...], str]:
    match preset:
        case "comparators":
            base_res: Result[tuple[BiomarkerClassifier, ...], str] = Success(build_comparator_classifiers())
        case "supervised_panels":
            base_res = Success(build_supervised_panel_classifiers())
        case "all_32":
            base_res = _resolve_stage3c_dir(stage3c_dir, repo_root).bind(load_consensus_meta42_resources).map(
                build_all_32_classifiers
            )
        case "all_32_and_supervised":
            base_res = _resolve_stage3c_dir(stage3c_dir, repo_root).bind(load_consensus_meta42_resources).map(
                build_all_47_classifiers
            )
        case other:
            return Failure(f"Unsupported classifier preset: '{other}'.")

    if not predictors_csv.strip():
        return base_res
    names = [p.strip() for p in predictors_csv.split(",") if p.strip()]
    return base_res.bind(lambda clfs: select_classifiers_by_name(clfs, names))


def _load_pre_standard_cohorts(
    cohort_ids: Sequence[str],
    required_genes: frozenset[str],
    repo_root: Path,
) -> tuple[MultiOmicCohort, ...]:
    raw_loaded: list[MultiOmicCohort] = []
    for cid in cohort_ids:
        match load_multi_omic_cohort(cid, repo_root=repo_root, filter_baseline=False):
            case Failure(err):
                print(f"  [SKIPPED] Failed loading {cid}: {err}", flush=True)
            case Success(full_c):
                keep_cols = [
                    "sample_id",
                    *(c for c in full_c.expression_tpm.columns if c in required_genes),
                ]
                raw_loaded.append(
                    MultiOmicCohort(
                        cohort_id=full_c.cohort_id,
                        cancer_type=full_c.cancer_type,
                        sample_ids=full_c.sample_ids,
                        expression_tpm=full_c.expression_tpm.select(keep_cols)
                        if required_genes
                        else full_c.expression_tpm,
                        clinical_annotations=full_c.clinical_annotations,
                        tmb_scores=full_c.tmb_scores,
                        driver_mutations=full_c.driver_mutations,
                        cna_scores=full_c.cna_scores,
                    )
                )
    sliced = slice_cohorts_by_strata(
        raw_loaded,
        config=StratumFilterConfig(min_samples=10, min_class_samples=3, selected_strata=Some(("Pre_Standard",))),
    )
    return sliced.get("Pre_Standard", ())


def main() -> None:
    args = parse_args()
    repo_root = find_repo_root()
    output_dir = args.output_dir if args.output_dir.is_absolute() else repo_root / args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    pert_pq = output_dir / "perturbation_benchmark_metrics.parquet"
    pert_csv = output_dir / "perturbation_benchmark_metrics.csv"

    if pert_pq.exists() and not args.force:
        pert_benchmark_df = pl.read_parquet(pert_pq)
        print(f"Loaded cached LOCO perturbation metrics: {pert_pq} ({len(pert_benchmark_df)} rows)", flush=True)
    else:
        match _resolve_classifiers(args.classifier_preset, args.predictors, args.stage3c_dir, repo_root):
            case Failure(err):
                print(f"Classifier configuration error: {err}", file=sys.stderr)
                sys.exit(1)
            case Success(classifiers):
                pass

        req_genes = collect_required_genes(classifiers)
        pert_cohort_ids = [c.strip() for c in args.cohorts.split(",") if c.strip()]
        pre_cohorts = _load_pre_standard_cohorts(pert_cohort_ids, req_genes, repo_root)
        print(
            f"=== Running Strict LOCO Perturbation Benchmark ({len(pre_cohorts)} Pre_Standard Cohorts x {len(classifiers)} Classifiers) ===",
            flush=True,
        )

        match run_loco_perturbation_benchmark(
            cohorts=pre_cohorts,
            classifiers=classifiers,
            sweep_config=Nothing,
            n_bootstrap=args.n_bootstrap,
        ):
            case Failure(err):
                print(f"LOCO perturbation benchmark failed: {err}", file=sys.stderr)
                sys.exit(1)
            case Success(pert_df):
                pert_benchmark_df = pert_df

        pert_benchmark_df.write_parquet(pert_pq)
        pert_benchmark_df.write_csv(pert_csv)
        print(f"Saved: {pert_pq} ({len(pert_benchmark_df)} records)", flush=True)
        print(f"Saved: {pert_csv}", flush=True)

    match compute_perturbation_resilience(pert_benchmark_df):
        case Success(resilience_df):
            resil_pq = output_dir / "perturbation_resilience_metrics.parquet"
            resil_csv = output_dir / "perturbation_resilience_metrics.csv"
            resilience_df.write_parquet(resil_pq)
            resilience_df.write_csv(resil_csv)
            print(f"Saved: {resil_pq}", flush=True)
            print(f"Saved: {resil_csv}", flush=True)
        case Failure(err):
            print(f"Failed to compute resilience index: {err}", flush=True)

    print("\n=== LOCO Perturbation Benchmark Finished Successfully ===", flush=True)


if __name__ == "__main__":
    main()
