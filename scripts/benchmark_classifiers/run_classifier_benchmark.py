#!/usr/bin/env python3
"""run_classifier_benchmark.py: Standalone CLI to train and test ICB response classifiers.

Supports:
  1. Inspecting all available classifiers (`--list-classifiers`)
  2. Training & testing ALL classifiers (`--preset all_32`, `--preset all_47`, `--preset comparators`, etc.)
  3. Training & testing ONE specific classifier (`--classifier Gene_CXCL9`)
  4. Training & testing ONE (or more) classifier(s) head-to-head against the default simple
     competitor group (`--classifier Supervised_Ayers_GEP --vs-simple`)
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path
from typing import Final, Literal, Mapping, Sequence, assert_never, cast, get_args

import polars as pl
from pydantic import BaseModel, ConfigDict, TypeAdapter, ValidationError
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success

REPO_ROOT: Final[Path] = Path(__file__).resolve().parents[2]
for _extra_path in (
    REPO_ROOT,
    REPO_ROOT / "packages" / "tme_datasets" / "src",
    REPO_ROOT / "packages" / "tme_response" / "src",
):
    if str(_extra_path) not in sys.path:
        sys.path.insert(0, str(_extra_path))

from tme_datasets.paths import (
    DataPathsConfig,
    find_repo_root,
    get_data_paths,
    is_cscs_environment,
    is_store_path,
)
from tme_response import (
    CLASSIFIER_PRESETS,
    DECONV_PREDICTOR_NAMES,
    DECONV_PRESETS,
    DEFAULT_IATLAS_COHORTS,
    DEFAULT_IATLAS_COMBINED_POOLS,
    DEFAULT_SIMPLE_COMPETITORS,
    BenchmarkConfig,
    BenchmarkSuiteOutput,
    BiomarkerClassifier,
    ClassifierPreset,
    DeconvClassifierResources,
    EvaluationMode,
    MultiOmicCohort,
    StratumFilterConfig,
    build_full_classifier_catalog,
    collect_required_genes,
    compute_perturbation_resilience,
    evaluate_oof_survival_and_dca,
    expand_with_weighted_variant_names,
    get_predictor_display_label,
    load_consensus_meta42_resources,
    load_multi_omic_cohort,
    resolve_classifier_selection,
    run_loco_perturbation_benchmark,
    run_multi_stratum_benchmark,
    slice_cohorts_by_strata,
    summarize_cross_cohort_metrics,
    with_display_labels,
)

CliEvalMode = Literal["both", "loco", "repeated_cv", "holdout"]
CLI_EVAL_MODES: Final[tuple[CliEvalMode, ...]] = cast(tuple[CliEvalMode, ...], get_args(CliEvalMode))


class RunBenchmarkCliConfig(BaseModel):
    """Immutable configuration for standalone classifier training and evaluation."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    preset: ClassifierPreset = "all_32"
    target_classifiers: tuple[str, ...] = ()
    vs_simple: bool = False
    include_weighted_variants: bool = False
    eval_mode: CliEvalMode = "both"
    cohort_ids: tuple[str, ...] = DEFAULT_IATLAS_COHORTS
    test_cohort_ids: tuple[str, ...] = ()
    selected_strata: Maybe[tuple[str, ...]] = Nothing
    data_dir: Maybe[Path] = Nothing
    meta42_deconv_dir: Maybe[Path] = Nothing
    output_dir: Path = Path("output/classifier_benchmark")
    n_bootstrap: int = 1000
    cv_folds: int = 5
    cv_repeats: int = 5
    min_samples: int = 10
    min_class_samples: int = 3
    enable_combined_pools: bool = True
    common_sample_intersection: bool = False
    include_survival_dca: bool = False
    include_perturbations: bool = False
    perturbation_bootstrap: int = 200


def validate_cscs_slurm_execution(
    is_cscs: bool,
    env: Mapping[str, str],
    list_only: bool,
) -> Result[bool, str]:
    """Require an active SLURM allocation (`SLURM_JOB_ID` / `SLURM_STEP_ID`) for compute runs on CSCS Eiger."""
    if not is_cscs or list_only:
        return Success(True)
    has_slurm = bool(
        env.get("SLURM_JOB_ID", "").strip()
        or env.get("SLURM_STEP_ID", "").strip()
    )
    return (
        Success(True)
        if has_slurm
        else Failure(
            "Direct compute execution on CSCS Eiger login nodes is prohibited. "
            "Submit via SLURM instead:\n"
            "  sbatch -o \"$SCRATCH/slurm_logs/%x_%j.out\" scripts/benchmark_classifiers/run_classifier_benchmark_eiger.sbatch"
        )
    )


def resolve_effective_data_paths(
    explicit_data_dir: Maybe[Path],
    repo_root: Path,
) -> Result[DataPathsConfig, str]:
    """Resolve `DataPathsConfig` cleanly, capturing `$STORE` runtime I/O violations as `Failure`."""
    resolved_explicit: Maybe[Path] = explicit_data_dir.map(
        lambda p: p if p.is_absolute() else (repo_root / p).resolve()
    )
    try:
        return Success(get_data_paths(repo_root=repo_root, data_dir=resolved_explicit))
    except ValueError as exc:
        return Failure(str(exc))


def resolve_benchmark_output_dir(
    explicit_output_dir: Maybe[Path],
    repo_root: Path,
    data_paths: DataPathsConfig,
    is_cscs: bool,
    env: Mapping[str, str] | None = None,
) -> Result[Path, str]:
    """Resolve benchmark output directory, defaulting to `$SCRATCH/data/output/classifier_benchmark` on CSCS/`$STORE`."""
    use_scratch_root = is_cscs or is_store_path(repo_root, env=env)
    match explicit_output_dir:
        case Some(exp_out):
            base_anchor = data_paths.data_root if use_scratch_root else repo_root
            resolved_out = exp_out.resolve() if exp_out.is_absolute() else (base_anchor / exp_out).resolve()
        case _:
            resolved_out = (
                (data_paths.output_dir / "classifier_benchmark").resolve()
                if use_scratch_root
                else (repo_root / "output" / "classifier_benchmark").resolve()
            )
    return (
        Failure(
            f"Benchmark output directory '{resolved_out}' cannot reside on persistent $STORE. "
            f"Write outputs to $SCRATCH (e.g. '{data_paths.output_dir / 'classifier_benchmark'}')."
        )
        if is_store_path(resolved_out, env=env)
        else Success(resolved_out)
    )


def _has_meta42_deconv_files(cand: Path) -> bool:
    phi_3b = cand.parent / "3b_pan_cohort_unified_deconv_benchmark" / "unified_reference_phi_meta.parquet"
    frac_3c = cand / "fractions" / "raw_instaprism_Consensus-Meta42_on_PanCancer-Combined.parquet"
    return phi_3b.exists() or frac_3c.exists()


def resolve_meta42_deconv_dir(
    explicit: Maybe[Path],
    repo_root: Path,
    data_root: Maybe[Path] = Nothing,
) -> Result[Path, str]:
    """Locate Consensus-Meta42 single-cell deconvolution reference resources without silent path fallbacks."""
    repo_in_store = is_store_path(repo_root)
    match explicit:
        case Some(exp_path):
            anchor = data_root.value_or(repo_root) if repo_in_store else repo_root
            resolved_exp = exp_path if exp_path.is_absolute() else anchor / exp_path
            if is_store_path(resolved_exp):
                return Failure(
                    f"Consensus-Meta42 deconvolution path '{resolved_exp}' cannot reside on persistent $STORE."
                )
            return (
                Success(resolved_exp)
                if _has_meta42_deconv_files(resolved_exp)
                else Failure(f"Consensus-Meta42 deconvolution resources were not found at explicit path '{resolved_exp}'.")
            )
        case _:
            pass

    match data_root:
        case Some(_):
            effective_data_maybe: Maybe[Path] = data_root
        case _:
            env_data = os.environ.get("TME_DATA_DIR", "").strip()
            env_scratch = os.environ.get("SCRATCH", "").strip()
            effective_data_maybe = (
                Some(Path(env_data))
                if env_data
                else (Some(Path(env_scratch) / "data") if env_scratch else Nothing)
            )

    data_candidates: tuple[Path, ...] = effective_data_maybe.map(
        lambda d_root: (
            d_root / "output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
            d_root / "manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
        )
    ).value_or(())
    repo_candidates: tuple[Path, ...] = (
        ()
        if repo_in_store
        else (
            repo_root / "output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
            repo_root / "data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark",
        )
    )
    local_candidates: tuple[Path, ...] = (
        ()
        if is_cscs_environment()
        else (Path("/storage/halu/data/output/manuscript_pipeline/3c_iatlas_instaprism_milopy_benchmark"),)
    )

    for cand in (*data_candidates, *repo_candidates, *local_candidates):
        if not is_store_path(cand) and _has_meta42_deconv_files(cand):
            return Success(cand)
    return Failure("Consensus-Meta42 deconvolution resources were not found on disk.")


def load_optional_deconv_resources(
    explicit_meta42_deconv: Maybe[Path],
    repo_root: Path,
    data_root: Maybe[Path] = Nothing,
) -> Maybe[DeconvClassifierResources]:
    """Load DeconvClassifierResources as `Some(...)` when present on disk, or `Nothing` otherwise."""
    return (
        resolve_meta42_deconv_dir(explicit_meta42_deconv, repo_root, data_root=data_root)
        .bind(load_consensus_meta42_resources)
        .map(lambda res: Some(res))
        .value_or(Nothing)
    )


def build_catalog_dataframe(
    deconv_resources: Maybe[DeconvClassifierResources] = Nothing,
) -> pl.DataFrame:
    """Build an inspectable Polars DataFrame listing all available classifiers and metadata."""
    all_clfs = build_full_classifier_catalog(deconv_resources)
    simple_set = frozenset(DEFAULT_SIMPLE_COMPETITORS)
    rows = [
        {
            "predictor_name": clf.predictor_name,
            "display_label": get_predictor_display_label(clf.predictor_name),
            "category": clf.category.value,
            "modality": clf.required_modality,
            "n_required_genes": len(clf.required_genes),
            "in_simple_competitors": clf.predictor_name in simple_set,
        }
        for clf in all_clfs
    ]
    return pl.DataFrame(rows)


def resolve_cli_classifiers(
    config: RunBenchmarkCliConfig,
    repo_root: Path,
) -> Result[tuple[BiomarkerClassifier, ...], str]:
    """Resolve the active classifier tuple from CLI flags (`--preset`, `--classifier`, `-w`, `--vs-simple`)."""
    cleaned_targets = tuple(c.strip() for c in config.target_classifiers if c.strip())
    candidate_targets = (
        expand_with_weighted_variant_names(cleaned_targets)
        if (cleaned_targets and config.include_weighted_variants)
        else cleaned_targets
    )
    needs_deconv_attempt = (
        (not cleaned_targets and config.preset in DECONV_PRESETS)
        or any(name in DECONV_PREDICTOR_NAMES for name in candidate_targets)
    )
    deconv_res_result = (
        resolve_meta42_deconv_dir(config.meta42_deconv_dir, repo_root, data_root=config.data_dir).bind(
            load_consensus_meta42_resources
        )
        if needs_deconv_attempt
        else Failure("Deconvolution resources not requested.")
    )
    deconv_maybe: Maybe[DeconvClassifierResources] = (
        deconv_res_result.map(lambda res: Some(res)).value_or(Nothing)
    )

    selection_res = resolve_classifier_selection(
        preset=config.preset,
        target_names=cleaned_targets,
        include_simple_competitors=config.vs_simple,
        include_weighted_variants=config.include_weighted_variants,
        deconv_resources=deconv_maybe,
    )
    match (selection_res, deconv_res_result):
        case (Failure(sel_err), Failure(deconv_err)) if needs_deconv_attempt and "DeconvClassifierResources" in sel_err:
            return Failure(f"{sel_err} ({deconv_err})")
        case _:
            return selection_res


def load_trimmed_cohorts(
    cohort_ids: Sequence[str],
    required_genes: frozenset[str],
    repo_root: Path,
    data_dir: Maybe[Path] = Nothing,
) -> tuple[MultiOmicCohort, ...]:
    """Load requested cohorts and trim expression matrices strictly to `required_genes`."""
    loaded: list[MultiOmicCohort] = []
    for cid in cohort_ids:
        match load_multi_omic_cohort(cid, repo_root=repo_root, filter_baseline=False, data_dir=data_dir):
            case Failure(err):
                print(f"  [SKIPPED] Could not load '{cid}': {err}", flush=True)
            case Success(full_cohort):
                keep_cols = [
                    "sample_id",
                    *(c for c in full_cohort.expression_tpm.columns if c in required_genes),
                ]
                loaded.append(
                    MultiOmicCohort(
                        cohort_id=full_cohort.cohort_id,
                        cancer_type=full_cohort.cancer_type,
                        sample_ids=full_cohort.sample_ids,
                        expression_tpm=full_cohort.expression_tpm.select(keep_cols)
                        if required_genes
                        else full_cohort.expression_tpm,
                        clinical_annotations=full_cohort.clinical_annotations,
                        tmb_scores=full_cohort.tmb_scores,
                        driver_mutations=full_cohort.driver_mutations,
                        cna_scores=full_cohort.cna_scores,
                    )
                )
    return tuple(loaded)


_LEADERBOARD_MEAN_COLS: Final[tuple[str, ...]] = (
    "roc_mean",
    "pr_mean",
    "mcc_mean",
    "f2_mean",
    "recall_mean",
    "precision_mean",
    "accuracy_mean",
    "brier_mean",
)


def format_leaderboard_summary(metrics_df: pl.DataFrame) -> Result[pl.DataFrame, str]:
    """Compute a concise ranked cross-cohort leaderboard across all 8 evaluation metrics."""
    pre_std = metrics_df.filter(
        (pl.col("time_stratum") == "Pre") & (pl.col("response_stratum") == "Standard")
    )
    source_df = pre_std if not pre_std.is_empty() else metrics_df
    ordered_cols = ("predictor_name", "predictor_display", *_LEADERBOARD_MEAN_COLS, "n_cohorts")
    return summarize_cross_cohort_metrics(with_display_labels(source_df), method="random_effects").map(
        lambda df: df.select([c for c in ordered_cols if c in df.columns]).with_columns([
            pl.col(col).round(3) for col in _LEADERBOARD_MEAN_COLS if col in df.columns
        ])
    )


def _write_parquet_and_csv(
    df: pl.DataFrame,
    output_dir: Path,
    stem: str,
    detail: str = "",
) -> Path:
    """Persist a Polars DataFrame as paired `.parquet` and `.csv` artifacts and log the path."""
    pq_path = output_dir / f"{stem}.parquet"
    df.write_parquet(pq_path)
    df.write_csv(output_dir / f"{stem}.csv")
    suffix_note = f" ({detail})" if detail else ""
    print(f"Saved: {pq_path}{suffix_note}", flush=True)
    return pq_path


def _export_suite_artifacts(
    suite: BenchmarkSuiteOutput,
    raw_cohort_map: Mapping[str, MultiOmicCohort],
    output_dir: Path,
    suffix: str,
    enable_combined_pools: bool,
    include_survival_dca: bool,
) -> tuple[Path, ...]:
    """Write benchmark metrics, meta-analytic summaries, predictability, and survival/DCA tables."""
    saved: list[Path] = [
        _write_parquet_and_csv(
            suite.metrics_df,
            output_dir,
            f"benchmark_metrics{suffix}",
            f"{len(suite.metrics_df)} evaluation rows",
        )
    ]
    leaderboard_res = format_leaderboard_summary(suite.metrics_df)

    match suite.meta_summary_df:
        case Some(meta_df):
            saved.append(
                _write_parquet_and_csv(
                    meta_df,
                    output_dir,
                    f"meta_analytic_summary{suffix}",
                    f"{len(meta_df)} predictors",
                )
            )
        case _:
            match leaderboard_res:
                case Success(fallback_meta):
                    saved.append(
                        _write_parquet_and_csv(fallback_meta, output_dir, f"meta_analytic_summary{suffix}")
                    )
                case Failure(_):
                    pass

    if suffix == "":
        match suite.predictability_df:
            case Some(pred_df):
                saved.append(_write_parquet_and_csv(pred_df, output_dir, "cohort_predictability_metrics"))
            case _:
                pass

    oof_pre = suite.out_of_fold_predictions.get("Pre_Standard", {})
    if include_survival_dca and oof_pre:
        pool_tuples = (
            tuple((s.pool_id, s.cancer_type, s.member_cohort_ids) for s in DEFAULT_IATLAS_COMBINED_POOLS)
            if enable_combined_pools
            else ()
        )
        surv_df, dca_df = evaluate_oof_survival_and_dca(
            raw_cohorts=raw_cohort_map,
            oof_predictions_by_cohort=oof_pre,
            combined_pools=pool_tuples,
            n_bootstrap=500,
        )
        if not surv_df.is_empty():
            saved.append(
                _write_parquet_and_csv(
                    surv_df,
                    output_dir,
                    f"survival_benchmark_metrics{suffix}",
                    f"{len(surv_df)} survival records",
                )
            )
        if not dca_df.is_empty():
            saved.append(
                _write_parquet_and_csv(
                    dca_df,
                    output_dir,
                    f"dca_benchmark_metrics{suffix}",
                    f"{len(dca_df)} DCA records",
                )
            )

    match leaderboard_res:
        case Success(board_df):
            label = suffix.lstrip("_").upper() if suffix else "LOCO"
            print(f"\n--- Cross-Cohort Meta-Analytic Leaderboard ({label}) ---", flush=True)
            with pl.Config(tbl_rows=60, tbl_cols=12, tbl_width_chars=140):
                print(board_df, flush=True)
        case Failure(_):
            pass

    return tuple(saved)


class _SuiteRunSpec(BaseModel):
    """Declarative specification for a single out-of-sample evaluation pass."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    label: str
    mode: EvaluationMode
    suffix: str
    eval_cohort_map: Mapping[str, MultiOmicCohort]
    holdout_test: Maybe[Sequence[MultiOmicCohort]] = Nothing
    include_survival_dca: bool


def _resolve_suite_specs(
    config: RunBenchmarkCliConfig,
    cohorts: Sequence[MultiOmicCohort],
    holdout_test_cohorts: Maybe[Sequence[MultiOmicCohort]],
) -> Result[tuple[_SuiteRunSpec, ...], str]:
    """Declaratively map `config.eval_mode` into ordered `_SuiteRunSpec` items."""
    cohort_map = {c.cohort_id: c for c in cohorts}
    loco_spec = _SuiteRunSpec(
        label="LOCO",
        mode=EvaluationMode.LOCO,
        suffix="",
        eval_cohort_map=cohort_map,
        include_survival_dca=config.include_survival_dca,
    )
    cv_spec = _SuiteRunSpec(
        label="Repeated CV",
        mode=EvaluationMode.REPEATED_CV,
        suffix="_cv",
        eval_cohort_map=cohort_map,
        include_survival_dca=False,
    )

    match config.eval_mode:
        case "holdout":
            match holdout_test_cohorts:
                case Some(te_seq) if len(te_seq) > 0:
                    return Success((
                        _SuiteRunSpec(
                            label="Holdout",
                            mode=EvaluationMode.HOLDOUT,
                            suffix="_holdout",
                            eval_cohort_map={c.cohort_id: c for c in te_seq},
                            holdout_test=Some(te_seq),
                            include_survival_dca=config.include_survival_dca,
                        ),
                    ))
                case _:
                    return Failure("Holdout mode requires non-empty `--test-cohorts` disjoint from `--cohorts`.")
        case "loco":
            return Success((loco_spec,))
        case "repeated_cv":
            return Success((cv_spec,))
        case "both":
            return Success((loco_spec, cv_spec))
        case _ as unreachable:
            assert_never(unreachable)


def _run_and_export_suite(
    spec: _SuiteRunSpec,
    config: RunBenchmarkCliConfig,
    cohorts: Sequence[MultiOmicCohort],
    classifiers: Sequence[BiomarkerClassifier],
    stratum_cfg: StratumFilterConfig,
) -> Result[tuple[Path, ...], str]:
    """Execute one `_SuiteRunSpec` and persist its output tables."""
    bench_cfg = BenchmarkConfig(
        mode=spec.mode,
        n_bootstrap=config.n_bootstrap,
        cv_folds=config.cv_folds,
        cv_repeats=config.cv_repeats,
        enable_combined_pools=config.enable_combined_pools,
        common_sample_intersection=config.common_sample_intersection,
    )
    return (
        run_multi_stratum_benchmark(
            raw_cohorts=cohorts,
            classifiers=classifiers,
            config=bench_cfg,
            stratum_config=stratum_cfg,
            holdout_test_cohorts=spec.holdout_test,
            verbose=True,
        )
        .alt(lambda err: f"{spec.label} benchmark failed: {err}")
        .map(
            lambda suite: _export_suite_artifacts(
                suite,
                raw_cohort_map=spec.eval_cohort_map,
                output_dir=config.output_dir,
                suffix=spec.suffix,
                enable_combined_pools=config.enable_combined_pools,
                include_survival_dca=spec.include_survival_dca,
            )
        )
    )


def _run_and_export_perturbations(
    config: RunBenchmarkCliConfig,
    cohorts: Sequence[MultiOmicCohort],
    classifiers: Sequence[BiomarkerClassifier],
) -> Result[tuple[Path, ...], str]:
    """Run optional `Pre_Standard` LOCO perturbation sweeps and persist resilience tables."""
    sliced_pre = slice_cohorts_by_strata(
        cohorts,
        config=StratumFilterConfig(
            min_samples=config.min_samples,
            min_class_samples=config.min_class_samples,
            selected_strata=Some(("Pre_Standard",)),
        ),
    ).get("Pre_Standard", ())
    if len(sliced_pre) < 2:
        return Success(())

    def _save_perturbation_outputs(pert_df: pl.DataFrame) -> tuple[Path, ...]:
        saved: list[Path] = [
            _write_parquet_and_csv(
                pert_df,
                config.output_dir,
                "perturbation_benchmark_metrics",
                f"{len(pert_df)} perturbation records",
            )
        ]
        match compute_perturbation_resilience(pert_df):
            case Success(resil_df):
                saved.append(
                    _write_parquet_and_csv(resil_df, config.output_dir, "perturbation_resilience_metrics")
                )
            case _:
                pass
        return tuple(saved)

    return (
        run_loco_perturbation_benchmark(
            cohorts=sliced_pre,
            classifiers=classifiers,
            sweep_config=Nothing,
            n_bootstrap=config.perturbation_bootstrap,
        )
        .alt(lambda err: f"LOCO perturbation sweep failed: {err}")
        .map(_save_perturbation_outputs)
    )


def execute_benchmark_cli(
    config: RunBenchmarkCliConfig,
    cohorts: Sequence[MultiOmicCohort],
    classifiers: Sequence[BiomarkerClassifier],
    holdout_test_cohorts: Maybe[Sequence[MultiOmicCohort]] = Nothing,
) -> Result[tuple[Path, ...], str]:
    """Execute the configured out-of-sample benchmark modes on pre-loaded `MultiOmicCohort` objects."""
    if not cohorts:
        return Failure("No valid training/evaluation cohorts loaded.")
    if not classifiers:
        return Failure("No classifiers selected for evaluation.")

    if is_store_path(config.output_dir):
        return Failure(
            f"Benchmark output directory '{config.output_dir}' cannot reside on persistent $STORE. "
            "Write outputs to $SCRATCH instead."
        )

    match _resolve_suite_specs(config, cohorts, holdout_test_cohorts):
        case Failure(spec_err):
            return Failure(spec_err)
        case Success(suite_specs):
            pass

    config.output_dir.mkdir(parents=True, exist_ok=True)
    stratum_cfg = StratumFilterConfig(
        min_samples=config.min_samples,
        min_class_samples=config.min_class_samples,
        selected_strata=config.selected_strata,
    )
    saved_paths: list[Path] = []

    for spec in suite_specs:
        match _run_and_export_suite(spec, config, cohorts, classifiers, stratum_cfg):
            case Failure(err):
                return Failure(err)
            case Success(paths):
                saved_paths.extend(paths)

    if config.include_perturbations and config.eval_mode != "holdout":
        match _run_and_export_perturbations(config, cohorts, classifiers):
            case Failure(pert_err):
                return Failure(pert_err)
            case Success(pert_paths):
                saved_paths.extend(pert_paths)

    return Success(tuple(saved_paths))


def build_arg_parser() -> argparse.ArgumentParser:
    """Build command-line argument parser for `run_classifier_benchmark.py`."""
    parser = argparse.ArgumentParser(
        description=(
            "Train and evaluate ICB response classifiers out-of-sample (all classifiers, "
            "a single classifier, or one classifier vs. the default simple competitor group)."
        )
    )
    parser.add_argument(
        "--list-classifiers",
        action="store_true",
        default=False,
        help="Print all available classifier IDs, categories, modalities, and simple-competitor membership, then exit.",
    )
    parser.add_argument(
        "--preset",
        type=str,
        choices=list(CLASSIFIER_PRESETS),
        default="all_32",
        help=(
            "Classifier family preset when --classifier is omitted (default: 'all_32'; fails explicitly if "
            "Consensus-Meta42 resources are missing—use 'comparators' or 'simple_competitors' when running without them)."
        ),
    )
    parser.add_argument(
        "-c",
        "--classifier",
        type=str,
        default="",
        help="Specific predictor_name (or comma-separated list) to train and test (e.g. 'Ayers_GEP' or 'ElasticNet_IMPRES').",
    )
    parser.add_argument(
        "-w",
        "--include-weighted-variants",
        action="store_true",
        default=False,
        help="Automatically include the L2 (Supervised_*), ElasticNet (ElasticNet_*), and Random Forest (RF_*) weighted variants of --classifier.",
    )
    parser.add_argument(
        "--vs-simple",
        action="store_true",
        default=False,
        help="Include the default 8-biomarker simple competitor group (TMB, PD-L1, PD-1, CD8A, CXCL9, CYT, IFNG-6, GEP) alongside --classifier.",
    )
    parser.add_argument(
        "--eval-mode",
        type=str,
        choices=list(CLI_EVAL_MODES),
        default="both",
        help="Out-of-sample protocol: 'loco', 'repeated_cv', 'both' (default), or 'holdout'.",
    )
    parser.add_argument(
        "--cohorts",
        type=str,
        default=",".join(DEFAULT_IATLAS_COHORTS),
        help="Comma-separated cohort IDs (or training cohorts when --eval-mode holdout).",
    )
    parser.add_argument(
        "--test-cohorts",
        type=str,
        default="",
        help="Comma-separated held-out test cohort IDs (required when --eval-mode holdout).",
    )
    parser.add_argument(
        "--strata",
        type=str,
        default="",
        help="Optional comma-separated clinical strata (e.g. 'Pre_Standard,Pre_Extreme'; empty = all valid strata).",
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=None,
        help=(
            "Optional runtime data root override (defaults to $TME_DATA_DIR, "
            "$SCRATCH/data on CSCS Eiger, or <repo_root>/data locally)."
        ),
    )
    parser.add_argument(
        "--meta42-deconv-dir",
        type=Path,
        default=None,
        help="Optional Consensus-Meta42 deconvolution directory path for Deconvolution_Inference_Our resources.",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        default=None,
        help=(
            "Output directory for .parquet and .csv benchmark results "
            "(defaults to $SCRATCH/data/output/classifier_benchmark on CSCS Eiger, or output/classifier_benchmark locally)."
        ),
    )
    parser.add_argument(
        "--n-bootstrap",
        type=int,
        default=1000,
        help="Bootstrap iterations for 95%% CIs and empirical p-values (default: 1000).",
    )
    parser.add_argument(
        "--cv-folds",
        type=int,
        default=5,
        help="Folds K for Repeated Stratified K-Fold CV (default: 5).",
    )
    parser.add_argument(
        "--cv-repeats",
        type=int,
        default=5,
        help="Repeats R for Repeated Stratified K-Fold CV (default: 5).",
    )
    parser.add_argument(
        "--min-samples",
        type=int,
        default=10,
        help="Minimum annotated samples per clinical stratum (default: 10).",
    )
    parser.add_argument(
        "--min-class-samples",
        type=int,
        default=3,
        help="Minimum samples per binary response class (default: 3).",
    )
    parser.add_argument(
        "--enable-combined-pools",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Evaluate combined disease and pan-cancer cohort pools (default: True).",
    )
    parser.add_argument(
        "--common-sample-intersection",
        action="store_true",
        default=False,
        help="Restrict each cohort to samples jointly covered across every active classifier.",
    )
    parser.add_argument(
        "--include-survival-dca",
        action="store_true",
        default=False,
        help="Also evaluate out-of-sample OS/PFS survival (C-index, Cox HR) and DCA net benefit.",
    )
    parser.add_argument(
        "--include-perturbations",
        action="store_true",
        default=False,
        help="Also run LOCO perturbation sweeps (jitter, dropout, dilution, label_noise) and resilience index.",
    )
    parser.add_argument(
        "--perturbation-bootstrap",
        type=int,
        default=200,
        help="Bootstrap iterations per perturbation level when --include-perturbations is set (default: 200).",
    )
    return parser


_PRESET_ADAPTER: Final[TypeAdapter[ClassifierPreset]] = TypeAdapter(ClassifierPreset)
_EVAL_MODE_ADAPTER: Final[TypeAdapter[CliEvalMode]] = TypeAdapter(CliEvalMode)


def parse_eval_mode(raw: str) -> Result[CliEvalMode, str]:
    """Validate `--eval-mode` against `CLI_EVAL_MODES` without silent fallbacks."""
    cleaned = raw.strip()
    try:
        return Success(_EVAL_MODE_ADAPTER.validate_python(cleaned))
    except ValidationError:
        return Failure(
            f"Invalid --eval-mode '{raw}'. Expected one of: {', '.join(CLI_EVAL_MODES)}."
        )


def parse_preset(raw: str) -> Result[ClassifierPreset, str]:
    """Validate `--preset` against `CLASSIFIER_PRESETS` without silent fallbacks."""
    cleaned = raw.strip()
    try:
        return Success(_PRESET_ADAPTER.validate_python(cleaned))
    except ValidationError:
        return Failure(
            f"Invalid --preset '{raw}'. Expected one of: {', '.join(CLASSIFIER_PRESETS)}."
        )


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint returning POSIX exit status."""
    args = build_arg_parser().parse_args(argv)
    repo_root = find_repo_root()
    is_cscs = is_cscs_environment() or is_store_path(repo_root)

    match validate_cscs_slurm_execution(
        is_cscs=is_cscs,
        env=os.environ,
        list_only=bool(args.list_classifiers),
    ):
        case Failure(slurm_err):
            print(f"Environment error: {slurm_err}", file=sys.stderr)
            return 1
        case Success(_):
            pass

    explicit_data_maybe: Maybe[Path] = (
        Some(args.data_dir) if args.data_dir is not None else Nothing
    )
    meta42_deconv_maybe: Maybe[Path] = (
        Some(args.meta42_deconv_dir) if args.meta42_deconv_dir is not None else Nothing
    )
    explicit_out_maybe: Maybe[Path] = (
        Some(args.output_dir) if args.output_dir is not None else Nothing
    )

    match resolve_effective_data_paths(explicit_data_maybe, repo_root):
        case Failure(dp_err):
            print(f"Data path error: {dp_err}", file=sys.stderr)
            return 1
        case Success(data_paths):
            pass

    if args.list_classifiers:
        deconv_opt = load_optional_deconv_resources(
            meta42_deconv_maybe,
            repo_root,
            data_root=Some(data_paths.data_root),
        )
        catalog_df = build_catalog_dataframe(deconv_opt)
        print("=== Registered tme_response Benchmark Classifiers ===", flush=True)
        with pl.Config(tbl_rows=140, tbl_cols=10, tbl_width_chars=150):
            print(catalog_df, flush=True)
        print(f"\nDefault Simple Competitor Group ({len(DEFAULT_SIMPLE_COMPETITORS)}):", flush=True)
        print("  " + ", ".join(DEFAULT_SIMPLE_COMPETITORS), flush=True)
        return 0

    match (parse_preset(str(args.preset)), parse_eval_mode(str(args.eval_mode))):
        case (Failure(preset_err), _):
            print(f"Configuration error: {preset_err}", file=sys.stderr)
            return 1
        case (_, Failure(mode_err)):
            print(f"Configuration error: {mode_err}", file=sys.stderr)
            return 1
        case (Success(valid_preset), Success(valid_eval_mode)):
            pass

    match resolve_benchmark_output_dir(
        explicit_output_dir=explicit_out_maybe,
        repo_root=repo_root,
        data_paths=data_paths,
        is_cscs=is_cscs,
    ):
        case Failure(out_err):
            print(f"Output path error: {out_err}", file=sys.stderr)
            return 1
        case Success(out_dir):
            pass

    strata_tuple = tuple(s.strip() for s in args.strata.split(",") if s.strip())
    selected_strata: Maybe[tuple[str, ...]] = Some(strata_tuple) if strata_tuple else Nothing

    cfg = RunBenchmarkCliConfig(
        preset=valid_preset,
        target_classifiers=tuple(c.strip() for c in str(args.classifier).split(",") if c.strip()),
        vs_simple=bool(args.vs_simple),
        include_weighted_variants=bool(args.include_weighted_variants),
        eval_mode=valid_eval_mode,
        cohort_ids=tuple(c.strip() for c in str(args.cohorts).split(",") if c.strip()),
        test_cohort_ids=tuple(c.strip() for c in str(args.test_cohorts).split(",") if c.strip()),
        selected_strata=selected_strata,
        data_dir=Some(data_paths.data_root),
        meta42_deconv_dir=meta42_deconv_maybe,
        output_dir=out_dir,
        n_bootstrap=int(args.n_bootstrap),
        cv_folds=int(args.cv_folds),
        cv_repeats=int(args.cv_repeats),
        min_samples=int(args.min_samples),
        min_class_samples=int(args.min_class_samples),
        enable_combined_pools=bool(args.enable_combined_pools),
        common_sample_intersection=bool(args.common_sample_intersection),
        include_survival_dca=bool(args.include_survival_dca),
        include_perturbations=bool(args.include_perturbations),
        perturbation_bootstrap=int(args.perturbation_bootstrap),
    )

    match resolve_cli_classifiers(cfg, repo_root):
        case Failure(err):
            print(f"Classifier selection error: {err}", file=sys.stderr)
            return 1
        case Success(classifiers):
            pass

    req_genes = collect_required_genes(classifiers)
    cohorts = load_trimmed_cohorts(cfg.cohort_ids, req_genes, repo_root, data_dir=cfg.data_dir)
    holdout_maybe: Maybe[Sequence[MultiOmicCohort]] = (
        Some(load_trimmed_cohorts(cfg.test_cohort_ids, req_genes, repo_root, data_dir=cfg.data_dir))
        if cfg.eval_mode == "holdout" and cfg.test_cohort_ids
        else Nothing
    )

    names_preview = ", ".join(c.predictor_name for c in classifiers[:6])
    more_tag = f" (+{len(classifiers) - 6} more)" if len(classifiers) > 6 else ""
    print(
        f"=== Running Classifier Benchmark: {len(classifiers)} classifier(s) [{names_preview}{more_tag}] "
        f"| Mode: {cfg.eval_mode.upper()} ===",
        flush=True,
    )

    match execute_benchmark_cli(cfg, cohorts, classifiers, holdout_test_cohorts=holdout_maybe):
        case Failure(err):
            print(f"Benchmark execution failed: {err}", file=sys.stderr)
            return 1
        case Success(paths):
            print(f"\n=== Benchmark Complete ({len(paths)} primary artifacts saved to {cfg.output_dir}) ===", flush=True)
            return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
