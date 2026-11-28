"""Orchestration engine for systematic perturbation sweeps across MultiOmicCohorts."""

from __future__ import annotations

from typing import Sequence
import polars as pl
from returns.maybe import Maybe, Nothing
from returns.result import Failure, Result, Success

from ..classifiers.protocol import (
    BiomarkerClassifier,
    FittedClassifierArtifact,
    filter_cohort_to_modality_coverage,
)
from ..evaluation.benchmark import assert_disjoint_train_test
from ..evaluation.metrics import evaluate_prediction
from ..schemas import MultiOmicCohort, PredictionResult
from ..signatures.cyt import compute_cyt_score
from ..signatures.gep import compute_gep_score
from ..signatures.impres import compute_impres_score
from ..signatures.ipres import compute_ipres_score
from ..signatures.single_gene import compute_single_gene_score
from ..models.tide import compute_tide_score
from ..deconvolution.wrapper import compute_cd8_infiltrate_predictor
from .expression import (
    apply_expression_jitter,
    apply_gene_dropout,
    apply_immune_dilution,
)
from .labels import apply_label_noise
from .models import (
    DilutionConfig,
    DropoutConfig,
    JitterConfig,
    LabelNoiseConfig,
    PerturbationSweepConfig,
)


def compute_standard_cohort_predictors(cohort: MultiOmicCohort) -> list[PredictionResult]:
    """Compute the 8 universal transcriptomic predictors for a cohort."""
    predictors: list[PredictionResult] = []

    match compute_cyt_score(cohort):
        case Success(pred):
            predictors.append(pred)
        case Failure(_):
            pass

    match compute_impres_score(cohort):
        case Success(pred):
            predictors.append(pred)
        case Failure(_):
            pass

    match compute_gep_score(cohort):
        case Success(pred):
            predictors.append(pred)
        case Failure(_):
            pass

    match compute_single_gene_score(cohort, "CXCL9"):
        case Success(pred):
            predictors.append(pred)
        case Failure(_):
            pass

    match compute_single_gene_score(cohort, "CD8A"):
        case Success(pred):
            predictors.append(pred)
        case Failure(_):
            pass

    match compute_ipres_score(cohort, invert_for_response=True):
        case Success(pred):
            predictors.append(pred)
        case Failure(_):
            pass

    match compute_tide_score(cohort, invert_for_response=True):
        case Success(pred):
            predictors.append(pred)
        case Failure(_):
            pass

    match compute_cd8_infiltrate_predictor(cohort):
        case Success(pred):
            predictors.append(pred)
        case Failure(_):
            pass

    return predictors


def run_cohort_perturbation_sweep(
    cohort: MultiOmicCohort,
    sweep_config: PerturbationSweepConfig | None = None,
    n_bootstrap: int = 200,
) -> Result[pl.DataFrame, str]:
    """Execute a systematic parametric sweep across 4 perturbation modalities for a cohort."""
    cfg = sweep_config or PerturbationSweepConfig()
    clin_df = cohort.clinical_annotations

    if "response_binary" not in clin_df.columns:
        return Failure(f"Cohort {cohort.cohort_id} missing binary response annotations.")

    records: list[dict[str, object]] = []

    def evaluate_and_record(
        preds: Sequence[PredictionResult],
        clin: pl.DataFrame,
        p_type: str,
        intensity_val: float,
    ) -> None:
        for p in preds:
            match evaluate_prediction(
                prediction=p,
                clinical_df=clin,
                cohort_id=cohort.cohort_id,
                cancer_type=cohort.cancer_type,
                time_stratum="Pre",
                response_stratum="Standard",
                n_bootstrap=n_bootstrap,
            ):
                case Success(res):
                    records.append({
                        "cohort_id": res.cohort_id,
                        "cancer_type": res.cancer_type,
                        "predictor_name": res.predictor_name,
                        "category": res.category.value,
                        "perturbation_type": p_type,
                        "intensity": float(intensity_val),
                        "roc_auc": res.roc_auc,
                        "roc_auc_ci_lower": res.roc_auc_ci_lower,
                        "roc_auc_ci_upper": res.roc_auc_ci_upper,
                        "pr_auc": res.pr_auc,
                        "pr_auc_ci_lower": res.pr_auc_ci_lower,
                        "pr_auc_ci_upper": res.pr_auc_ci_upper,
                        "delta_pr_auc": res.delta_pr_auc,
                        "baseline_prevalence": res.baseline_prevalence,
                        "n_samples": res.n_samples,
                    })
                case Failure(_):
                    pass

    # 1. Expression Jitter Sweep
    for sigma in cfg.jitter_sigmas:
        p_cohort = apply_expression_jitter(cohort, JitterConfig(sigma=sigma))
        p_preds = compute_standard_cohort_predictors(p_cohort)
        evaluate_and_record(p_preds, clin_df, "jitter", sigma)

    # 2. Gene Dropout Sweep
    for rate in cfg.dropout_rates:
        if rate == 0.0:
            continue  # Already captured at baseline jitter=0
        p_cohort = apply_gene_dropout(cohort, DropoutConfig(dropout_rate=rate))
        p_preds = compute_standard_cohort_predictors(p_cohort)
        evaluate_and_record(p_preds, clin_df, "dropout", rate)

    # 3. Immune Dilution Sweep
    for alpha in cfg.dilution_factors:
        if alpha == 1.0:
            continue  # Already captured at baseline
        p_cohort = apply_immune_dilution(cohort, DilutionConfig(dilution_factor=alpha))
        p_preds = compute_standard_cohort_predictors(p_cohort)
        evaluate_and_record(p_preds, clin_df, "dilution", alpha)

    # 4. Label Noise Sweep
    base_preds = compute_standard_cohort_predictors(cohort)
    for eta in cfg.label_noise_rates:
        if eta == 0.0:
            continue  # Baseline
        p_clin = apply_label_noise(clin_df, LabelNoiseConfig(noise_rate=eta))
        evaluate_and_record(base_preds, p_clin, "label_noise", eta)

    if not records:
        return Failure(f"No valid perturbation evaluations generated for {cohort.cohort_id}.")

    return Success(pl.DataFrame(records))


def run_loco_perturbation_benchmark(
    cohorts: Sequence[MultiOmicCohort],
    classifiers: Sequence[BiomarkerClassifier],
    sweep_config: Maybe[PerturbationSweepConfig] = Nothing,
    n_bootstrap: int = 200,
    seed: int = 42,
) -> Result[pl.DataFrame, str]:
    """Execute strict Leave-One-Cohort-Out perturbation sweeps across all `classifiers`.

    Guarantees zero leakage and uniform classifier treatment:
    - `jitter`, `dropout`, `dilution`: fit `clf.fit(clean_train_cohorts)` once per LOCO split,
      perturb ONLY `held_out.expression_tpm`, and evaluate against clean `held_out` labels.
    - `label_noise`: flip `response_binary` ONLY inside `train_cohorts`, refit `clf.fit(noisy_train)`,
      and evaluate against clean `held_out` ground-truth clinical annotations.
    """
    if len(cohorts) < 2:
        return Failure(f"LOCO perturbation benchmark requires at least 2 cohorts; got {len(cohorts)}.")
    if not classifiers:
        return Failure("Classifier list cannot be empty for LOCO perturbation benchmark.")

    cfg = sweep_config.value_or(PerturbationSweepConfig())
    records: list[dict[str, object]] = []

    def _record_result(
        pred: PredictionResult,
        clin_df: pl.DataFrame,
        held_out: MultiOmicCohort,
        p_type: str,
        intensity_val: float,
    ) -> None:
        match evaluate_prediction(
            prediction=pred,
            clinical_df=clin_df,
            cohort_id=held_out.cohort_id,
            cancer_type=held_out.cancer_type,
            time_stratum="Pre",
            response_stratum="Standard",
            pooling_strategy="cohort",
            n_bootstrap=n_bootstrap,
            eval_protocol="loco",
        ):
            case Success(res):
                records.append({
                    "cohort_id": res.cohort_id,
                    "cancer_type": res.cancer_type,
                    "predictor_name": res.predictor_name,
                    "category": res.category.value,
                    "perturbation_type": p_type,
                    "intensity": float(intensity_val),
                    "roc_auc": res.roc_auc,
                    "roc_auc_ci_lower": res.roc_auc_ci_lower,
                    "roc_auc_ci_upper": res.roc_auc_ci_upper,
                    "pr_auc": res.pr_auc,
                    "pr_auc_ci_lower": res.pr_auc_ci_lower,
                    "pr_auc_ci_upper": res.pr_auc_ci_upper,
                    "delta_pr_auc": res.delta_pr_auc,
                    "baseline_prevalence": res.baseline_prevalence,
                    "mcc": res.mcc,
                    "f2_score": res.f2_score,
                    "brier_score": res.brier_score,
                    "n_samples": res.n_samples,
                })
            case Failure(_):
                pass

    for c_idx, held_out in enumerate(cohorts):
        train_cohorts = tuple(c for c in cohorts if c.cohort_id != held_out.cohort_id)
        match assert_disjoint_train_test(train_cohorts, held_out):
            case Failure(err):
                return Failure(err)
            case Success(_):
                pass

        fitted_clean: list[tuple[BiomarkerClassifier, MultiOmicCohort, list[MultiOmicCohort], FittedClassifierArtifact]] = []
        for clf in classifiers:
            match filter_cohort_to_modality_coverage(held_out, clf.required_modality, clf.deconv_sample_map):
                case Failure(_):
                    continue
                case Success(cov_te):
                    pass

            cov_trains: list[MultiOmicCohort] = []
            for tc in train_cohorts:
                match filter_cohort_to_modality_coverage(tc, clf.required_modality, clf.deconv_sample_map):
                    case Success(cov_tr):
                        cov_trains.append(cov_tr)
                    case Failure(_):
                        continue
            if not cov_trains:
                continue

            match clf.fit(cov_trains):
                case Success(art):
                    fitted_clean.append((clf, cov_te, cov_trains, art))
                case Failure(_):
                    continue

        # 1. Expression Jitter Sweep on held-out test cohort only
        for s_idx, sigma in enumerate(cfg.jitter_sigmas):
            for clf, cov_te, _, art in fitted_clean:
                pert_te = (
                    cov_te
                    if sigma == 0.0
                    else apply_expression_jitter(cov_te, JitterConfig(sigma=sigma, seed=seed + 100 * c_idx + s_idx))
                )
                match clf.predict(pert_te, art):
                    case Success(pred):
                        _record_result(pred, cov_te.clinical_annotations, held_out, "jitter", sigma)
                    case Failure(_):
                        continue

        # 2. Gene Dropout Sweep on held-out test cohort only
        for d_idx, rate in enumerate(cfg.dropout_rates):
            if rate == 0.0:
                continue
            for clf, cov_te, _, art in fitted_clean:
                pert_te = apply_gene_dropout(
                    cov_te, DropoutConfig(dropout_rate=rate, seed=seed + 200 * c_idx + d_idx)
                )
                match clf.predict(pert_te, art):
                    case Success(pred):
                        _record_result(pred, cov_te.clinical_annotations, held_out, "dropout", rate)
                    case Failure(_):
                        continue

        # 3. Immune Dilution Sweep on held-out test cohort only
        for alpha in cfg.dilution_factors:
            if alpha == 1.0:
                continue
            for clf, cov_te, _, art in fitted_clean:
                pert_te = apply_immune_dilution(cov_te, DilutionConfig(dilution_factor=alpha))
                match clf.predict(pert_te, art):
                    case Success(pred):
                        _record_result(pred, cov_te.clinical_annotations, held_out, "dilution", alpha)
                    case Failure(_):
                        continue

        # 4. Training-Split Label Noise Sweep (corrupts ONLY train_cohorts, evaluates clean held_out)
        for l_idx, eta in enumerate(cfg.label_noise_rates):
            if eta == 0.0:
                continue
            noisy_train_by_id: dict[str, pl.DataFrame] = {}
            for t_idx, tc in enumerate(train_cohorts):
                noisy_train_by_id[tc.cohort_id] = apply_label_noise(
                    tc.clinical_annotations,
                    LabelNoiseConfig(noise_rate=eta, seed=seed + 1000 * c_idx + 50 * l_idx + t_idx),
                )
            for clf, cov_te, cov_trains, _ in fitted_clean:
                noisy_cov_trains = [
                    MultiOmicCohort(
                        cohort_id=tr_c.cohort_id,
                        cancer_type=tr_c.cancer_type,
                        sample_ids=tr_c.sample_ids,
                        expression_tpm=tr_c.expression_tpm,
                        clinical_annotations=pl.DataFrame({"sample_id": list(tr_c.sample_ids)}).join(
                            noisy_train_by_id[tr_c.cohort_id], on="sample_id", how="inner"
                        ),
                        tmb_scores=tr_c.tmb_scores,
                        driver_mutations=tr_c.driver_mutations,
                        cna_scores=tr_c.cna_scores,
                    )
                    for tr_c in cov_trains
                ]
                match clf.fit(noisy_cov_trains).bind(lambda n_art: clf.predict(cov_te, n_art)):
                    case Success(pred):
                        _record_result(pred, cov_te.clinical_annotations, held_out, "label_noise", eta)
                    case Failure(_):
                        continue

    if not records:
        return Failure("No valid LOCO perturbation evaluations generated.")
    return Success(pl.DataFrame(records))
