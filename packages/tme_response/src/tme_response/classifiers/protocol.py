"""Core typeclass (`BiomarkerClassifier`), calibration head, and immutable model wrappers."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Generic, Literal, Mapping, Protocol, Sequence, TypeVar, assert_never, runtime_checkable
import numpy as np
import numpy.typing as npt
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success

from ..schemas import MultiOmicCohort, PredictionResult, slice_cohort_to_samples
from ..types import PredictorCategory

M = TypeVar("M")

ModalityRequirement = Literal["rna", "tmb", "rna_tmb", "rna_mutations", "deconvolution"]


class CalibrationParams(BaseModel):
    """Frozen 1D training-split standardization, probability, and binary threshold parameters."""
    model_config = ConfigDict(frozen=True)

    mean_train: float
    std_train: float
    logit_intercept: float
    logit_slope: float
    threshold_z: float


@dataclass(frozen=True)
class FittedClassifierArtifact:
    """Type-erased immutable fitted model artifact enforcing strict train->test isolation."""

    predictor_name: str
    category: PredictorCategory
    calibration: CalibrationParams
    model_state: object


def fit_calibration_head(
    y_train: Sequence[float],
    s_train: Sequence[float],
) -> CalibrationParams:
    """Fit a zero-leakage 1D logistic + Youden-J calibration head strictly on `(y_train, s_train)`."""
    y_arr = np.asarray(y_train, dtype=np.float64)
    s_arr = np.asarray(s_train, dtype=np.float64)
    finite = np.isfinite(y_arr) & np.isfinite(s_arr)
    y_f = (y_arr[finite] == 1.0).astype(np.int32)
    s_f = s_arr[finite]

    if len(s_f) == 0:
        return CalibrationParams(
            mean_train=0.0,
            std_train=1.0,
            logit_intercept=0.0,
            logit_slope=0.85,
            threshold_z=0.0,
        )

    mu_tr = float(np.mean(s_f))
    sd_raw = float(np.std(s_f))
    sd_tr = sd_raw if sd_raw > 1e-8 else 1.0
    z_tr = (s_f - mu_tr) / sd_tr

    pos_mask = y_f == 1
    neg_mask = y_f == 0
    n_pos = int(np.sum(pos_mask))
    n_neg = int(np.sum(neg_mask))
    if n_pos < 1 or n_neg < 1 or sd_raw <= 1e-8:
        return CalibrationParams(
            mean_train=mu_tr,
            std_train=sd_tr,
            logit_intercept=0.0,
            logit_slope=0.85,
            threshold_z=0.0,
        )

    # 1. Training-split Youden-J grid search along canonical positive responder polarity
    grid = np.linspace(-0.75, 0.75, 61)
    z_pos = z_tr[pos_mask][:, None]
    z_neg = z_tr[neg_mask][:, None]
    tpr_grid = np.mean(z_pos >= grid[None, :], axis=0)
    fpr_grid = np.mean(z_neg >= grid[None, :], axis=0)
    j_grid = tpr_grid - fpr_grid
    best_j = float(np.max(j_grid))
    best_candidates = grid[np.isclose(j_grid, best_j, atol=1e-9)]
    tau_youden = float(best_candidates[int(np.argmin(np.abs(best_candidates)))])

    # 2. Exact 1D L2-regularized class-balanced logistic decision boundary via 2x2 Newton-Raphson
    w_pos = float(len(y_f)) / (2.0 * float(n_pos))
    w_neg = float(len(y_f)) / (2.0 * float(n_neg))
    w_vec = np.where(pos_mask, w_pos, w_neg)
    y_flt = y_f.astype(np.float64)
    b0 = 0.0
    b1 = 0.0
    for _ in range(12):
        eta = np.clip(b0 + b1 * z_tr, -30.0, 30.0)
        prob = 1.0 / (1.0 + np.exp(-eta))
        diff = w_vec * (prob - y_flt)
        hess_w = w_vec * prob * (1.0 - prob)
        g0 = float(np.sum(diff))
        g1 = b1 + float(np.sum(diff * z_tr))
        h00 = float(np.sum(hess_w)) + 1e-9
        h01 = float(np.sum(hess_w * z_tr))
        h11 = 1.0 + float(np.sum(hess_w * z_tr * z_tr))
        det = h00 * h11 - h01 * h01
        if det <= 1e-12:
            break
        step0 = (h11 * g0 - h01 * g1) / det
        step1 = (-h01 * g0 + h00 * g1) / det
        b0 -= step0
        b1 -= step1
        if abs(step0) + abs(step1) < 1e-9:
            break

    tau_logit = float(np.clip(-b0 / b1, -0.75, 0.75)) if b1 > 0.08 else 0.0
    tau_z = float(np.clip(0.5 * tau_logit + 0.5 * tau_youden, -0.75, 0.75))
    pos_slope = float(max(b1, 0.05))

    return CalibrationParams(
        mean_train=mu_tr,
        std_train=sd_tr,
        logit_intercept=float(b0) if b1 > 0.05 else 0.0,
        logit_slope=pos_slope,
        threshold_z=tau_z,
    )


def apply_calibration_head(
    s_eval: Sequence[float],
    params: CalibrationParams,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.int32]]:
    """Apply frozen training CalibrationParams pointwise to produce `(z_score, probability, binary_call)`."""
    s_arr = np.asarray(s_eval, dtype=np.float64)
    denom = params.std_train if params.std_train > 1e-8 else 1.0
    z_ev = (s_arr - params.mean_train) / denom
    eta = np.clip(params.logit_intercept + params.logit_slope * z_ev, -20.0, 20.0)
    probs = 1.0 / (1.0 + np.exp(-eta))
    calls = (z_ev >= params.threshold_z).astype(np.int32)
    return z_ev, probs, calls


def build_calibrated_prediction_result(
    predictor_name: str,
    category: PredictorCategory,
    sample_ids: Sequence[str],
    raw_scores: Sequence[float],
    calibration: CalibrationParams,
) -> PredictionResult:
    """Construct a standardized `PredictionResult` with `raw_score`, training-anchored `score`, `probability`, and `binary_call`."""
    z_ev, probs, calls = apply_calibration_head(raw_scores, calibration)
    pred_df = pl.DataFrame({
        "sample_id": list(sample_ids),
        "raw_score": [float(v) for v in raw_scores],
        "score": z_ev.tolist(),
        "probability": probs.tolist(),
        "binary_call": calls.tolist(),
    })
    return PredictionResult(
        predictor_name=predictor_name,
        category=category,
        predictions=pred_df,
    )


def filter_cohort_to_modality_coverage(
    cohort: MultiOmicCohort,
    modality: ModalityRequirement,
    deconv_sample_map: Maybe[Mapping[str, frozenset[str]]] = Nothing,
) -> Result[MultiOmicCohort, str]:
    """Slice a cohort strictly to samples with finite clinical response and required omic modality coverage."""
    clin_valid = cohort.clinical_annotations.filter(pl.col("response_binary").is_finite())
    if clin_valid.is_empty():
        return Failure(f"Cohort '{cohort.cohort_id}' has no finite response_binary samples.")
    valid_ids = set(clin_valid["sample_id"].to_list())

    match modality:
        case "rna":
            if cohort.expression_tpm.is_empty():
                return Failure(f"Cohort '{cohort.cohort_id}' has empty RNA expression.")
            valid_ids &= set(cohort.expression_tpm["sample_id"].to_list())
        case "tmb":
            match cohort.tmb_scores:
                case Some(tmb_df) if not tmb_df.is_empty() and "tmb_per_mb" in tmb_df.columns:
                    tmb_fin = tmb_df.filter(pl.col("tmb_per_mb").is_finite())
                    valid_ids &= set(tmb_fin["sample_id"].to_list())
                case _:
                    return Failure(f"Cohort '{cohort.cohort_id}' lacks TMB scores.")
        case "rna_tmb":
            if cohort.expression_tpm.is_empty():
                return Failure(f"Cohort '{cohort.cohort_id}' has empty RNA expression.")
            valid_ids &= set(cohort.expression_tpm["sample_id"].to_list())
            match cohort.tmb_scores:
                case Some(tmb_df) if not tmb_df.is_empty() and "tmb_per_mb" in tmb_df.columns:
                    tmb_fin = tmb_df.filter(pl.col("tmb_per_mb").is_finite())
                    valid_ids &= set(tmb_fin["sample_id"].to_list())
                case _:
                    return Failure(f"Cohort '{cohort.cohort_id}' lacks TMB scores for DNA+RNA composite.")
        case "rna_mutations":
            if cohort.expression_tpm.is_empty():
                return Failure(f"Cohort '{cohort.cohort_id}' has empty RNA expression.")
            valid_ids &= set(cohort.expression_tpm["sample_id"].to_list())
            match cohort.driver_mutations:
                case Some(drv_df) if not drv_df.is_empty():
                    pass
                case _:
                    return Failure(f"Cohort '{cohort.cohort_id}' lacks driver mutation annotations.")
        case "deconvolution":
            if cohort.expression_tpm.is_empty():
                return Failure(f"Cohort '{cohort.cohort_id}' has empty RNA expression.")
            valid_ids &= set(cohort.expression_tpm["sample_id"].to_list())
            match deconv_sample_map:
                case Some(smap):
                    if "_source_cohort" in clin_valid.columns:
                        allowed_prefixed: set[str] = set()
                        for src_cid, sm_set in smap.items():
                            pfx = f"{src_cid}::"
                            allowed_prefixed.update(f"{pfx}{sid}" for sid in sm_set)
                        valid_ids &= allowed_prefixed
                    elif cohort.cohort_id in smap:
                        valid_ids &= set(smap[cohort.cohort_id])
                    else:
                        return Failure(f"Cohort '{cohort.cohort_id}' not present in deconvolution fractions.")
                case _:
                    pass
        case _ as unreachable:
            assert_never(unreachable)

    ordered = [sid for sid in cohort.sample_ids if sid in valid_ids]
    return (
        Failure(f"No modality-covered samples remain in '{cohort.cohort_id}' for modality '{modality}'.")
        if not ordered
        else Success(slice_cohort_to_samples(cohort, ordered))
    )


@runtime_checkable
class BiomarkerClassifier(Protocol):
    """Typeclass (Protocol) for strict train->test biomarker classifiers with zero OOP inheritance."""

    @property
    def predictor_name(self) -> str: ...

    @property
    def category(self) -> PredictorCategory: ...

    @property
    def required_modality(self) -> ModalityRequirement: ...

    @property
    def required_genes(self) -> frozenset[str]: ...

    @property
    def deconv_sample_map(self) -> Maybe[Mapping[str, frozenset[str]]]: ...

    def fit(self, train_cohorts: Sequence[MultiOmicCohort]) -> Result[FittedClassifierArtifact, str]: ...

    def predict(
        self,
        test_cohort: MultiOmicCohort,
        artifact: FittedClassifierArtifact,
    ) -> Result[PredictionResult, str]: ...

    def fit_and_predict(
        self,
        train_cohorts: Sequence[MultiOmicCohort],
        test_cohort: MultiOmicCohort,
    ) -> Result[PredictionResult, str]: ...


@dataclass(frozen=True)
class ClassifierSpec(Generic[M]):
    """Pure functional classifier specification satisfying `BiomarkerClassifier`."""

    predictor_name: str
    category: PredictorCategory
    required_modality: ModalityRequirement
    required_genes: frozenset[str]
    fit_fn: Callable[[Sequence[MultiOmicCohort]], Result[tuple[M, CalibrationParams], str]]
    predict_fn: Callable[[MultiOmicCohort, M, CalibrationParams], Result[PredictionResult, str]]
    model_type: type[M]
    deconv_sample_map: Maybe[Mapping[str, frozenset[str]]] = Nothing

    def fit(self, train_cohorts: Sequence[MultiOmicCohort]) -> Result[FittedClassifierArtifact, str]:
        """Fit all feature/reference parameters and calibration head strictly on `train_cohorts`."""
        return self.fit_fn(train_cohorts).map(
            lambda pair: FittedClassifierArtifact(
                predictor_name=self.predictor_name,
                category=self.category,
                calibration=pair[1],
                model_state=pair[0],
            )
        )

    def predict(
        self,
        test_cohort: MultiOmicCohort,
        artifact: FittedClassifierArtifact,
    ) -> Result[PredictionResult, str]:
        """Predict strictly pointwise on `test_cohort` using a frozen `FittedClassifierArtifact`."""
        if artifact.predictor_name != self.predictor_name:
            return Failure(
                f"Artifact predictor mismatch: expected '{self.predictor_name}', got '{artifact.predictor_name}'."
            )
        if not isinstance(artifact.model_state, self.model_type):
            return Failure(
                f"Invalid model_state type for '{self.predictor_name}': expected {self.model_type.__name__}."
            )
        return self.predict_fn(test_cohort, artifact.model_state, artifact.calibration)

    def fit_and_predict(
        self,
        train_cohorts: Sequence[MultiOmicCohort],
        test_cohort: MultiOmicCohort,
    ) -> Result[PredictionResult, str]:
        """Fit strictly on `train_cohorts` and evaluate strictly on `test_cohort`."""
        return self.fit(train_cohorts).bind(lambda art: self.predict(test_cohort, art))
