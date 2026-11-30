"""Self-contained reference example showing how to add ONE classifier to `tme_response`.

Unlike `random_gene_ml.py` (which shares a generic dispatcher across 5 ML families), this file
implements a single standalone PyTorch classifier from top to bottom with numbered
`[INTEGRATION STEP 1..10]` comments explaining both the classifier implementation (Steps 1..6)
and every external `tme_response` wiring touchpoint (Steps 7..10 at the bottom of this file).
"""

from __future__ import annotations

from typing import Final, Mapping, Sequence
import numpy as np
import numpy.typing as npt
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.result import Failure, Result, Success
from sklearn.model_selection import GroupKFold, StratifiedKFold  # type: ignore[import-untyped]
import torch
from torch import nn

from ..schemas import MultiOmicCohort, PredictionResult
from ..types import PredictorCategory
from .protocol import (
    CalibrationParams,
    ClassifierSpec,
    build_calibrated_prediction_result,
    filter_cohort_to_modality_coverage,
    fit_calibration_head,
)

# ======================================================================================
# [INTEGRATION STEP 1 — Predictor Identifier & Required Genes]
#
# 1. `EXAMPLE_PYTORCH_PREDICTOR_ID` is the unique machine ID (`predictor_name`) used:
#      - on the CLI (`--classifier Example_PyTorch_Classifier`),
#      - in output Parquet/CSV `predictor_name` columns, and
#      - as the lookup key in `visualization/display_labels.py` (`PREDICTOR_DISPLAY_MAP`).
#
# 2. `EXAMPLE_PYTORCH_GENES` MUST list every HUGO gene symbol your classifier reads from
#    `cohort.expression_tpm`. Before running any benchmark, `run_classifier_benchmark.py`
#    calls `collect_required_genes(classifiers)` and trims `cohort.expression_tpm` down
#    to ONLY `["sample_id", *required_genes]` to save memory across CV folds. Any gene
#    omitted from `required_genes` will be pruned before `_fit` / `_predict` are called!
# ======================================================================================
EXAMPLE_PYTORCH_PREDICTOR_ID: Final[str] = "Example_PyTorch_Classifier"

EXAMPLE_PYTORCH_GENES: Final[tuple[str, ...]] = (
    "CXCL9",
    "CXCL10",
    "CD8A",
    "CD8B",
    "GZMA",
    "GZMB",
    "PRF1",
    "IFNG",
)

_HIDDEN_DIM: Final[int] = 12
_WEIGHT_DECAY: Final[float] = 0.05
_LEARNING_RATE: Final[float] = 0.01
_EPOCHS: Final[int] = 120


# ======================================================================================
# [INTEGRATION STEP 2 — Immutable Fitted Model State (`M` in `ClassifierSpec[M]`)]
#
# `tme_response` strictly separates immutable data from pure functions (no OOP inheritance
# like `class MyClassifier(BaseClassifier):`).
#
# Everything learned from `train_cohorts`—training-split feature means/SDs and fitted model
# weights—must live inside a frozen Pydantic model `M`. `ClassifierSpec[M]` automatically
# wraps `(M, CalibrationParams)` into a `FittedClassifierArtifact` during `.fit(...)` and
# type-checks `isinstance(artifact.model_state, M)` before calling `.predict(...)`.
#
# PyTorch note: store detached CPU tensors (`state_dict_cpu`) rather than a live CUDA/autograd
# module so hundreds of `Repeated CV` / `LOCO` folds never leak computation graphs or VRAM.
# ======================================================================================
class FittedExamplePyTorchModel(BaseModel):
    """Frozen learned parameters for `Example_PyTorch_Classifier`."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    feature_genes: tuple[str, ...]
    feature_means: tuple[float, ...]
    feature_stds: tuple[float, ...]
    hidden_dim: int
    state_dict_cpu: Mapping[str, torch.Tensor]


# ======================================================================================
# [INTEGRATION STEP 3 — Pure Pointwise PyTorch Network]
#
# Zero-leakage rule: predicting on a 1-patient `test_cohort` MUST produce the exact same
# score (within 1e-11) as predicting on that patient inside a 100-patient `test_cohort`.
#
#   - Use `nn.LayerNorm` (normalizes across features within EACH individual patient),
#     NEVER `nn.BatchNorm1d` (which couples peer patients across a batch).
#   - Use `torch.float64` on CPU for small tabular panels so batch vs. single-row GEMMs
#     agree to machine precision without float32 SIMD reduction drift.
#   - Seed inside `with torch.random.fork_rng(devices=()):` so training is 100%
#     deterministic without mutating global PyTorch RNG state.
# ======================================================================================
def _build_example_network(in_features: int, hidden_dim: int, dropout: float) -> nn.Sequential:
    """Construct a 1-hidden-layer LayerNorm-GELU network via `nn.Sequential` (no subclassing)."""
    return nn.Sequential(
        nn.Linear(in_features, hidden_dim, dtype=torch.float64),
        nn.LayerNorm(hidden_dim, dtype=torch.float64),
        nn.GELU(),
        nn.Dropout(p=dropout),
        nn.Linear(hidden_dim, 1, dtype=torch.float64),
    )


def _train_network_weights(
    z_train: npt.NDArray[np.float64],
    y_train: npt.NDArray[np.int32],
    hidden_dim: int,
) -> Mapping[str, torch.Tensor]:
    """Train the PyTorch network on standardized training features and return detached CPU weights."""
    n_pos = max(int(np.sum(y_train == 1)), 1)
    n_neg = max(int(np.sum(y_train == 0)), 1)
    pos_weight = float(n_neg) / float(n_pos)

    with torch.random.fork_rng(devices=()):
        torch.manual_seed(42)
        net = _build_example_network(int(z_train.shape[1]), hidden_dim=hidden_dim, dropout=0.2)
        net.train()
        x_t = torch.as_tensor(z_train, dtype=torch.float64)
        y_t = torch.as_tensor(y_train.reshape(-1, 1), dtype=torch.float64)
        loss_fn = nn.BCEWithLogitsLoss(
            pos_weight=torch.tensor([pos_weight], dtype=torch.float64)
        )
        optimizer = torch.optim.AdamW(
            net.parameters(),
            lr=_LEARNING_RATE,
            weight_decay=_WEIGHT_DECAY,
        )
        for _ in range(_EPOCHS):
            optimizer.zero_grad()
            loss = loss_fn(net(x_t), y_t)
            loss.backward()
            optimizer.step()

    return {name: param.detach().cpu().clone() for name, param in net.state_dict().items()}


def _forward_logits(
    state_dict_cpu: Mapping[str, torch.Tensor],
    z_eval: npt.NDArray[np.float64],
    hidden_dim: int,
) -> npt.NDArray[np.float64]:
    """Run deterministic inference (`eval()` + `no_grad()`) to obtain 1D raw logits per patient."""
    net = _build_example_network(int(z_eval.shape[1]), hidden_dim=hidden_dim, dropout=0.0)
    net.load_state_dict(dict(state_dict_cpu))
    net.eval()  # Disables Dropout so inference is strictly deterministic and pointwise
    with torch.no_grad():
        logits = net(torch.as_tensor(z_eval, dtype=torch.float64)).reshape(-1).numpy()
    return np.asarray(logits, dtype=np.float64)


def _standardize_from_train(
    x_train: npt.NDArray[np.float64],
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """Compute per-gene mean and guarded SD strictly on a training matrix."""
    mu = np.mean(x_train, axis=0)
    raw_sd = np.std(x_train, axis=0)
    sd = np.where(raw_sd > 1e-8, raw_sd, 1.0)
    return np.asarray(mu, dtype=np.float64), np.asarray(sd, dtype=np.float64)


# ======================================================================================
# [INTEGRATION STEP 4 — Pure Training Function (`fit_fn`)]
#
# Signature required by `ClassifierSpec`:
#   `(Sequence[MultiOmicCohort]) -> Result[tuple[FittedExamplePyTorchModel, CalibrationParams], str]`
#
# Key `tme_response` integration rules inside `_fit_example_classifier`:
#   1. Filter each training cohort with `filter_cohort_to_modality_coverage(cohort, "rna")`
#      so only samples with finite `response_binary` and valid RNA expression are used.
#   2. Never `raise` exceptions for expected data edge cases (missing genes, <2 classes);
#      return `Failure("...")` so the benchmark runner handles skipped strata cleanly.
#   3. Fit `CalibrationParams` via `fit_calibration_head(y_oof, oof_logits)` on inner
#      `GroupKFold` / `StratifiedKFold` OUT-OF-FOLD logits (not in-sample training logits!).
#      `CalibrationParams` converts raw logits into calibrated probabilities (used by
#      `Brier` score and `DCA`) and a Youden/logistic binary cutoff (used by `MCC` & `F2`).
# ======================================================================================
def _fit_example_classifier(
    train_cohorts: Sequence[MultiOmicCohort],
) -> Result[tuple[FittedExamplePyTorchModel, CalibrationParams], str]:
    """Fit standardization stats, PyTorch weights, and OOF calibration strictly on `train_cohorts`."""
    req_set = frozenset(EXAMPLE_PYTORCH_GENES)
    x_blocks: list[npt.NDArray[np.float64]] = []
    y_blocks: list[npt.NDArray[np.float64]] = []
    g_blocks: list[npt.NDArray[np.str_]] = []

    for cohort in train_cohorts:
        match filter_cohort_to_modality_coverage(cohort, "rna"):
            case Failure(_):
                continue
            case Success(cov):
                if not req_set.issubset(set(cov.expression_tpm.columns)):
                    continue
                clin_cols = (
                    ["sample_id", "response_binary", "_source_cohort"]
                    if "_source_cohort" in cov.clinical_annotations.columns
                    else ["sample_id", "response_binary"]
                )
                joined = cov.expression_tpm.select(["sample_id", *EXAMPLE_PYTORCH_GENES]).join(
                    cov.clinical_annotations.select(clin_cols),
                    on="sample_id",
                    how="inner",
                )
                if joined.is_empty():
                    continue
                raw_tpm = joined.select(list(EXAMPLE_PYTORCH_GENES)).to_numpy().astype(np.float64)
                log_tpm = np.log2(np.maximum(np.nan_to_num(raw_tpm, nan=0.0, posinf=0.0, neginf=0.0), 0.0) + 1.0)
                y_vec = joined["response_binary"].to_numpy().astype(np.float64)
                grp_vec = (
                    joined["_source_cohort"].cast(pl.String).to_numpy().astype(np.str_)
                    if "_source_cohort" in joined.columns
                    else np.full(len(joined), cov.cohort_id, dtype=np.str_)
                )
                x_blocks.append(log_tpm)
                y_blocks.append(y_vec)
                g_blocks.append(grp_vec)

    if not x_blocks:
        return Failure(f"{EXAMPLE_PYTORCH_PREDICTOR_ID}: no training cohorts covered all required genes.")

    x_raw = np.vstack(x_blocks)
    y_flt = np.concatenate(y_blocks)
    groups = np.concatenate(g_blocks)
    if len(np.unique(y_flt)) < 2:
        return Failure(f"{EXAMPLE_PYTORCH_PREDICTOR_ID}: training split lacks both response classes.")

    y_int = (y_flt == 1.0).astype(np.int32)

    # Generate inner-CV out-of-fold logits so `CalibrationParams` reflects out-of-sample scaling
    unique_groups = np.unique(groups)
    oof_logits = np.full(len(y_int), np.nan, dtype=np.float64)
    if len(unique_groups) >= 2:
        gkf = GroupKFold(n_splits=min(5, len(unique_groups)))
        splits = [
            (np.asarray(tr_i, dtype=np.intp), np.asarray(va_i, dtype=np.intp))
            for tr_i, va_i in gkf.split(np.zeros(len(y_int)), y_int, groups)
            if len(np.unique(y_int[tr_i])) >= 2
        ]
    else:
        n_splits = min(5, int(np.sum(y_int == 1)), int(np.sum(y_int == 0)))
        splits = (
            [
                (np.asarray(tr_i, dtype=np.intp), np.asarray(va_i, dtype=np.intp))
                for tr_i, va_i in StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=42).split(
                    np.zeros(len(y_int)), y_int
                )
                if len(np.unique(y_int[tr_i])) >= 2
            ]
            if n_splits >= 2
            else []
        )

    for tr_idx, va_idx in splits:
        mu_f, sd_f = _standardize_from_train(x_raw[tr_idx])
        fold_sd = _train_network_weights((x_raw[tr_idx] - mu_f) / sd_f, y_int[tr_idx], hidden_dim=_HIDDEN_DIM)
        oof_logits[va_idx] = _forward_logits(fold_sd, (x_raw[va_idx] - mu_f) / sd_f, hidden_dim=_HIDDEN_DIM)

    # Fit final frozen model on 100% of `train_cohorts`
    mu_full, sd_full = _standardize_from_train(x_raw)
    z_full = (x_raw - mu_full) / sd_full
    final_weights = _train_network_weights(z_full, y_int, hidden_dim=_HIDDEN_DIM)

    valid_oof = np.isfinite(oof_logits)
    calibration = (
        fit_calibration_head(y_flt[valid_oof].tolist(), oof_logits[valid_oof].tolist())
        if int(np.sum(valid_oof)) >= 6 and len(np.unique(y_int[valid_oof])) >= 2
        else fit_calibration_head(
            y_flt.tolist(),
            _forward_logits(final_weights, z_full, hidden_dim=_HIDDEN_DIM).tolist(),
        )
    )

    model_state = FittedExamplePyTorchModel(
        feature_genes=EXAMPLE_PYTORCH_GENES,
        feature_means=tuple(float(v) for v in mu_full.tolist()),
        feature_stds=tuple(float(v) for v in sd_full.tolist()),
        hidden_dim=_HIDDEN_DIM,
        state_dict_cpu=final_weights,
    )
    return Success((model_state, calibration))


# ======================================================================================
# [INTEGRATION STEP 5 — Pure Pointwise Prediction Function (`predict_fn`)]
#
# Signature required by `ClassifierSpec`:
#   `(MultiOmicCohort, FittedExamplePyTorchModel, CalibrationParams) -> Result[PredictionResult, str]`
#
# Key `tme_response` integration rules inside `_predict_example_classifier`:
#   1. NEVER access `test_cohort.clinical_annotations` (blind to test labels!).
#   2. NEVER compute `np.mean` / `np.std` across `test_cohort`; standardize strictly using
#      `model.feature_means` and `model.feature_stds` frozen during Step 4.
#   3. Wrap raw 1D logits with `build_calibrated_prediction_result(...)`, which returns the
#      standardized `PredictionResult` Polars DataFrame with columns:
#      `["sample_id", "raw_score", "score", "probability", "binary_call"]`
#      consumed directly by `LOCO`, `Repeated CV`, `Holdout`, OS/PFS survival, DCA, and
#      perturbation resilience sweeps.
# ======================================================================================
def _predict_example_classifier(
    test_cohort: MultiOmicCohort,
    model: FittedExamplePyTorchModel,
    calibration: CalibrationParams,
) -> Result[PredictionResult, str]:
    """Predict strictly pointwise on `test_cohort` using frozen training stats and weights."""
    missing = [g for g in model.feature_genes if g not in test_cohort.expression_tpm.columns]
    if missing:
        return Failure(
            f"Test cohort '{test_cohort.cohort_id}' is missing required genes for "
            f"'{EXAMPLE_PYTORCH_PREDICTOR_ID}': {missing}"
        )
    if test_cohort.expression_tpm.is_empty():
        return Failure(f"Test cohort '{test_cohort.cohort_id}' has empty RNA expression.")

    raw_te = test_cohort.expression_tpm.select(list(model.feature_genes)).to_numpy().astype(np.float64)
    log_te = np.log2(np.maximum(np.nan_to_num(raw_te, nan=0.0, posinf=0.0, neginf=0.0), 0.0) + 1.0)
    mu_arr = np.asarray(model.feature_means, dtype=np.float64)
    sd_arr = np.asarray(model.feature_stds, dtype=np.float64)
    z_te = (log_te - mu_arr) / sd_arr

    raw_logits = _forward_logits(model.state_dict_cpu, z_te, hidden_dim=model.hidden_dim)
    return Success(
        build_calibrated_prediction_result(
            predictor_name=EXAMPLE_PYTORCH_PREDICTOR_ID,
            category=PredictorCategory.SIGNATURE,
            sample_ids=test_cohort.expression_tpm["sample_id"].to_list(),
            raw_scores=raw_logits.tolist(),
            calibration=calibration,
        )
    )


# ======================================================================================
# [INTEGRATION STEP 6 — Wrapping into `ClassifierSpec` (`BiomarkerClassifier` Protocol)]
#
# `ClassifierSpec` binds Steps 1..5 into an immutable object satisfying the
# `BiomarkerClassifier` Protocol (`protocol.py`), providing `.fit()`, `.predict()`,
# and `.fit_and_predict()` to the unified benchmark engine (`evaluation/benchmark.py`).
#
# Choose `required_modality` from:
#   - `"rna"`: reads `cohort.expression_tpm`
#   - `"tmb"`: reads `cohort.tmb_scores`
#   - `"rna_tmb"`: reads both `cohort.expression_tpm` and `cohort.tmb_scores`
#   - `"rna_mutations"`: reads `cohort.expression_tpm` and `cohort.driver_mutations`
#   - `"deconvolution"`: reads single-cell deconvolution fractions/reference
# ======================================================================================
def make_example_pytorch_classifier() -> ClassifierSpec[FittedExamplePyTorchModel]:
    """Construct the standalone annotated `Example_PyTorch_Classifier` instance."""
    return ClassifierSpec(
        predictor_name=EXAMPLE_PYTORCH_PREDICTOR_ID,
        category=PredictorCategory.SIGNATURE,
        required_modality="rna",
        required_genes=frozenset(EXAMPLE_PYTORCH_GENES),
        fit_fn=_fit_example_classifier,
        predict_fn=_predict_example_classifier,
        model_type=FittedExamplePyTorchModel,
    )


# ======================================================================================
# EXTERNAL WIRING CHECKLIST (STEPS 7..10 OUTSIDE THIS FILE)
# ======================================================================================
#
# [INTEGRATION STEP 7 — Catalog Registration]
# File: `packages/tme_response/src/tme_response/classifiers/registry.py`
#
#   Import your builder and add it to `ordered_candidates` inside
#   `build_full_classifier_catalog()`:
#
#       from .example_classifier import make_example_pytorch_classifier
#       ...
#       ordered_candidates: tuple[BiomarkerClassifier, ...] = (
#           *build_comparator_classifiers(),
#           *build_random_gene_ml_classifiers(),
#           make_example_pytorch_classifier(),
#           ...
#       )
#
#   Why here? `build_full_classifier_catalog()` powers `run_classifier_benchmark.py
#   --list-classifiers` and `resolve_classifier_selection(target_names=...)` (used by
#   `--classifier Example_PyTorch_Classifier` and `--vs-simple`), while leaving the
#   locked manuscript reproducibility presets (`all_32`, `all_47`) completely unchanged.
#
# --------------------------------------------------------------------------------------
# [INTEGRATION STEP 8 — Publication Display Label]
# File: `packages/tme_response/src/tme_response/visualization/display_labels.py`
#
#   Add an entry to `PREDICTOR_DISPLAY_MAP` with ZERO underscores (`_`):
#
#       PREDICTOR_DISPLAY_MAP: Final[Mapping[str, str]] = {
#           ...
#           "Example_PyTorch_Classifier": "Example PyTorch Net (8 Immune Genes)",
#       }
#
#   Why? All leaderboards and Altair `.svg` figures map internal IDs through
#   `get_predictor_display_label()`, and unit tests enforce `"_" not in label` across
#   every classifier in `build_full_classifier_catalog()`.
#
# --------------------------------------------------------------------------------------
# [INTEGRATION STEP 9 — Public Package Re-Exports]
# Files:
#   - `packages/tme_response/src/tme_response/classifiers/__init__.py`
#   - `packages/tme_response/src/tme_response/__init__.py`
#
#   Re-export `EXAMPLE_PYTORCH_GENES`, `EXAMPLE_PYTORCH_PREDICTOR_ID`,
#   `FittedExamplePyTorchModel`, and `make_example_pytorch_classifier` in `__all__` so
#   downstream notebooks, scripts, and tests can import them from `tme_response`.
#
# --------------------------------------------------------------------------------------
# [INTEGRATION STEP 10 — Zero-Leakage Contract Tests & CLI Benchmarking]
# File: `packages/tme_response/tests/test_cli_benchmark_and_simple_competitors.py`
#
#   Verify four mandatory invariants before running benchmarks (see
#   `test_example_pytorch_classifier_integration_contract`):
#     1. Catalog & display-label resolution (`resolve_classifier_selection` + no `_`).
#     2. Strict test-label blindness (flipping `test_cohort` `response_binary` changes
#        nothing in `raw_score`, `score`, `probability`, or `binary_call`).
#     3. Single-patient vs. batch equivalence (predicting on 1 patient == predicting
#        inside a multi-patient cohort within `atol=1e-11`).
#     4. Hypothesis peer-perturbation invariance (scaling/shifting peer patients in
#        `test_cohort` leaves target patient `s0`'s predictions unchanged).
#
#   Once verified, benchmark and plot via the standalone CLI scripts (zero edits to
#   `scripts/benchmark_classifiers/` are required):
#
#       uv run python scripts/benchmark_classifiers/run_classifier_benchmark.py \
#         --classifier Example_PyTorch_Classifier --vs-simple --strata Pre_Standard
#
#       uv run python scripts/benchmark_classifiers/plot_classifier_benchmark.py \
#         -i output/classifier_benchmark -o output/classifier_benchmark/figures
# ======================================================================================
