"""Fixed random-gene machine-learning classifiers (`LogReg`, `SVM`, `XGBoost`, `MLP`, `PyTorch`).

Provides strict zero-leakage out-of-sample `ClassifierSpec` constructors for five distinct ML model
families—L2 Logistic Regression, Radial-Basis-Function SVM, Gradient-Boosted Decision Trees (XGBoost),
scikit-learn Multi-Layer Perceptron (MLP), and a PyTorch LayerNorm-GELU neural network—evaluated both
as reusable gene-panel builders and on five disjoint, fixed hardcoded 15-gene background sets sampled
deterministically across the 9 iAtlas cohorts.
"""

from __future__ import annotations

from typing import Final, Literal, Mapping, Sequence, assert_never
import warnings
import numpy as np
import numpy.typing as npt
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.result import Failure, Result, Success
from sklearn.exceptions import ConvergenceWarning  # type: ignore[import-untyped]
from sklearn.linear_model import LogisticRegression  # type: ignore[import-untyped]
from sklearn.metrics import roc_auc_score  # type: ignore[import-untyped]
from sklearn.model_selection import GroupKFold, StratifiedKFold  # type: ignore[import-untyped]
from sklearn.neural_network import MLPClassifier  # type: ignore[import-untyped]
from sklearn.svm import SVC  # type: ignore[import-untyped]
import torch
from torch import nn
from xgboost import XGBClassifier

from ..schemas import MultiOmicCohort, PredictionResult
from ..types import PredictorCategory
from .protocol import (
    BiomarkerClassifier,
    CalibrationParams,
    ClassifierSpec,
    build_calibrated_prediction_result,
    filter_cohort_to_modality_coverage,
    fit_calibration_head,
)

RandomMLKind = Literal["logreg", "svm", "xgboost", "mlp", "pytorch"]

RANDOM_GENES_LOGREG: Final[tuple[str, ...]] = (
    "CDKN2D",
    "CDKN3",
    "FIGN",
    "GABRR1",
    "HERC2",
    "HMGN2P46",
    "IRAK4",
    "PCYT1A",
    "PLEKHA1",
    "RGPD4",
    "SLCO4C1",
    "SNAPC5",
    "TMEM86B",
    "USP3",
    "WSCD1",
)

RANDOM_GENES_SVM: Final[tuple[str, ...]] = (
    "CCHCR1",
    "CTCF",
    "ECI1",
    "ENPP5",
    "FLT3",
    "FOXF2",
    "GGH",
    "GTF2IP20",
    "KPNA2P3",
    "LIMS2",
    "LNCOC1",
    "LPAL2",
    "NUP88",
    "RBM7",
    "STRADA",
)

RANDOM_GENES_XGBOOST: Final[tuple[str, ...]] = (
    "CARMIL1",
    "DIRAS3",
    "FAM160B1",
    "FAM161B",
    "KCNJ8",
    "KIAA0513",
    "LENG9",
    "MED14",
    "PRKAR2B",
    "SMIM19",
    "SSTR2",
    "STRC",
    "TNFAIP6",
    "TSPAN7",
    "ZSWIM1",
)

RANDOM_GENES_MLP: Final[tuple[str, ...]] = (
    "ALDH16A1",
    "ATP8B4",
    "CENPC",
    "FRG1CP",
    "FSD1L",
    "HYI",
    "KATNAL1",
    "LRRK1",
    "NSG1",
    "PAWR",
    "S100A2",
    "SLITRK2",
    "TNFRSF19",
    "USP31",
    "VILL",
)

RANDOM_GENES_PYTORCH: Final[tuple[str, ...]] = (
    "ADCYAP1R1",
    "BACE2",
    "DCC",
    "DNAH5",
    "FTO",
    "GALNT17",
    "KHK",
    "MTMR14",
    "RAB1B",
    "RMDN3",
    "SERTAD3",
    "SMC1B",
    "STAG3L5P",
    "TIGD4",
    "ZSWIM3",
)

RANDOM_LOGREG_PREDICTOR_ID: Final[str] = "RandomGenes_LogReg"
RANDOM_SVM_PREDICTOR_ID: Final[str] = "RandomGenes_SVM"
RANDOM_XGBOOST_PREDICTOR_ID: Final[str] = "RandomGenes_XGBoost"
RANDOM_MLP_PREDICTOR_ID: Final[str] = "RandomGenes_MLP"
RANDOM_PYTORCH_PREDICTOR_ID: Final[str] = "RandomGenes_PyTorch"

_LOGREG_C_GRID: Final[tuple[float, ...]] = (0.01, 0.1, 1.0)
_SVM_C_GRID: Final[tuple[float, ...]] = (0.25, 1.0, 4.0)
_XGB_GRID: Final[tuple[tuple[int, float], ...]] = ((2, 5.0), (2, 1.0), (3, 5.0))
_MLP_GRID: Final[tuple[tuple[tuple[int, ...], float], ...]] = (
    ((16,), 1.0),
    ((16,), 0.1),
    ((16, 8), 1.0),
)
_PYTORCH_GRID: Final[tuple[tuple[tuple[int, ...], float], ...]] = (
    ((16,), 0.05),
    ((16,), 0.01),
    ((16, 8), 0.05),
)


class FittedPyTorchState(BaseModel):
    """Immutable detached CPU state_dict and layer dimensions for a fitted PyTorch network."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    in_features: int
    hidden_dims: tuple[int, ...]
    state_dict_cpu: Mapping[str, torch.Tensor]


class FittedRandomGeneMLModel(BaseModel):
    """Immutable fitted ML estimator and training-split feature standardization statistics."""

    model_config = ConfigDict(frozen=True, arbitrary_types_allowed=True)

    learner_kind: RandomMLKind
    feature_genes: tuple[str, ...]
    feature_means: tuple[float, ...]
    feature_stds: tuple[float, ...]
    estimator: object
    selected_hyperparam_desc: str


def _extract_labeled_log_tpm_blocks(
    cohorts: Sequence[MultiOmicCohort],
    genes: tuple[str, ...],
) -> Result[tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.str_]], str]:
    """Extract aligned `(log2_tpm_matrix, y_binary, cohort_groups)` across covered training cohorts."""
    req_set = frozenset(genes)
    x_blocks: list[npt.NDArray[np.float64]] = []
    y_blocks: list[npt.NDArray[np.float64]] = []
    g_blocks: list[npt.NDArray[np.str_]] = []

    for cohort in cohorts:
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
                joined = cov.expression_tpm.select(["sample_id", *genes]).join(
                    cov.clinical_annotations.select(clin_cols),
                    on="sample_id",
                    how="inner",
                )
                if joined.is_empty():
                    continue
                raw_mat = joined.select(list(genes)).to_numpy().astype(np.float64)
                log_mat = np.log2(np.maximum(np.nan_to_num(raw_mat, nan=0.0, posinf=0.0, neginf=0.0), 0.0) + 1.0)
                y_vec = joined["response_binary"].to_numpy().astype(np.float64)
                grp_vec = (
                    joined["_source_cohort"].cast(pl.String).to_numpy().astype(np.str_)
                    if "_source_cohort" in joined.columns
                    else np.full(len(joined), cov.cohort_id, dtype=np.str_)
                )
                x_blocks.append(log_mat)
                y_blocks.append(y_vec)
                g_blocks.append(grp_vec)

    if not x_blocks:
        return Failure(f"No training cohorts covered all {len(genes)} required genes.")

    x_all = np.vstack(x_blocks)
    y_all = np.concatenate(y_blocks)
    g_all = np.concatenate(g_blocks)
    return (
        Failure("Training split requires both responder (1) and non-responder (0) samples.")
        if len(np.unique(y_all)) < 2
        else Success((x_all, y_all, g_all))
    )


def _compute_standardizer(
    x_train: npt.NDArray[np.float64],
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """Compute per-gene mean and guarded standard deviation strictly on a training matrix."""
    mu = np.mean(x_train, axis=0)
    raw_sd = np.std(x_train, axis=0)
    sd = np.where(raw_sd > 1e-8, raw_sd, 1.0)
    return np.asarray(mu, dtype=np.float64), np.asarray(sd, dtype=np.float64)


def _build_inner_splits(
    y_tr: npt.NDArray[np.float64],
    groups: npt.NDArray[np.str_],
) -> tuple[tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]], ...]:
    """Construct cohort-grouped or stratified inner CV splits strictly inside `train_cohorts`."""
    y_int = (y_tr == 1.0).astype(np.int32)
    unique_groups = np.unique(groups)
    if len(unique_groups) >= 2:
        gkf = GroupKFold(n_splits=min(5, len(unique_groups)))
        candidates = tuple(
            (np.asarray(tr_idx, dtype=np.intp), np.asarray(va_idx, dtype=np.intp))
            for tr_idx, va_idx in gkf.split(np.zeros(len(y_int)), y_int, groups)
            if len(np.unique(y_int[tr_idx])) >= 2
        )
        if candidates:
            return candidates

    n_pos = int(np.sum(y_int == 1))
    n_neg = int(np.sum(y_int == 0))
    n_splits = min(5, n_pos, n_neg)
    if n_splits < 2:
        return ()
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=42)
    return tuple(
        (np.asarray(tr_idx, dtype=np.intp), np.asarray(va_idx, dtype=np.intp))
        for tr_idx, va_idx in skf.split(np.zeros(len(y_int)), y_int)
        if len(np.unique(y_int[tr_idx])) >= 2
    )


def _candidate_specs_for_kind(learner_kind: RandomMLKind) -> tuple[str, ...]:
    """Return human-readable candidate hyperparameter tags in decreasing regularization order."""
    match learner_kind:
        case "logreg":
            return tuple(f"C={c_val}" for c_val in _LOGREG_C_GRID)
        case "svm":
            return tuple(f"C={c_val}" for c_val in _SVM_C_GRID)
        case "xgboost":
            return tuple(f"max_depth={md},reg_lambda={rl}" for md, rl in _XGB_GRID)
        case "mlp":
            return tuple(f"hidden={hid},alpha={alpha}" for hid, alpha in _MLP_GRID)
        case "pytorch":
            return tuple(f"hidden={hid},weight_decay={wd}" for hid, wd in _PYTORCH_GRID)
        case _ as unreachable:
            assert_never(unreachable)


def _build_pytorch_sequential(
    in_features: int,
    hidden_dims: tuple[int, ...],
    dropout: float,
) -> nn.Sequential:
    """Construct a sample-wise LayerNorm + GELU PyTorch network in float64 without OOP subclassing."""
    layers: list[nn.Module] = []
    prev_dim = in_features
    for h_dim in hidden_dims:
        layers.extend((
            nn.Linear(prev_dim, h_dim, dtype=torch.float64),
            nn.LayerNorm(h_dim, dtype=torch.float64),
            nn.GELU(),
            nn.Dropout(p=dropout),
        ))
        prev_dim = h_dim
    layers.append(nn.Linear(prev_dim, 1, dtype=torch.float64))
    return nn.Sequential(*layers)


def _fit_pytorch_state(
    z_train: npt.NDArray[np.float64],
    y_train: npt.NDArray[np.int32],
    hidden_dims: tuple[int, ...],
    weight_decay: float,
    pos_weight: float,
) -> FittedPyTorchState:
    """Fit a deterministic float64 CPU PyTorch network and return an immutable detached state."""
    in_dim = int(z_train.shape[1])
    with torch.random.fork_rng(devices=()):
        torch.manual_seed(42)
        net = _build_pytorch_sequential(in_dim, hidden_dims, dropout=0.2)
        net.train()
        x_t = torch.as_tensor(z_train, dtype=torch.float64)
        y_t = torch.as_tensor(y_train.reshape(-1, 1), dtype=torch.float64)
        loss_fn = nn.BCEWithLogitsLoss(
            pos_weight=torch.tensor([pos_weight], dtype=torch.float64)
        )
        optimizer = torch.optim.AdamW(net.parameters(), lr=0.01, weight_decay=weight_decay)
        for _ in range(120):
            optimizer.zero_grad()
            loss = loss_fn(net(x_t), y_t)
            loss.backward()
            optimizer.step()

    frozen_sd: dict[str, torch.Tensor] = {
        k: v.detach().cpu().clone() for k, v in net.state_dict().items()
    }
    return FittedPyTorchState(
        in_features=in_dim,
        hidden_dims=hidden_dims,
        state_dict_cpu=frozen_sd,
    )


def _fit_single_estimator(
    learner_kind: RandomMLKind,
    candidate_idx: int,
    z_train: npt.NDArray[np.float64],
    y_train: npt.NDArray[np.int32],
) -> object:
    """Instantiate and fit one deterministic regularized estimator on standardized training features."""
    n_pos = max(int(np.sum(y_train == 1)), 1)
    n_neg = max(int(np.sum(y_train == 0)), 1)
    pos_weight = float(n_neg) / float(n_pos)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=ConvergenceWarning)
        match learner_kind:
            case "logreg":
                c_val = _LOGREG_C_GRID[candidate_idx]
                clf_lr = LogisticRegression(
                    C=c_val,
                    solver="lbfgs",
                    class_weight="balanced",
                    max_iter=1000,
                )
                clf_lr.fit(z_train, y_train)
                return clf_lr
            case "svm":
                c_svm = _SVM_C_GRID[candidate_idx]
                clf_svm = SVC(
                    C=c_svm,
                    kernel="rbf",
                    gamma="scale",
                    class_weight="balanced",
                    random_state=42,
                )
                clf_svm.fit(z_train, y_train)
                return clf_svm
            case "xgboost":
                max_depth, reg_lambda = _XGB_GRID[candidate_idx]
                clf_xgb = XGBClassifier(
                    n_estimators=60,
                    max_depth=max_depth,
                    learning_rate=0.05,
                    subsample=0.8,
                    colsample_bytree=0.8,
                    reg_lambda=reg_lambda,
                    scale_pos_weight=pos_weight,
                    eval_metric="logloss",
                    n_jobs=1,
                    random_state=42,
                )
                clf_xgb.fit(z_train, y_train)
                return clf_xgb
            case "mlp":
                hidden_sizes, alpha = _MLP_GRID[candidate_idx]
                clf_mlp = MLPClassifier(
                    hidden_layer_sizes=hidden_sizes,
                    activation="relu",
                    solver="lbfgs",
                    alpha=alpha,
                    max_iter=300,
                    random_state=42,
                )
                clf_mlp.fit(z_train, y_train)
                return clf_mlp
            case "pytorch":
                pt_hidden, pt_wd = _PYTORCH_GRID[candidate_idx]
                return _fit_pytorch_state(
                    z_train=z_train,
                    y_train=y_train,
                    hidden_dims=pt_hidden,
                    weight_decay=pt_wd,
                    pos_weight=pos_weight,
                )
            case _ as unreachable:
                assert_never(unreachable)


def _predict_raw_margins(
    learner_kind: RandomMLKind,
    estimator: object,
    z_eval: npt.NDArray[np.float64],
) -> Result[npt.NDArray[np.float64], str]:
    """Compute continuous 1D decision margins / log-odds strictly pointwise across rows of `z_eval`."""
    match learner_kind:
        case "logreg":
            if not isinstance(estimator, LogisticRegression):
                return Failure("Expected fitted LogisticRegression estimator.")
            margins_lr = np.asarray(estimator.decision_function(z_eval), dtype=np.float64)
            return Success(margins_lr.reshape(-1))
        case "svm":
            if not isinstance(estimator, SVC):
                return Failure("Expected fitted SVC estimator.")
            margins_svm = np.asarray(estimator.decision_function(z_eval), dtype=np.float64)
            return Success(margins_svm.reshape(-1))
        case "xgboost":
            if not isinstance(estimator, XGBClassifier):
                return Failure("Expected fitted XGBClassifier estimator.")
            margins_xgb = np.asarray(estimator.predict(z_eval, output_margin=True), dtype=np.float64)
            return Success(margins_xgb.reshape(-1))
        case "mlp":
            if not isinstance(estimator, MLPClassifier):
                return Failure("Expected fitted MLPClassifier estimator.")
            probs = np.clip(np.asarray(estimator.predict_proba(z_eval)[:, 1], dtype=np.float64), 1e-6, 1.0 - 1e-6)
            logits = np.log(probs / (1.0 - probs))
            return Success(np.asarray(logits, dtype=np.float64).reshape(-1))
        case "pytorch":
            if not isinstance(estimator, FittedPyTorchState):
                return Failure("Expected FittedPyTorchState estimator.")
            net_eval = _build_pytorch_sequential(
                in_features=estimator.in_features,
                hidden_dims=estimator.hidden_dims,
                dropout=0.0,
            )
            net_eval.load_state_dict(dict(estimator.state_dict_cpu))
            net_eval.eval()
            with torch.no_grad():
                logits_pt = net_eval(torch.as_tensor(z_eval, dtype=torch.float64)).reshape(-1).numpy()
            return Success(np.asarray(logits_pt, dtype=np.float64))
        case _ as unreachable:
            assert_never(unreachable)


def _make_ml_gene_classifier(
    predictor_name: str,
    genes: Sequence[str],
    learner_kind: RandomMLKind,
) -> ClassifierSpec[FittedRandomGeneMLModel]:
    """Construct a zero-leakage `ClassifierSpec` for `learner_kind` over a fixed gene tuple."""
    dedup_genes = tuple(dict.fromkeys(g.strip() for g in genes if g.strip()))
    req_genes = frozenset(dedup_genes)

    def _fit(
        train_cohorts: Sequence[MultiOmicCohort],
    ) -> Result[tuple[FittedRandomGeneMLModel, CalibrationParams], str]:
        if not dedup_genes:
            return Failure(f"Classifier '{predictor_name}' requires at least one gene.")

        match _extract_labeled_log_tpm_blocks(train_cohorts, dedup_genes):
            case Failure(err):
                return Failure(f"{predictor_name}: {err}")
            case Success((x_raw, y_flt, groups)):
                pass

        y_int = (y_flt == 1.0).astype(np.int32)
        candidate_tags = _candidate_specs_for_kind(learner_kind)
        inner_splits = _build_inner_splits(y_flt, groups)

        best_idx = 0
        best_auc = -1.0
        best_oof: npt.NDArray[np.float64] = np.full(len(y_int), np.nan, dtype=np.float64)

        if inner_splits:
            for cand_idx in range(len(candidate_tags)):
                oof_vec = np.full(len(y_int), np.nan, dtype=np.float64)
                for tr_i, va_i in inner_splits:
                    mu_f, sd_f = _compute_standardizer(x_raw[tr_i])
                    z_tr_f = (x_raw[tr_i] - mu_f) / sd_f
                    z_va_f = (x_raw[va_i] - mu_f) / sd_f
                    est_f = _fit_single_estimator(learner_kind, cand_idx, z_tr_f, y_int[tr_i])
                    match _predict_raw_margins(learner_kind, est_f, z_va_f):
                        case Success(va_margins):
                            oof_vec[va_i] = va_margins
                        case Failure(_):
                            continue

                valid_mask = np.isfinite(oof_vec)
                if int(np.sum(valid_mask)) >= 6 and len(np.unique(y_int[valid_mask])) >= 2:
                    auc_val = float(roc_auc_score(y_int[valid_mask], oof_vec[valid_mask]))
                    if auc_val > best_auc + 1e-9:
                        best_auc = auc_val
                        best_idx = cand_idx
                        best_oof = oof_vec

        mu_full, sd_full = _compute_standardizer(x_raw)
        z_full = (x_raw - mu_full) / sd_full
        final_est = _fit_single_estimator(learner_kind, best_idx, z_full, y_int)

        valid_oof = np.isfinite(best_oof)
        if int(np.sum(valid_oof)) >= 6 and len(np.unique(y_int[valid_oof])) >= 2:
            cal = fit_calibration_head(y_flt[valid_oof].tolist(), best_oof[valid_oof].tolist())
        else:
            match _predict_raw_margins(learner_kind, final_est, z_full):
                case Failure(err):
                    return Failure(err)
                case Success(insample_margins):
                    cal = fit_calibration_head(y_flt.tolist(), insample_margins.tolist())

        model_state = FittedRandomGeneMLModel(
            learner_kind=learner_kind,
            feature_genes=dedup_genes,
            feature_means=tuple(float(v) for v in mu_full.tolist()),
            feature_stds=tuple(float(v) for v in sd_full.tolist()),
            estimator=final_est,
            selected_hyperparam_desc=candidate_tags[best_idx],
        )
        return Success((model_state, cal))

    def _predict(
        test_cohort: MultiOmicCohort,
        model: FittedRandomGeneMLModel,
        cal: CalibrationParams,
    ) -> Result[PredictionResult, str]:
        missing = [g for g in model.feature_genes if g not in test_cohort.expression_tpm.columns]
        if missing:
            return Failure(
                f"Test cohort '{test_cohort.cohort_id}' missing required genes for '{predictor_name}': {missing[:5]}"
            )
        if test_cohort.expression_tpm.is_empty():
            return Failure(f"Test cohort '{test_cohort.cohort_id}' has empty RNA expression.")

        raw_te = test_cohort.expression_tpm.select(list(model.feature_genes)).to_numpy().astype(np.float64)
        log_te = np.log2(np.maximum(np.nan_to_num(raw_te, nan=0.0, posinf=0.0, neginf=0.0), 0.0) + 1.0)
        mu_arr = np.asarray(model.feature_means, dtype=np.float64)
        sd_arr = np.asarray(model.feature_stds, dtype=np.float64)
        z_te = (log_te - mu_arr) / sd_arr

        return _predict_raw_margins(model.learner_kind, model.estimator, z_te).map(
            lambda margins: build_calibrated_prediction_result(
                predictor_name=predictor_name,
                category=PredictorCategory.SIGNATURE,
                sample_ids=test_cohort.expression_tpm["sample_id"].to_list(),
                raw_scores=margins.tolist(),
                calibration=cal,
            )
        )

    return ClassifierSpec(
        predictor_name=predictor_name,
        category=PredictorCategory.SIGNATURE,
        required_modality="rna",
        required_genes=req_genes,
        fit_fn=_fit,
        predict_fn=_predict,
        model_type=FittedRandomGeneMLModel,
    )


def make_logreg_gene_classifier(
    predictor_name: str = RANDOM_LOGREG_PREDICTOR_ID,
    genes: Sequence[str] = RANDOM_GENES_LOGREG,
) -> ClassifierSpec[FittedRandomGeneMLModel]:
    """Construct a zero-leakage L2 Logistic Regression classifier over `genes`."""
    return _make_ml_gene_classifier(predictor_name, genes, "logreg")


def make_svm_gene_classifier(
    predictor_name: str = RANDOM_SVM_PREDICTOR_ID,
    genes: Sequence[str] = RANDOM_GENES_SVM,
) -> ClassifierSpec[FittedRandomGeneMLModel]:
    """Construct a zero-leakage RBF Support Vector Machine classifier over `genes`."""
    return _make_ml_gene_classifier(predictor_name, genes, "svm")


def make_xgboost_gene_classifier(
    predictor_name: str = RANDOM_XGBOOST_PREDICTOR_ID,
    genes: Sequence[str] = RANDOM_GENES_XGBOOST,
) -> ClassifierSpec[FittedRandomGeneMLModel]:
    """Construct a zero-leakage XGBoost gradient-boosted tree classifier over `genes`."""
    return _make_ml_gene_classifier(predictor_name, genes, "xgboost")


def make_mlp_gene_classifier(
    predictor_name: str = RANDOM_MLP_PREDICTOR_ID,
    genes: Sequence[str] = RANDOM_GENES_MLP,
) -> ClassifierSpec[FittedRandomGeneMLModel]:
    """Construct a zero-leakage Multi-Layer Perceptron neural classifier over `genes`."""
    return _make_ml_gene_classifier(predictor_name, genes, "mlp")


def make_pytorch_gene_classifier(
    predictor_name: str = RANDOM_PYTORCH_PREDICTOR_ID,
    genes: Sequence[str] = RANDOM_GENES_PYTORCH,
) -> ClassifierSpec[FittedRandomGeneMLModel]:
    """Construct a zero-leakage PyTorch LayerNorm-GELU neural network classifier over `genes`."""
    return _make_ml_gene_classifier(predictor_name, genes, "pytorch")


def build_random_gene_ml_classifiers() -> tuple[BiomarkerClassifier, ...]:
    """Construct the 5 fixed hardcoded random-gene ML classifiers (LogReg, SVM, XGBoost, MLP, PyTorch)."""
    return (
        make_logreg_gene_classifier(),
        make_svm_gene_classifier(),
        make_xgboost_gene_classifier(),
        make_mlp_gene_classifier(),
        make_pytorch_gene_classifier(),
    )
