"""Decision Curve Analysis (DCA) and clinical utility benchmarking."""

from __future__ import annotations

from typing import Literal, Sequence, assert_never
import numpy as np
import numpy.typing as npt
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success
from sklearn.linear_model import LogisticRegression  # type: ignore[import-untyped]


class DCAResultRecord(BaseModel):
    """Point evaluation for a strategy at a specific threshold probability."""
    model_config = ConfigDict(frozen=True)

    threshold: float
    strategy: str  # 'model', 'treat_all', 'treat_none'
    net_benefit: float
    true_positives: int
    false_positives: int
    interventions_avoided_per_100: float


def calibrate_probabilities(
    y_true: npt.NDArray[np.int64] | npt.NDArray[np.float64],
    y_score: npt.NDArray[np.float64],
    method: Literal["precalibrated", "logistic", "minmax"] = "logistic",
) -> npt.NDArray[np.float64]:
    """Calibrate continuous biomarker scores into predicted probabilities in [0, 1]."""
    match method:
        case "precalibrated":
            in_unit_interval = bool(np.all((y_score >= 0.0) & (y_score <= 1.0)))
            return (
                np.clip(y_score, 0.0, 1.0)
                if in_unit_interval
                else 1.0 / (1.0 + np.exp(-np.clip(y_score, -30.0, 30.0)))
            )
        case "logistic":
            clf = LogisticRegression(solver="lbfgs")
            clf.fit(y_score.reshape(-1, 1), y_true)
            probs = clf.predict_proba(y_score.reshape(-1, 1))[:, 1]
            return np.asarray(probs, dtype=np.float64)
        case "minmax":
            s_min, s_max = float(np.min(y_score)), float(np.max(y_score))
            return (
                (y_score - s_min) / (s_max - s_min)
                if s_max > s_min
                else np.full_like(y_score, 0.5)
            )
        case _ as unreachable:
            assert_never(unreachable)


def calculate_decision_curve(
    y_true: Sequence[float | int | bool],
    y_score: Sequence[float],
    predictor_name: str = "Biomarker",
    thresholds: Sequence[float] | None = None,
    calibration: Literal["precalibrated", "logistic", "minmax"] = "logistic",
    y_prob: Maybe[Sequence[float]] = Nothing,
) -> Result[pl.DataFrame, str]:
    """Compute Decision Curve Analysis (DCA) comparing the biomarker model against Treat All and Treat None.

    When `y_prob` is `Some(...)`, uses the strictly training-calibrated out-of-sample probabilities
    directly with zero test-label Platt refitting.
    """
    try:
        t_arr = np.asarray(y_true, dtype=np.int64)
        s_arr = np.asarray(y_score, dtype=np.float64)

        match y_prob:
            case Some(probs):
                p_arr = np.asarray(probs, dtype=np.float64)
                if len(p_arr) != len(t_arr):
                    return Failure(f"Probability length ({len(p_arr)}) does not match y_true ({len(t_arr)}).")
                valid_mask = np.isfinite(t_arr) & np.isfinite(p_arr)
                t_clean = t_arr[valid_mask]
                prob_pred = np.clip(p_arr[valid_mask], 0.0, 1.0)
            case _:
                valid_mask = np.isfinite(t_arr) & np.isfinite(s_arr)
                t_clean = t_arr[valid_mask]
                s_clean = s_arr[valid_mask]
                if len(t_clean) < 5 or int(np.sum(t_clean)) < 1 or int(np.sum(t_clean)) == len(t_clean):
                    return Failure(
                        f"Invalid outcome distribution for DCA: N={len(t_clean)}, Positives={int(np.sum(t_clean))}"
                    )
                prob_pred = calibrate_probabilities(t_clean, s_clean, method=calibration)

        n_samples = len(t_clean)
        n_pos = int(np.sum(t_clean))

        if n_samples < 5 or n_pos < 1 or n_pos == n_samples:
            return Failure(f"Invalid outcome distribution for DCA: N={n_samples}, Positives={n_pos}")

        threshold_grid = (
            np.linspace(0.05, 0.80, 31)
            if thresholds is None
            else np.asarray(thresholds, dtype=np.float64)
        )

        records: list[dict[str, object]] = []

        for p_t in threshold_grid:
            if p_t <= 0.0 or p_t >= 1.0:
                continue

            weight = p_t / (1.0 - p_t)

            # 1. Model Strategy: treat if prob_pred >= p_t
            pred_positive = prob_pred >= p_t
            tp_model = int(np.sum((pred_positive) & (t_clean == 1)))
            fp_model = int(np.sum((pred_positive) & (t_clean == 0)))
            nb_model = (tp_model / n_samples) - (fp_model / n_samples) * weight

            # 2. Treat All Strategy
            tp_all = n_pos
            fp_all = n_samples - n_pos
            nb_all = (tp_all / n_samples) - (fp_all / n_samples) * weight

            # 3. Treat None Strategy
            nb_none = 0.0

            # Interventions avoided per 100 patients compared to Treat All
            avoided = ((nb_model - nb_all) / weight) * 100.0 if weight > 0 else 0.0

            records.append({
                "threshold": float(p_t),
                "strategy": predictor_name,
                "net_benefit": float(nb_model),
                "true_positives": tp_model,
                "false_positives": fp_model,
                "interventions_avoided_per_100": float(avoided),
            })
            records.append({
                "threshold": float(p_t),
                "strategy": "Treat All",
                "net_benefit": float(nb_all),
                "true_positives": tp_all,
                "false_positives": fp_all,
                "interventions_avoided_per_100": 0.0,
            })
            records.append({
                "threshold": float(p_t),
                "strategy": "Treat None",
                "net_benefit": float(nb_none),
                "true_positives": 0,
                "false_positives": 0,
                "interventions_avoided_per_100": float(fp_all / n_samples * 100.0),
            })

        return Success(pl.DataFrame(records))
    except Exception as exc:
        return Failure(f"DCA calculation failed for {predictor_name}: {exc}")
