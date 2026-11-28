"""Time-to-event survival evaluation (Harrell's C-index & Cox Proportional Hazards)."""

from __future__ import annotations

from typing import Mapping, Sequence
import numpy as np
import numpy.typing as npt
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.maybe import Maybe, Nothing, Some
from returns.result import Failure, Result, Success
from statsmodels.duration.hazard_regression import PHReg  # type: ignore[import-untyped]

from ..schemas import MultiOmicCohort, PredictionResult, extract_sample_to_patient_map
from .dca import calculate_decision_curve
from .pooling import pool_calibrated_oof_predictions


class CIndexResult(BaseModel):
    """Concordance index evaluation result with bootstrap confidence intervals."""
    model_config = ConfigDict(frozen=True)

    c_index: float
    ci_lower: float
    ci_upper: float
    p_value_vs_half: float
    n_samples: int
    n_events: int
    n_comparable_pairs: int


class CoxHazardResult(BaseModel):
    """Univariable Cox Proportional Hazards regression result."""
    model_config = ConfigDict(frozen=True)

    hazard_ratio: float
    hr_ci_lower: float
    hr_ci_upper: float
    coefficient: float
    se_coefficient: float
    p_value: float
    n_samples: int
    n_events: int


def compute_c_index_raw(
    times: npt.NDArray[np.float64],
    events: npt.NDArray[np.int64] | npt.NDArray[np.float64],
    scores: npt.NDArray[np.float64],
    higher_is_better: bool = True,
) -> tuple[float, int]:
    """Calculate Harrell's C-index across all comparable pairs using vectorized upper-triangle broadcasting."""
    n = len(times)
    if n < 2:
        return 0.5, 0

    t_i = times[:, None]
    t_j = times[None, :]
    e_i = events[:, None]
    e_j = events[None, :]
    s_i = scores[:, None]
    s_j = scores[None, :]

    tri = np.triu(np.ones((n, n), dtype=bool), k=1)

    case1 = (t_i < t_j) & (e_i == 1) & tri
    case2 = (t_i > t_j) & (e_j == 1) & tri
    case3 = (t_i == t_j) & (e_i == 1) & (e_j == 1) & tri

    comparable = case1 | case2 | case3
    n_comp = int(np.sum(comparable))
    if n_comp == 0:
        return 0.5, 0

    diff = (s_j - s_i) if higher_is_better else (s_i - s_j)

    conc = float(
        np.sum(case1 & (diff > 0))
        + np.sum(case2 & (diff < 0))
        + np.sum(case3 & (diff == 0))
    )
    tied = float(
        np.sum(case1 & (diff == 0))
        + np.sum(case2 & (diff == 0))
        + np.sum(case3 & (diff != 0))
    )

    c = (conc + 0.5 * tied) / n_comp
    return float(c), n_comp


def calculate_c_index_bootstrap(
    times: Sequence[float],
    events: Sequence[float | int | bool],
    scores: Sequence[float],
    n_bootstrap: int = 500,
    alpha: float = 0.05,
    seed: int = 42,
    higher_is_better: bool = True,
) -> Result[CIndexResult, str]:
    """Calculate Harrell's C-index with empirical bootstrap 95% CI and two-sided p-value vs chance (0.50)."""
    try:
        t_arr = np.asarray(times, dtype=float)
        e_arr = np.asarray(events, dtype=int)
        s_arr = np.asarray(scores, dtype=float)

        valid_mask = np.isfinite(t_arr) & np.isfinite(e_arr) & np.isfinite(s_arr) & (t_arr > 0)
        t_clean = t_arr[valid_mask]
        e_clean = e_arr[valid_mask]
        s_clean = s_arr[valid_mask]

        n_samples = len(t_clean)
        n_events = int(np.sum(e_clean))

        if n_samples < 5 or n_events < 2:
            return Failure(f"Insufficient survival data: n_samples={n_samples}, n_events={n_events}")

        point_c, n_comp = compute_c_index_raw(t_clean, e_clean, s_clean, higher_is_better=higher_is_better)
        if n_comp == 0:
            return Failure("Zero comparable pairs in survival dataset.")

        # Bootstrap resampling
        rng = np.random.default_rng(seed)
        boot_c_list: list[float] = []

        for _ in range(n_bootstrap):
            idx = rng.choice(n_samples, size=n_samples, replace=True)
            t_b, e_b, s_b = t_clean[idx], e_clean[idx], s_clean[idx]
            if np.sum(e_b) < 1:
                continue
            b_c, b_comp = compute_c_index_raw(t_b, e_b, s_b, higher_is_better=higher_is_better)
            if b_comp > 0:
                boot_c_list.append(b_c)

        if len(boot_c_list) < 20:
            return Success(
                CIndexResult(
                    c_index=point_c,
                    ci_lower=point_c,
                    ci_upper=point_c,
                    p_value_vs_half=1.0,
                    n_samples=n_samples,
                    n_events=n_events,
                    n_comparable_pairs=n_comp,
                )
            )

        boot_arr = np.asarray(boot_c_list)
        ci_lower = float(np.percentile(boot_arr, 100.0 * (alpha / 2.0)))
        ci_upper = float(np.percentile(boot_arr, 100.0 * (1.0 - alpha / 2.0)))

        # Two-sided empirical p-value vs 0.50
        p_le = float(np.mean(boot_arr <= 0.5))
        p_ge = float(np.mean(boot_arr >= 0.5))
        p_val = min(1.0, 2.0 * min(p_le, p_ge))

        return Success(
            CIndexResult(
                c_index=point_c,
                ci_lower=ci_lower,
                ci_upper=ci_upper,
                p_value_vs_half=p_val,
                n_samples=n_samples,
                n_events=n_events,
                n_comparable_pairs=n_comp,
            )
        )
    except Exception as exc:
        return Failure(f"Failed to calculate C-index: {exc}")


def fit_univariable_cox(
    times: Sequence[float],
    events: Sequence[float | int | bool],
    scores: Sequence[float],
    standardize_score: bool = True,
    strata: Maybe[Sequence[str | int]] = Nothing,
) -> Result[CoxHazardResult, str]:
    """Fit a univariable Cox Proportional Hazards regression model using statsmodels PHReg.

    If standardize_score is True, scores are z-scored so the Hazard Ratio represents
    the hazard multiplier per 1 standard deviation increase in score.
    When `strata` is Some(...), fits a stratified Cox model allowing cohort-specific baseline hazards.
    """
    try:
        t_arr = np.asarray(times, dtype=float)
        e_arr = np.asarray(events, dtype=int)
        s_arr = np.asarray(scores, dtype=float)

        valid_mask = np.isfinite(t_arr) & np.isfinite(e_arr) & np.isfinite(s_arr) & (t_arr > 0)
        t_clean = t_arr[valid_mask]
        e_clean = e_arr[valid_mask]
        s_clean = s_arr[valid_mask]

        n_samples = len(t_clean)
        n_events = int(np.sum(e_clean))

        if n_samples < 10 or n_events < 3:
            return Failure(f"Insufficient survival data for Cox model: n_samples={n_samples}, n_events={n_events}")

        if standardize_score:
            std_val = float(np.std(s_clean))
            if std_val > 1e-8:
                s_model = (s_clean - float(np.mean(s_clean))) / std_val
            else:
                return Failure("Score has zero variance; cannot fit Cox regression.")
        else:
            if float(np.std(s_clean)) <= 1e-8:
                return Failure("Score has zero variance; cannot fit Cox regression.")
            s_model = s_clean

        u_vals = np.unique(s_model)
        if len(u_vals) <= 2:
            if len(u_vals) < 2:
                return Failure("Binary predictor has fewer than 2 levels; cannot fit Cox regression.")
            arm0_mask = s_model == u_vals[0]
            arm1_mask = s_model == u_vals[1]
            if int(np.sum(arm0_mask)) < 2 or int(np.sum(arm1_mask)) < 2:
                return Failure("Binary Cox regression requires at least 2 samples per exposure arm.")
            if int(np.sum(e_clean[arm0_mask])) == 0 or int(np.sum(e_clean[arm1_mask])) == 0:
                return Failure("Zero-event arm in binary Cox regression indicates complete separation.")

        strata_arg: list[str] | None = None
        match strata:
            case Some(s_vals):
                if len(s_vals) != len(t_arr):
                    return Failure(f"Strata length ({len(s_vals)}) does not match times ({len(t_arr)}).")
                strata_arg = [str(v) for v, keep in zip(s_vals, valid_mask.tolist(), strict=True) if keep]
            case _:
                pass

        exog_mat = s_model.reshape(-1, 1)
        mod = (
            PHReg(
                endog=t_clean,
                exog=exog_mat,
                status=e_clean,
                strata=np.asarray(strata_arg, dtype=object),
            )
            if strata_arg is not None
            else PHReg(endog=t_clean, exog=exog_mat, status=e_clean)
        )
        res = mod.fit(disp=False)

        coef = float(res.params[0])
        bse = float(res.bse[0])
        p_val = float(res.pvalues[0])
        ci = res.conf_int()
        hr = float(np.exp(np.clip(coef, -50.0, 50.0)))
        hr_lower = float(np.exp(ci[0, 0]))
        hr_upper = float(np.exp(ci[0, 1]))

        if (
            not np.isfinite(coef)
            or not np.isfinite(bse)
            or not np.isfinite(p_val)
            or not np.isfinite(hr_lower)
            or not np.isfinite(hr_upper)
            or abs(coef) > 10.0
            or bse > 10.0
            or hr_upper > 1e4
        ):
            return Failure(
                f"Degenerate Cox PH fit (quasi-complete separation): coef={coef:.3f}, se={bse:.3f}."
            )

        return Success(
            CoxHazardResult(
                hazard_ratio=hr,
                hr_ci_lower=hr_lower,
                hr_ci_upper=hr_upper,
                coefficient=coef,
                se_coefficient=bse,
                p_value=p_val,
                n_samples=n_samples,
                n_events=n_events,
            )
        )
    except Exception as exc:
        return Failure(f"Failed to fit Cox Proportional Hazards model: {exc}")


def _evaluate_clinical_survival_and_dca_table(
    predictors: Sequence[PredictionResult],
    clinical_df: pl.DataFrame,
    cohort_id: str,
    cancer_type: str,
    n_bootstrap: int,
    thresholds: Sequence[float] | None,
    seed: int,
    stratify_by_source_cohort: bool,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Evaluate OS/PFS survival and precalibrated DCA uniformly across `predictors` on one cohort/pool."""
    survival_records: list[dict[str, object]] = []
    dca_records: list[dict[str, object]] = []

    endpoints = (
        ("OS", "os_months", "os_event"),
        ("PFS", "pfs_months", "pfs_event"),
    )
    for ep_name, time_col, event_col in endpoints:
        if time_col not in clinical_df.columns or event_col not in clinical_df.columns:
            continue
        clin_sub = clinical_df.filter(
            pl.col(time_col).is_not_null()
            & pl.col(time_col).cast(pl.Float64).is_finite()
            & (pl.col(time_col).cast(pl.Float64) > 0)
            & pl.col(event_col).is_not_null()
            & pl.col(event_col).cast(pl.Float64).is_finite()
        )
        if len(clin_sub) < 5 or int(clin_sub[event_col].cast(pl.Int64).sum()) < 2:
            continue

        for pred in predictors:
            merged = clin_sub.join(pred.predictions, on="sample_id", how="inner").filter(
                pl.col("score").is_not_null() & pl.col("score").is_finite()
            )
            if len(merged) < 5:
                continue

            times = merged[time_col].cast(pl.Float64).to_list()
            events = merged[event_col].cast(pl.Int64).to_list()
            scores = merged["score"].cast(pl.Float64).to_list()

            c_res = calculate_c_index_bootstrap(times, events, scores, n_bootstrap=n_bootstrap, seed=seed)
            strata_maybe: Maybe[Sequence[str | int]] = (
                Some([str(v) for v in merged["_source_cohort"].to_list()])
                if stratify_by_source_cohort and "_source_cohort" in merged.columns
                else Nothing
            )
            cox_res = fit_univariable_cox(
                times,
                events,
                scores,
                standardize_score=True,
                strata=strata_maybe,
            )

            c_val, ci_l, ci_u, p_c = np.nan, np.nan, np.nan, np.nan
            match c_res:
                case Success(ci_model):
                    c_val = ci_model.c_index
                    ci_l = ci_model.ci_lower
                    ci_u = ci_model.ci_upper
                    p_c = ci_model.p_value_vs_half
                case Failure(_):
                    pass

            hr_val, hr_l, hr_u, coef, bse, p_cox = np.nan, np.nan, np.nan, np.nan, np.nan, np.nan
            match cox_res:
                case Success(cox_model):
                    hr_val = cox_model.hazard_ratio
                    hr_l = cox_model.hr_ci_lower
                    hr_u = cox_model.hr_ci_upper
                    coef = cox_model.coefficient
                    bse = cox_model.se_coefficient
                    p_cox = cox_model.p_value
                case Failure(_):
                    pass

            if np.isfinite(c_val) or np.isfinite(hr_val):
                survival_records.append({
                    "cohort_id": cohort_id,
                    "cancer_type": cancer_type,
                    "predictor_name": pred.predictor_name,
                    "category": pred.category.value,
                    "endpoint": ep_name,
                    "n_samples": len(merged),
                    "n_events": int(sum(events)),
                    "c_index": c_val,
                    "ci_lower": ci_l,
                    "ci_upper": ci_u,
                    "p_value_c_index": p_c,
                    "hazard_ratio": hr_val,
                    "hr_ci_lower": hr_l,
                    "hr_ci_upper": hr_u,
                    "coefficient": coef,
                    "se_coefficient": bse,
                    "p_value_cox": p_cox,
                })

    if "response_binary" in clinical_df.columns:
        resp_sub = clinical_df.filter(
            pl.col("response_binary").is_not_null() & pl.col("response_binary").cast(pl.Float64).is_finite()
        )
        n_tot = len(resp_sub)
        n_pos = int(resp_sub["response_binary"].cast(pl.Int64).sum()) if n_tot > 0 else 0
        if n_tot >= 10 and n_pos >= 3 and (n_tot - n_pos) >= 3:
            seen_baselines = False
            for pred in predictors:
                merged_dca = resp_sub.join(pred.predictions, on="sample_id", how="inner").filter(
                    pl.col("score").is_not_null() & pl.col("score").is_finite()
                )
                if len(merged_dca) < 10:
                    continue
                prob_maybe: Maybe[Sequence[float]] = (
                    Some(merged_dca["probability"].fill_null(0.5).cast(pl.Float64).to_list())
                    if "probability" in merged_dca.columns
                    else Nothing
                )
                match calculate_decision_curve(
                    merged_dca["response_binary"].cast(pl.Int64).to_list(),
                    merged_dca["score"].cast(pl.Float64).to_list(),
                    predictor_name=pred.predictor_name,
                    thresholds=thresholds,
                    calibration="precalibrated",
                    y_prob=prob_maybe,
                ):
                    case Success(dca_df):
                        for row in dca_df.to_dicts():
                            strat = str(row["strategy"])
                            if strat in ("Treat All", "Treat None"):
                                if not seen_baselines:
                                    dca_records.append(dict(row) | {"cohort_id": cohort_id})
                            else:
                                dca_records.append(dict(row) | {"cohort_id": cohort_id})
                        seen_baselines = True
                    case Failure(_):
                        continue

    return survival_records, dca_records


def evaluate_oof_survival_and_dca(
    raw_cohorts: Mapping[str, MultiOmicCohort],
    oof_predictions_by_cohort: Mapping[str, Sequence[PredictionResult]],
    combined_pools: Sequence[tuple[str, str, tuple[str, ...]]] = (),
    n_bootstrap: int = 500,
    thresholds: Maybe[Sequence[float]] = Nothing,
    seed: int = 42,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Evaluate OS/PFS survival and precalibrated DCA strictly on held-out 1-per-patient predictions."""
    thresh_seq: Sequence[float] | None = thresholds.value_or(None)
    all_surv: list[dict[str, object]] = []
    all_dca: list[dict[str, object]] = []
    dedup_clin_by_cid: dict[str, pl.DataFrame] = {}

    for cid, preds in oof_predictions_by_cohort.items():
        if cid not in raw_cohorts or not preds:
            continue
        cohort = raw_cohorts[cid]
        covered_sids: set[str] = {
            str(sid)
            for p in preds
            for sid in p.predictions["sample_id"].to_list()
        }
        pat_map = extract_sample_to_patient_map(cohort)
        seen_pats: set[str] = set()
        dedup_sids: list[str] = []
        for sid in cohort.sample_ids:
            if sid in covered_sids:
                pkey = pat_map.get(sid, f"{cid}::{sid}")
                if pkey not in seen_pats:
                    seen_pats.add(pkey)
                    dedup_sids.append(sid)

        clin_dedup = pl.DataFrame({"sample_id": dedup_sids}).join(
            cohort.clinical_annotations, on="sample_id", how="inner"
        )
        dedup_clin_by_cid[cid] = clin_dedup
        s_recs, d_recs = _evaluate_clinical_survival_and_dca_table(
            predictors=preds,
            clinical_df=clin_dedup,
            cohort_id=cid,
            cancer_type=cohort.cancer_type,
            n_bootstrap=n_bootstrap,
            thresholds=thresh_seq,
            seed=seed,
            stratify_by_source_cohort=False,
        )
        all_surv.extend(s_recs)
        all_dca.extend(d_recs)

    for pool_id, pool_cancer_type, member_cids in combined_pools:
        strata_tuples = [
            (cid, dedup_clin_by_cid[cid], oof_predictions_by_cohort[cid])
            for cid in member_cids
            if cid in dedup_clin_by_cid and cid in oof_predictions_by_cohort and len(oof_predictions_by_cohort[cid]) > 0
        ]
        if len(strata_tuples) < 2:
            continue
        match pool_calibrated_oof_predictions(strata_tuples, group_id=pool_id, use_raw_score=False):
            case Success((pooled_clin, pooled_preds)):
                ps_recs, pd_recs = _evaluate_clinical_survival_and_dca_table(
                    predictors=pooled_preds,
                    clinical_df=pooled_clin,
                    cohort_id=pool_id,
                    cancer_type=pool_cancer_type,
                    n_bootstrap=n_bootstrap,
                    thresholds=thresh_seq,
                    seed=seed,
                    stratify_by_source_cohort=True,
                )
                all_surv.extend(ps_recs)
                all_dca.extend(pd_recs)
            case Failure(_):
                continue

    return pl.DataFrame(all_surv), pl.DataFrame(all_dca)
