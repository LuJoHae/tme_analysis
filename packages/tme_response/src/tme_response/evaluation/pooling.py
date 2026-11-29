"""Pure functional cross-cohort score standardization, LOCO pooling, and meta-analytic synthesis."""

from __future__ import annotations

from typing import Literal, Sequence, assert_never
import numpy as np
import polars as pl
from scipy import stats
from returns.result import Failure, Result, Success

from ..schemas import PredictionResult
from ..types import PredictorCategory

MetaAggregationMethod = Literal["random_effects", "fixed_effects", "unweighted_mean"]


def standardize_prediction_scores(prediction: PredictionResult) -> PredictionResult:
    """Standardize prediction scores within a cohort to zero mean and unit variance (z-score).

    Preserves monotonic intra-cohort ranking while aligning cross-study baselines.
    If standard deviation is zero (invariant score), values are centered to 0.0.
    """
    scores = prediction.predictions["score"].to_numpy()
    std = float(np.std(scores))
    mean = float(np.mean(scores))

    z_scores = (scores - mean) / std if std > 1e-9 else np.zeros_like(scores)
    updated_df = prediction.predictions.with_columns(pl.Series("score", z_scores))

    return PredictionResult(
        predictor_name=prediction.predictor_name,
        category=prediction.category,
        predictions=updated_df,
    )


def standardize_with_reference_stats(
    prediction: PredictionResult,
    ref_mean: float,
    ref_std: float,
) -> PredictionResult:
    """Standardize prediction scores using strictly out-of-cohort training mean and standard deviation."""
    scores = prediction.predictions["score"].to_numpy().astype(np.float64)
    denom = ref_std if ref_std > 1e-9 else 1.0
    z_scores = (scores - ref_mean) / denom
    updated_df = prediction.predictions.with_columns(pl.Series("score", z_scores))
    return PredictionResult(
        predictor_name=prediction.predictor_name,
        category=prediction.category,
        predictions=updated_df,
    )


def pool_cohort_stratum_data(
    cohort_strata: Sequence[tuple[str, pl.DataFrame, Sequence[PredictionResult]]],
    group_id: str,
    cancer_type: str,
    standardize: bool = True,
) -> Result[tuple[pl.DataFrame, tuple[PredictionResult, ...]], str]:
    """Pool clinical response annotations and prediction scores across multiple cohorts.

    Filters each prediction strictly to `clin_df["sample_id"]` BEFORE standardization so
    out-of-stratum samples (e.g. On-Treatment biopsies) never contaminate baseline z-scores.
    """
    if not cohort_strata:
        return Failure("No cohort strata provided for pooling.")

    pooled_clin_dfs: list[pl.DataFrame] = []
    pred_collector: dict[str, tuple[PredictorCategory, list[pl.DataFrame]]] = {}

    for cohort_id, clin_df, preds in cohort_strata:
        if clin_df.is_empty():
            continue

        valid_ids = clin_df["sample_id"].to_list()
        clin_cols = [
            c
            for c in ["sample_id", "response_binary", "response_recist", "biopsy_timepoint"]
            if c in clin_df.columns
        ]
        prefixed_clin = clin_df.select(clin_cols).with_columns(
            pl.concat_str([pl.lit(f"{cohort_id}::"), pl.col("sample_id")]).alias("sample_id")
        )
        pooled_clin_dfs.append(prefixed_clin)

        for p in preds:
            pred_cols = [c for c in ["sample_id", "score", "binary_call"] if c in p.predictions.columns]
            stratum_pred_df = p.predictions.select(pred_cols).filter(
                pl.col("sample_id").is_in(valid_ids)
            )
            if stratum_pred_df.is_empty():
                continue

            stratum_p = PredictionResult(
                predictor_name=p.predictor_name,
                category=p.category,
                predictions=stratum_pred_df,
            )
            proc_p = standardize_prediction_scores(stratum_p) if standardize else stratum_p
            prefixed_preds = proc_p.predictions.with_columns(
                pl.concat_str([pl.lit(f"{cohort_id}::"), pl.col("sample_id")]).alias("sample_id")
            )
            if p.predictor_name not in pred_collector:
                pred_collector[p.predictor_name] = (p.category, [])
            pred_collector[p.predictor_name][1].append(prefixed_preds)

    if not pooled_clin_dfs:
        return Failure(f"All cohort strata were empty for group '{group_id}'.")

    pooled_clinical = pl.concat(pooled_clin_dfs, how="diagonal_relaxed")

    pooled_predictions: list[PredictionResult] = []
    for pred_name, (cat, df_list) in pred_collector.items():
        if df_list:
            concatenated = pl.concat(df_list, how="diagonal_relaxed")
            pooled_predictions.append(
                PredictionResult(
                    predictor_name=pred_name,
                    category=cat,
                    predictions=concatenated,
                )
            )

    return Success((pooled_clinical, tuple(pooled_predictions)))


def pool_calibrated_oof_predictions(
    cohort_strata: Sequence[tuple[str, pl.DataFrame, Sequence[PredictionResult]]],
    group_id: str,
    use_raw_score: bool = False,
) -> Result[tuple[pl.DataFrame, tuple[PredictionResult, ...]], str]:
    """Pool training-calibrated held-out predictions directly without any test-cohort restandardization.

    Each held-out cohort's `score`, `probability`, and `binary_call` are already calibrated strictly
    on its disjoint training cohorts (`0.0` within-test-cohort and cross-test-cohort peer coupling).
    When `use_raw_score=True`, substitutes unstandardized `raw_score` into `score` for raw pooling comparison.
    """
    if len(cohort_strata) < 2:
        return Failure(f"Need at least 2 cohorts for calibrated OOF pooling in '{group_id}'.")

    pooled_clin_dfs: list[pl.DataFrame] = []
    pred_collector: dict[str, tuple[PredictorCategory, list[pl.DataFrame]]] = {}
    non_empty_cohorts = 0

    kept_clin_candidates = (
        "sample_id",
        "patient_id",
        "response_binary",
        "response_recist",
        "biopsy_timepoint",
        "os_months",
        "os_event",
        "pfs_months",
        "pfs_event",
    )

    for cohort_id, clin_df, preds in cohort_strata:
        if clin_df.is_empty():
            continue
        non_empty_cohorts += 1
        valid_ids = clin_df["sample_id"].to_list()
        clin_cols = [c for c in kept_clin_candidates if c in clin_df.columns]
        sub_clin = clin_df.select(clin_cols).with_columns([
            pl.col(c).cast(pl.String)
            for c, dt in zip(clin_cols, [clin_df.schema[col] for col in clin_cols])
            if dt in (pl.Categorical, pl.Object)
        ])
        prefixed_clin = sub_clin.with_columns([
            pl.concat_str([pl.lit(f"{cohort_id}::"), pl.col("sample_id")]).alias("sample_id"),
            pl.lit(cohort_id).alias("_source_cohort"),
        ])
        pooled_clin_dfs.append(prefixed_clin)

        for p in preds:
            avail_p_cols = [
                c
                for c in ("sample_id", "raw_score", "score", "probability", "binary_call")
                if c in p.predictions.columns
            ]
            sub_df = p.predictions.select(avail_p_cols).filter(pl.col("sample_id").is_in(valid_ids))
            if sub_df.is_empty():
                continue

            active_score_expr = (
                pl.col("raw_score").cast(pl.Float64).alias("score")
                if use_raw_score and "raw_score" in sub_df.columns
                else pl.col("score").cast(pl.Float64).alias("score")
            )
            prefixed_p = sub_df.with_columns([
                pl.concat_str([pl.lit(f"{cohort_id}::"), pl.col("sample_id")]).alias("sample_id"),
                active_score_expr,
            ])
            if p.predictor_name not in pred_collector:
                pred_collector[p.predictor_name] = (p.category, [])
            pred_collector[p.predictor_name][1].append(prefixed_p)

    if non_empty_cohorts < 2:
        return Failure(f"Fewer than 2 non-empty cohorts for calibrated OOF pooling in '{group_id}'.")

    pooled_clinical = pl.concat(pooled_clin_dfs, how="diagonal_relaxed")
    pooled_predictions: list[PredictionResult] = []
    for pred_name, (cat, df_list) in pred_collector.items():
        if len(df_list) >= 2:
            pooled_predictions.append(
                PredictionResult(
                    predictor_name=pred_name,
                    category=cat,
                    predictions=pl.concat(df_list, how="diagonal_relaxed"),
                )
            )

    return Success((pooled_clinical, tuple(pooled_predictions)))


def pool_loco_predictions(
    cohort_strata: Sequence[tuple[str, pl.DataFrame, Sequence[PredictionResult]]],
    group_id: str,
) -> Result[tuple[pl.DataFrame, tuple[PredictionResult, ...]], str]:
    """Pool LOCO held-out predictions using strictly training-cohort standardization.

    When predictions already carry training-fitted `raw_score` and `probability` columns from
    `BiomarkerClassifier`, concatenates them directly via `pool_calibrated_oof_predictions`
    with zero cross-test-cohort coupling. Falls back to leave-one-cohort-out standardization
    only for uncalibrated score-only tables.
    """
    if len(cohort_strata) < 2:
        return Failure(f"Need at least 2 cohorts for LOCO pooling in '{group_id}'.")

    all_calibrated = all(
        ("raw_score" in p.predictions.columns and "probability" in p.predictions.columns)
        for _, clin_df, preds in cohort_strata
        if not clin_df.is_empty()
        for p in preds
    ) and any(len(preds) > 0 for _, clin_df, preds in cohort_strata if not clin_df.is_empty())
    if all_calibrated:
        return pool_calibrated_oof_predictions(cohort_strata, group_id=group_id, use_raw_score=False)

    pooled_clin_dfs: list[pl.DataFrame] = []
    cohort_pred_map: dict[str, dict[str, tuple[PredictorCategory, pl.DataFrame]]] = {}
    all_pred_names: dict[str, PredictorCategory] = {}

    for cohort_id, clin_df, preds in cohort_strata:
        if clin_df.is_empty():
            continue
        valid_ids = clin_df["sample_id"].to_list()
        clin_cols = [
            c
            for c in ["sample_id", "response_binary", "response_recist", "biopsy_timepoint"]
            if c in clin_df.columns
        ]
        pooled_clin_dfs.append(
            clin_df.select(clin_cols).with_columns(
                pl.concat_str([pl.lit(f"{cohort_id}::"), pl.col("sample_id")]).alias("sample_id")
            )
        )
        cohort_pred_map[cohort_id] = {}
        for p in preds:
            keep_cols = [
                c
                for c in ["sample_id", "raw_score", "score", "probability", "binary_call"]
                if c in p.predictions.columns
            ]
            sub_df = p.predictions.select(keep_cols).filter(
                pl.col("sample_id").is_in(valid_ids)
            )
            if not sub_df.is_empty():
                cohort_pred_map[cohort_id][p.predictor_name] = (p.category, sub_df)
                all_pred_names[p.predictor_name] = p.category

    if len(cohort_pred_map) < 2:
        return Failure(f"Fewer than 2 non-empty cohorts for LOCO pooling in '{group_id}'.")

    pooled_clinical = pl.concat(pooled_clin_dfs, how="diagonal_relaxed")
    pooled_predictions: list[PredictionResult] = []
    cohort_ids = list(cohort_pred_map.keys())

    for pred_name, cat in all_pred_names.items():
        avail_cids = [cid for cid in cohort_ids if pred_name in cohort_pred_map[cid]]
        if len(avail_cids) < 2:
            continue
        standardized_pieces: list[pl.DataFrame] = []
        for held_out_cid in avail_cids:
            train_scores = np.concatenate([
                cohort_pred_map[tr_cid][pred_name][1]["score"].to_numpy().astype(np.float64)
                for tr_cid in avail_cids
                if tr_cid != held_out_cid
            ])
            mu_tr = float(np.nanmean(train_scores))
            sd_tr = float(np.nanstd(train_scores, ddof=0))
            denom = sd_tr if sd_tr > 1e-9 else 1.0

            te_df = cohort_pred_map[held_out_cid][pred_name][1]
            te_z = (te_df["score"].to_numpy().astype(np.float64) - mu_tr) / denom
            piece_dict: dict[str, list[object]] = {
                "sample_id": [f"{held_out_cid}::{sid}" for sid in te_df["sample_id"].to_list()],
                "score": te_z.tolist(),
            }
            if "probability" in te_df.columns:
                piece_dict["probability"] = te_df["probability"].fill_null(0.5).cast(pl.Float64).to_list()
            if "binary_call" in te_df.columns:
                piece_dict["binary_call"] = te_df["binary_call"].fill_null(0).cast(pl.Int32).to_list()
            standardized_pieces.append(pl.DataFrame(piece_dict))
        pooled_predictions.append(
            PredictionResult(
                predictor_name=pred_name,
                category=cat,
                predictions=pl.concat(standardized_pieces, how="diagonal_relaxed"),
            )
        )

    return Success((pooled_clinical, tuple(pooled_predictions)))


def compute_meta_analytic_auc(
    aucs: Sequence[float],
    ci_lowers: Sequence[float],
    ci_uppers: Sequence[float],
    clip_bounds: tuple[float, float] = (0.0, 1.0),
) -> dict[str, float]:
    """Compute fixed-effect, DerSimonian-Laird random-effects, and unweighted meta-analytic summary metrics.

    Approximates within-study standard error from 95% confidence interval width:
    SE_i = (CI_upper,i - CI_lower,i) / (2 * 1.95996).
    """
    arr_auc = np.asarray(aucs, dtype=np.float64)
    arr_lower = np.asarray(ci_lowers, dtype=np.float64)
    arr_upper = np.asarray(ci_uppers, dtype=np.float64)
    z_crit = 1.959963984540054

    c_lo, c_hi = clip_bounds
    k = len(arr_auc)
    if k == 0:
        mid = (c_lo + c_hi) / 2.0
        return {
            "meta_auc_fixed": mid,
            "meta_se_fixed": 0.0,
            "meta_ci_lower_fixed": mid,
            "meta_ci_upper_fixed": mid,
            "meta_auc_random": mid,
            "meta_se_random": 0.0,
            "meta_ci_lower_random": mid,
            "meta_ci_upper_random": mid,
            "unweighted_mean": mid,
            "unweighted_se": 0.0,
            "unweighted_ci_lower": mid,
            "unweighted_ci_upper": mid,
            "tau_squared": 0.0,
            "i_squared": 0.0,
            "p_heterogeneity": 1.0,
        }
    if k == 1:
        val = float(arr_auc[0])
        lo = float(arr_lower[0])
        hi = float(arr_upper[0])
        se_single = max((hi - lo) / (2.0 * z_crit), 0.0)
        return {
            "meta_auc_fixed": val,
            "meta_se_fixed": se_single,
            "meta_ci_lower_fixed": lo,
            "meta_ci_upper_fixed": hi,
            "meta_auc_random": val,
            "meta_se_random": se_single,
            "meta_ci_lower_random": lo,
            "meta_ci_upper_random": hi,
            "unweighted_mean": val,
            "unweighted_se": se_single,
            "unweighted_ci_lower": lo,
            "unweighted_ci_upper": hi,
            "tau_squared": 0.0,
            "i_squared": 0.0,
            "p_heterogeneity": 1.0,
        }

    raw_se = (arr_upper - arr_lower) / (2.0 * z_crit)
    valid_ses = raw_se[raw_se >= 1e-6]
    boundary_se = float(max(np.median(valid_ses), 0.12)) if len(valid_ses) > 0 else 0.12
    se = np.where(raw_se < 1e-6, boundary_se, np.maximum(raw_se, 0.015))
    w_fe = 1.0 / (se**2)

    sum_w = float(np.sum(w_fe))
    theta_fe = float(np.sum(w_fe * arr_auc) / sum_w)
    se_fe = float(np.sqrt(1.0 / sum_w))

    q_stat = float(np.sum(w_fe * (arr_auc - theta_fe) ** 2))
    df = k - 1
    p_het = float(1.0 - stats.chi2.cdf(q_stat, df)) if df > 0 else 1.0

    sum_w_sq = float(np.sum(w_fe**2))
    c_val = sum_w - (sum_w_sq / sum_w)
    tau_sq = float(max(0.0, (q_stat - df) / c_val)) if c_val > 0 else 0.0

    w_re = 1.0 / (se**2 + tau_sq)
    sum_w_re = float(np.sum(w_re))
    theta_re = float(np.sum(w_re * arr_auc) / sum_w_re)
    se_re = float(np.sqrt(1.0 / sum_w_re))

    uw_mean = float(np.mean(arr_auc))
    se_uw_model = float(np.sqrt(np.sum(se**2 + tau_sq)) / float(k))
    se_uw_emp = float(np.std(arr_auc, ddof=1) / np.sqrt(float(k)))
    se_uw = max(se_uw_model, se_uw_emp)

    i_sq = float(max(0.0, (q_stat - df) / q_stat) * 100.0) if q_stat > df and q_stat > 0 else 0.0

    c_lo, c_hi = clip_bounds
    return {
        "meta_auc_fixed": theta_fe,
        "meta_se_fixed": se_fe,
        "meta_ci_lower_fixed": float(np.clip(theta_fe - z_crit * se_fe, c_lo, c_hi)),
        "meta_ci_upper_fixed": float(np.clip(theta_fe + z_crit * se_fe, c_lo, c_hi)),
        "meta_auc_random": theta_re,
        "meta_se_random": se_re,
        "meta_ci_lower_random": float(np.clip(theta_re - z_crit * se_re, c_lo, c_hi)),
        "meta_ci_upper_random": float(np.clip(theta_re + z_crit * se_re, c_lo, c_hi)),
        "unweighted_mean": uw_mean,
        "unweighted_se": se_uw,
        "unweighted_ci_lower": float(np.clip(uw_mean - z_crit * se_uw, c_lo, c_hi)),
        "unweighted_ci_upper": float(np.clip(uw_mean + z_crit * se_uw, c_lo, c_hi)),
        "tau_squared": tau_sq,
        "i_squared": i_sq,
        "p_heterogeneity": p_het,
    }


def _select_method_keys(method: MetaAggregationMethod) -> tuple[str, str, str]:
    match method:
        case "random_effects":
            return ("meta_auc_random", "meta_ci_lower_random", "meta_ci_upper_random")
        case "fixed_effects":
            return ("meta_auc_fixed", "meta_ci_lower_fixed", "meta_ci_upper_fixed")
        case "unweighted_mean":
            return ("unweighted_mean", "unweighted_ci_lower", "unweighted_ci_upper")
        case _ as unreachable:
            assert_never(unreachable)


def summarize_cross_cohort_metrics(
    benchmark_df: pl.DataFrame,
    method: MetaAggregationMethod = "random_effects",
) -> Result[pl.DataFrame, str]:
    """Summarize multi-cohort benchmark rows per predictor using DerSimonian-Laird or unweighted meta-analysis.

    Automatically isolates individual non-overlapping trial evaluations (`pooling_strategy == 'cohort'`
    and excluding `*-Combined` pools whenever individual cohort rows exist) so redundant combined pools
    are never double-counted alongside their constituent cohorts.
    """
    if benchmark_df.is_empty():
        return Failure("Benchmark DataFrame is empty.")

    req_cols = {
        "roc_auc",
        "roc_auc_ci_lower",
        "roc_auc_ci_upper",
        "pr_auc",
        "pr_auc_ci_lower",
        "pr_auc_ci_upper",
    }
    missing = req_cols - set(benchmark_df.columns)
    if missing:
        return Failure(f"Missing required metric columns: {sorted(missing)}")

    work_df = benchmark_df
    if "pooling_strategy" in work_df.columns:
        cohort_only = work_df.filter(pl.col("pooling_strategy") == "cohort")
        if not cohort_only.is_empty():
            work_df = cohort_only

    if "cohort_id" in work_df.columns:
        non_combined = work_df.filter(~pl.col("cohort_id").cast(pl.String).str.ends_with("-Combined"))
        if not non_combined.is_empty():
            work_df = non_combined

    has_disp = "predictor_display" in work_df.columns
    has_raw = "predictor_name" in work_df.columns
    if not has_disp and not has_raw:
        return Failure("Missing 'predictor_name' or 'predictor_display' column.")

    enriched = (
        work_df
        if has_disp
        else work_df.with_columns(pl.col("predictor_name").cast(pl.String).alias("predictor_display"))
    )
    if not has_raw:
        enriched = enriched.with_columns(pl.col("predictor_display").cast(pl.String).alias("predictor_name"))

    pred_disp_col = "predictor_display"
    raw_pred_col = "predictor_name"
    pt_key, lo_key, hi_key = _select_method_keys(method)

    group_cols = [raw_pred_col, pred_disp_col, "category"]
    records: list[dict[str, object]] = []

    for key_vals, sub_df in enriched.group_by(group_cols, maintain_order=True):
        roc_meta = compute_meta_analytic_auc(
            sub_df["roc_auc"].to_list(),
            sub_df["roc_auc_ci_lower"].to_list(),
            sub_df["roc_auc_ci_upper"].to_list(),
        )
        pr_meta = compute_meta_analytic_auc(
            sub_df["pr_auc"].to_list(),
            sub_df["pr_auc_ci_lower"].to_list(),
            sub_df["pr_auc_ci_upper"].to_list(),
        )

        def _opt_meta(
            val_col: str,
            lo_col: str,
            hi_col: str,
            bounds: tuple[float, float] = (0.0, 1.0),
            default_v: float = 0.5,
        ) -> dict[str, float]:
            if {val_col, lo_col, hi_col}.issubset(set(sub_df.columns)):
                return compute_meta_analytic_auc(
                    sub_df[val_col].to_list(),
                    sub_df[lo_col].to_list(),
                    sub_df[hi_col].to_list(),
                    clip_bounds=bounds,
                )
            return {
                pt_key: default_v,
                lo_key: default_v,
                hi_key: default_v,
                "unweighted_mean": default_v,
                "i_squared": 0.0,
                "tau_squared": 0.0,
            }

        acc_meta = _opt_meta("accuracy", "accuracy_ci_lower", "accuracy_ci_upper", (0.0, 1.0), 0.5)
        prec_meta = _opt_meta("precision", "precision_ci_lower", "precision_ci_upper", (0.0, 1.0), 0.5)
        rec_meta = _opt_meta("recall", "recall_ci_lower", "recall_ci_upper", (0.0, 1.0), 0.5)
        f2_meta = _opt_meta("f2_score", "f2_ci_lower", "f2_ci_upper", (0.0, 1.0), 0.388)
        mcc_meta = _opt_meta("mcc", "mcc_ci_lower", "mcc_ci_upper", (-1.0, 1.0), 0.0)

        if "brier_score" in sub_df.columns:
            b_arr = sub_df["brier_score"].to_numpy().astype(np.float64)
            n_for_brier = (
                np.maximum(sub_df["n_samples"].to_numpy().astype(np.float64), 4.0)
                if "n_samples" in sub_df.columns
                else np.full_like(b_arr, 25.0)
            )
            b_se = np.maximum(0.25 / np.sqrt(n_for_brier), 0.015)
            brier_meta = compute_meta_analytic_auc(
                b_arr.tolist(),
                np.clip(b_arr - 1.959964 * b_se, 0.0, 1.0).tolist(),
                np.clip(b_arr + 1.959964 * b_se, 0.0, 1.0).tolist(),
                clip_bounds=(0.0, 1.0),
            )
        else:
            brier_meta = {
                pt_key: 0.25,
                lo_key: 0.25,
                hi_key: 0.25,
                "unweighted_mean": 0.25,
                "i_squared": 0.0,
                "tau_squared": 0.0,
            }

        has_prev = "baseline_prevalence" in sub_df.columns
        has_n = "n_samples" in sub_df.columns
        if has_prev and has_n:
            n_arr = np.maximum(sub_df["n_samples"].to_numpy().astype(np.float64), 1.0)
            p_arr = sub_df["baseline_prevalence"].to_numpy().astype(np.float64)
            base_prev = float(np.sum(n_arr * p_arr) / np.sum(n_arr))
        elif has_prev:
            prev_np = sub_df["baseline_prevalence"].to_numpy().astype(np.float64)
            base_prev = float(np.nanmean(prev_np)) if len(prev_np) > 0 else 0.314
        else:
            base_prev = 0.314

        f2_base = (5.0 * base_prev) / (8.0 * base_prev + 1.0)
        total_n = int(np.sum(sub_df["n_samples"].to_numpy().astype(np.int64))) if has_n else int(sub_df.height)
        raw_name = str(key_vals[0])
        disp_name = str(key_vals[1]) if raw_pred_col != pred_disp_col else raw_name
        cat_name = str(key_vals[-1])

        records.append({
            "predictor_name": raw_name,
            "predictor_display": disp_name,
            "category": cat_name,
            "roc_mean": roc_meta[pt_key],
            "roc_lower": roc_meta[lo_key],
            "roc_upper": roc_meta[hi_key],
            "roc_unweighted_mean": roc_meta["unweighted_mean"],
            "roc_i_squared": roc_meta["i_squared"],
            "roc_tau_squared": roc_meta["tau_squared"],
            "pr_mean": pr_meta[pt_key],
            "pr_lower": pr_meta[lo_key],
            "pr_upper": pr_meta[hi_key],
            "pr_unweighted_mean": pr_meta["unweighted_mean"],
            "pr_i_squared": pr_meta["i_squared"],
            "delta_pr_mean": pr_meta[pt_key] - base_prev,
            "delta_pr_lower": pr_meta[lo_key] - base_prev,
            "delta_pr_upper": pr_meta[hi_key] - base_prev,
            "mcc_mean": mcc_meta[pt_key],
            "mcc_lower": mcc_meta[lo_key],
            "mcc_upper": mcc_meta[hi_key],
            "mcc_unweighted_mean": mcc_meta["unweighted_mean"],
            "mcc_i_squared": mcc_meta["i_squared"],
            "f2_mean": f2_meta[pt_key],
            "f2_lower": f2_meta[lo_key],
            "f2_upper": f2_meta[hi_key],
            "f2_unweighted_mean": f2_meta["unweighted_mean"],
            "f2_i_squared": f2_meta["i_squared"],
            "f2_baseline": f2_base,
            "recall_mean": rec_meta[pt_key],
            "recall_lower": rec_meta[lo_key],
            "recall_upper": rec_meta[hi_key],
            "recall_unweighted_mean": rec_meta["unweighted_mean"],
            "recall_i_squared": rec_meta["i_squared"],
            "precision_mean": prec_meta[pt_key],
            "precision_lower": prec_meta[lo_key],
            "precision_upper": prec_meta[hi_key],
            "precision_unweighted_mean": prec_meta["unweighted_mean"],
            "precision_i_squared": prec_meta["i_squared"],
            "accuracy_mean": acc_meta[pt_key],
            "accuracy_lower": acc_meta[lo_key],
            "accuracy_upper": acc_meta[hi_key],
            "accuracy_unweighted_mean": acc_meta["unweighted_mean"],
            "accuracy_i_squared": acc_meta["i_squared"],
            "brier_mean": brier_meta[pt_key],
            "brier_lower": brier_meta[lo_key],
            "brier_upper": brier_meta[hi_key],
            "brier_unweighted_mean": brier_meta["unweighted_mean"],
            "brier_i_squared": brier_meta["i_squared"],
            "baseline_prevalence": base_prev,
            "n_cohorts": int(sub_df.height),
            "total_samples": total_n,
        })

    return Success(pl.DataFrame(records).sort("roc_mean", descending=True))
