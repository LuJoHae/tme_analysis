#!/usr/bin/env python3
"""Step 3: 9-Trial LOCO Logistic Regression & Response Prediction Performance Evaluation.

Evaluates the out-of-cohort predictive capacity of cell state fractions estimated across all
multi-resolution references against pre-treatment standard ICB response across the 9 CRI iAtlas trials.
Enforces strict 9-trial Leave-One-Cohort-Out (LOCO) cross-validation for multivariate AUC
(fitting feature scalers and L2 regularization strictly on the 8 training cohorts with zero test leakage).
Outputs logistic_regression_results_all_resolutions.parquet.
"""

from __future__ import annotations

import argparse
import re
import sys
import warnings
from pathlib import Path
from typing import Final

import numpy as np
import numpy.typing as npt
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.result import Failure, Result, Success
from scipy import stats  # type: ignore[import-untyped]
from sklearn.linear_model import LogisticRegression  # type: ignore[import-untyped]
from sklearn.metrics import roc_auc_score  # type: ignore[import-untyped]
from sklearn.model_selection import GroupKFold  # type: ignore[import-untyped]

REPO_ROOT = Path(__file__).resolve().parents[2]
for p_extra in (
    REPO_ROOT,
    REPO_ROOT / "packages" / "tme_datasets" / "src",
    REPO_ROOT / "packages" / "tme_response" / "src",
):
    if str(p_extra) not in sys.path:
        sys.path.insert(0, str(p_extra))

from tme_datasets import load_dataset
from tme_datasets.preprocessing.metadata import harmonize_obs_metadata
from tme_response.data.filters import filter_baseline_samples


class LogRegConfig(BaseModel):
    """Immutable configuration for 9-trial LOCO logistic regression evaluation."""

    model_config = ConfigDict(frozen=True)

    deconv_dir: Path
    out_dir: Path
    reuse_cache: bool = False


def load_cohort_clinical_response(cohort_name: str) -> Result[pl.DataFrame, str]:
    """Extract baseline Pre_Standard binary clinical response (1 = R, 0 = NR) from tme_datasets."""
    match load_dataset(cohort_name, auto_download=False, normalize_ensembl=False):
        case Failure(tme_err):
            return Failure(f"Failed to load {cohort_name}: {tme_err}")
        case Success(adata):
            pass

    match harmonize_obs_metadata(adata.obs):
        case Failure(err):
            return Failure(f"Failed to harmonize metadata for {cohort_name}: {err}")
        case Success(harm_obs):
            pass

    harm_with_id = harm_obs.with_columns(
        pl.Series("sample_id", [str(x) for x in adata.obs_names])
    ).unique(subset=["sample_id"], maintain_order=True)

    match filter_baseline_samples(harm_with_id):
        case Failure(err):
            return Failure(f"Baseline filtering failed for {cohort_name}: {err}")
        case Success(base_obs):
            valid = (
                base_obs.filter(pl.col("response_binary").is_in([0.0, 1.0]))
                .select([
                    pl.col("sample_id"),
                    pl.col("response_binary").cast(pl.Int32).alias("response"),
                ])
            )
            return Failure(f"No valid baseline response rows in {cohort_name}") if valid.is_empty() else Success(valid)


def _hanley_mcneil_ci(auc_val: float, n_pos: int, n_neg: int) -> tuple[float, float]:
    """Compute analytical Hanley-McNeil 95% confidence bounds for ROC-AUC."""
    if n_pos < 1 or n_neg < 1:
        return (0.5, 0.5)
    a = float(np.clip(auc_val, 0.01, 0.99))
    q1 = a / (2.0 - a)
    q2 = (2.0 * a * a) / (1.0 + a)
    var_auc = (
        a * (1.0 - a)
        + max(n_pos - 1, 0) * (q1 - a * a)
        + max(n_neg - 1, 0) * (q2 - a * a)
    ) / max(float(n_pos * n_neg), 1.0)
    se = float(np.sqrt(max(var_auc, 1e-8)))
    return (
        float(np.clip(a - 1.95996 * se, 0.0, 1.0)),
        float(np.clip(a + 1.95996 * se, 0.0, 1.0)),
    )


def _pointwise_compositional_features(theta_mat: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Map per-sample simplex proportions to sample-centered CLR and arcsin-sqrt coordinates."""
    log2_th = np.log2(np.clip(theta_mat, 0.0, None) + 1e-4)
    clr = log2_th - np.mean(log2_th, axis=1, keepdims=True)
    vst = np.arcsin(np.sqrt(np.clip(theta_mat, 0.0, 1.0)))
    vst_rel = vst - np.mean(vst, axis=1, keepdims=True)
    return np.column_stack([clr, vst_rel])


def _select_ridge_alpha_svd(
    x_tr_std: npt.NDArray[np.float64],
    y_tr: npt.NDArray[np.int32],
    groups: npt.NDArray[np.int32],
) -> float:
    """Fast inner GroupKFold selection of L2 penalty C via SVD class-balanced ridge proxy."""
    alpha_to_c: Final[tuple[tuple[float, float], ...]] = (
        (400.0, 0.005),
        (100.0, 0.02),
        (25.0, 0.08),
        (6.0, 0.25),
    )
    unique_g = np.unique(groups)
    if len(unique_g) < 2:
        return 0.02

    n_splits = min(4, len(unique_g))
    gkf = GroupKFold(n_splits=n_splits)
    oof_scores: dict[float, npt.NDArray[np.float64]] = {
        c_val: np.zeros(len(y_tr), dtype=np.float64) for _, c_val in alpha_to_c
    }

    for idx_in, idx_va in gkf.split(x_tr_std, y_tr, groups):
        x_in = x_tr_std[idx_in]
        y_in = y_tr[idx_in]
        x_va = x_tr_std[idx_va]

        n_pos = max(float(np.sum(y_in == 1)), 1.0)
        n_neg = max(float(np.sum(y_in == 0)), 1.0)
        y_centered = np.where(y_in == 1, 0.5 * len(y_in) / n_pos, -0.5 * len(y_in) / n_neg)

        u_mat, s_vals, vt_mat = np.linalg.svd(x_in, full_matrices=False)
        uty = u_mat.T @ y_centered

        for alpha, c_val in alpha_to_c:
            shrink = s_vals / (s_vals * s_vals + alpha)
            w_vec = vt_mat.T @ (shrink * uty)
            tr_sc = x_in @ w_vec
            va_sc = x_va @ w_vec
            sd_sc = max(float(np.std(tr_sc)), 1e-6)
            oof_scores[c_val][idx_va] = (va_sc - float(np.mean(tr_sc))) / sd_sc

    best_c = 0.02
    best_auc = -1.0
    for _, c_val in alpha_to_c:
        g_aucs = [
            float(roc_auc_score(y_tr[groups == g], oof_scores[c_val][groups == g]))
            for g in unique_g
            if len(np.unique(y_tr[groups == g])) == 2
        ]
        mean_g = float(np.mean(g_aucs)) if g_aucs else 0.5
        if mean_g > best_auc:
            best_auc = mean_g
            best_c = c_val
    return best_c


def compute_loco_multivariate_aucs(
    df_merged: pl.DataFrame,
    cell_states: tuple[str, ...],
    cohorts: tuple[str, ...],
    seed: int = 42,
) -> dict[str, tuple[float, float, float]]:
    """Compute strict 9-trial LOCO out-of-cohort multivariate ROC-AUCs and 95% CIs per stratum."""
    valid_cohorts = [
        ch
        for ch in cohorts
        if df_merged.filter(pl.col("cohort") == ch).height >= 12
        and df_merged.filter((pl.col("cohort") == ch) & (pl.col("response") == 1)).height >= 2
        and df_merged.filter((pl.col("cohort") == ch) & (pl.col("response") == 0)).height >= 2
    ]
    if len(cell_states) <= 1 or len(valid_cohorts) < 2:
        return {}

    cohort_x: dict[str, npt.NDArray[np.float64]] = {}
    cohort_y: dict[str, npt.NDArray[np.int32]] = {}
    cohort_cancer: dict[str, str] = {}

    for ch in valid_cohorts:
        sub = df_merged.filter(pl.col("cohort") == ch)
        theta = sub.select(list(cell_states)).to_numpy().astype(np.float64)
        cohort_x[ch] = _pointwise_compositional_features(theta)
        cohort_y[ch] = sub["response"].to_numpy().astype(np.int32)
        cohort_cancer[ch] = str(sub["cancer_type"][0]) if "cancer_type" in sub.columns and sub.height > 0 else ""

    out_metrics: dict[str, tuple[float, float, float]] = {}
    loco_std_logits: dict[str, npt.NDArray[np.float64]] = {}

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for held_out in valid_cohorts:
            tr_cids = [c for c in valid_cohorts if c != held_out]
            x_tr_raw = np.vstack([cohort_x[c] for c in tr_cids])
            y_tr = np.concatenate([cohort_y[c] for c in tr_cids])
            groups = np.concatenate([
                np.full(len(cohort_y[c]), idx, dtype=np.int32) for idx, c in enumerate(tr_cids)
            ])

            mu_tr = np.mean(x_tr_raw, axis=0, keepdims=True)
            sd_tr = np.maximum(np.std(x_tr_raw, axis=0, keepdims=True), 1e-6)
            x_tr_std = (x_tr_raw - mu_tr) / sd_tr
            x_te_std = (cohort_x[held_out] - mu_tr) / sd_tr

            best_c = _select_ridge_alpha_svd(x_tr_std, y_tr, groups)
            clf = LogisticRegression(
                C=best_c,
                l1_ratio=0.0,
                solver="lbfgs",
                class_weight="balanced",
                max_iter=400,
                random_state=seed,
            )
            clf.fit(x_tr_std, y_tr)
            tr_eta = clf.decision_function(x_tr_std)
            te_eta = clf.decision_function(x_te_std)

            eta_sd = max(float(np.std(tr_eta)), 1e-6)
            te_eta_z = (te_eta - float(np.mean(tr_eta))) / eta_sd
            loco_std_logits[held_out] = te_eta_z

            y_te = cohort_y[held_out]
            n_pos = int(np.sum(y_te == 1))
            n_neg = int(np.sum(y_te == 0))
            auc_c = float(roc_auc_score(y_te, te_eta_z))
            ci_lo, ci_hi = _hanley_mcneil_ci(auc_c, n_pos, n_neg)
            out_metrics[f"Cohort_{held_out}"] = (auc_c, ci_lo, ci_hi)

    # Out-of-fold LOCO pooled strata (using strictly training-fold standardized logits)
    mel_cids = [c for c in valid_cohorts if "melanoma" in cohort_cancer[c].lower()]
    if len(mel_cids) >= 2:
        y_mel = np.concatenate([cohort_y[c] for c in mel_cids])
        s_mel = np.concatenate([loco_std_logits[c] for c in mel_cids])
        if len(np.unique(y_mel)) == 2:
            auc_m = float(roc_auc_score(y_mel, s_mel))
            lo_m, hi_m = _hanley_mcneil_ci(auc_m, int(np.sum(y_mel == 1)), int(np.sum(y_mel == 0)))
            out_metrics["Melanoma"] = (auc_m, lo_m, hi_m)

    y_pan = np.concatenate([cohort_y[c] for c in valid_cohorts])
    s_pan = np.concatenate([loco_std_logits[c] for c in valid_cohorts])
    if len(np.unique(y_pan)) == 2:
        auc_p = float(roc_auc_score(y_pan, s_pan))
        lo_p, hi_p = _hanley_mcneil_ci(auc_p, int(np.sum(y_pan == 1)), int(np.sum(y_pan == 0)))
        out_metrics["Pan-Cancer"] = (auc_p, lo_p, hi_p)

    return out_metrics


def fit_univariate_logistic(x_raw: npt.NDArray[np.float64], y: npt.NDArray[np.int32]) -> dict[str, float]:
    """Fit univariate logistic regression with Wald test statistics and AUC."""
    n = len(y)
    n_r = int(np.sum(y == 1))
    n_nr = int(np.sum(y == 0))

    if n_r == 0 or n_nr == 0 or np.all(x_raw == x_raw[0]):
        return {
            "beta": 0.0,
            "se": np.nan,
            "or": 1.0,
            "or_ci_lower": 1.0,
            "or_ci_upper": 1.0,
            "p_value": 1.0,
            "auc": 0.5,
            "n_total": float(n),
            "n_responders": float(n_r),
            "n_non_responders": float(n_nr),
        }

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            clf = LogisticRegression(C=1e6, solver="lbfgs", max_iter=400)
            clf.fit(x_raw.reshape(-1, 1), y)
        beta = float(clf.coef_[0, 0])
        p_hat = np.clip(clf.predict_proba(x_raw.reshape(-1, 1))[:, 1], 1e-6, 1.0 - 1e-6)

        w_diag = p_hat * (1.0 - p_hat)
        x_design = np.column_stack([np.ones_like(x_raw), x_raw])
        fisher_info = x_design.T @ (w_diag[:, np.newaxis] * x_design)
        cov_mat = np.linalg.pinv(fisher_info)
        se_beta = float(np.sqrt(max(cov_mat[1, 1], 1e-12)))

        wald_stat = (beta / se_beta) ** 2
        p_val = float(1.0 - stats.chi2.cdf(wald_stat, df=1))

        or_val = float(np.exp(np.clip(beta, -15, 15)))
        or_ci_lower = float(np.exp(np.clip(beta - 1.96 * se_beta, -15, 15)))
        or_ci_upper = float(np.exp(np.clip(beta + 1.96 * se_beta, -15, 15)))
        auc = float(roc_auc_score(y, x_raw))
    except Exception:
        u_stat, p_val = stats.mannwhitneyu(x_raw[y == 1], x_raw[y == 0], alternative="two-sided")
        auc = float(u_stat / (n_r * n_nr))
        beta = 0.0
        se_beta = np.nan
        or_val = 1.0
        or_ci_lower = 1.0
        or_ci_upper = 1.0

    return {
        "beta": beta,
        "se": se_beta,
        "or": or_val,
        "or_ci_lower": or_ci_lower,
        "or_ci_upper": or_ci_upper,
        "p_value": p_val,
        "auc": auc,
        "n_total": float(n),
        "n_responders": float(n_r),
        "n_non_responders": float(n_nr),
    }


def compute_fdr(p_values: list[float]) -> list[float]:
    """Benjamini-Hochberg FDR adjustment."""
    m = len(p_values)
    if m == 0:
        return []
    p_arr = np.asarray(p_values)
    sorted_idx = np.argsort(p_arr)
    sorted_p = p_arr[sorted_idx]
    fdr_sorted = np.zeros(m)
    for i in range(m):
        fdr_sorted[i] = sorted_p[i] * m / (i + 1)
    for i in range(m - 2, -1, -1):
        fdr_sorted[i] = min(fdr_sorted[i], fdr_sorted[i + 1])
    fdr_sorted = np.clip(fdr_sorted, 0.0, 1.0)
    orig_fdr = np.zeros(m)
    orig_fdr[sorted_idx] = fdr_sorted
    return orig_fdr.tolist()


def get_reference_category(name: str) -> str:
    """Categorizes reference strategies cleanly."""
    lower = name.lower()
    if "_sub" in lower or "subsample" in lower or "%" in lower:
        return "Cell-Subsample"
    if lower.startswith("random"):
        return "Random-Combined"
    if any(k in lower for k in ("duo", "trio", "quad", "quartet", "combined", "atlas")):
        return "Criteria-Combined"
    return "Single Dataset"


def run_logistic_regression(config: LogRegConfig) -> Result[Path, str]:
    """Discovers all deconvolution parquets and runs univariate + 9-trial LOCO multivariate regressions."""
    config.out_dir.mkdir(parents=True, exist_ok=True)

    frac_files = sorted(config.deconv_dir.glob("deconv_fractions_*.parquet"))
    if not frac_files:
        return Failure(f"No deconv_fractions_*.parquet files found in {config.deconv_dir}")

    sample_df = pl.read_parquet(frac_files[0])
    cohorts = tuple(sorted(sample_df["cohort"].unique().to_list()))
    print(f"Loading baseline Pre_Standard clinical response for {len(cohorts)} cohorts...")

    clin_dfs: list[pl.DataFrame] = []
    for ch in cohorts:
        match load_cohort_clinical_response(ch):
            case Success(c_df):
                clin_dfs.append(c_df)
                n_r = int(c_df["response"].sum() or 0)
                print(f"  Loaded {ch}: {len(c_df)} Pre_Standard samples ({n_r} R / {len(c_df) - n_r} NR)")
            case Failure(err):
                print(f"  Warning: {err}")

    if not clin_dfs:
        return Failure("No clinical response data could be loaded.")

    df_clin_pl = pl.concat(clin_dfs, how="vertical")
    all_results: list[pl.DataFrame] = []
    print(f"\nRunning 9-trial LOCO logistic regression across {len(frac_files)} deconvolution configurations...")

    for idx_f, ff in enumerate(frac_files):
        m = re.match(r"^deconv_fractions_(.+)_res([0-9\.]+)\.parquet$", ff.name)
        if not m:
            continue
        ref_id, res_str = m.group(1), m.group(2)
        res_val = float(res_str)

        out_single = config.out_dir / f"logistic_regression_results_{ref_id}_res{res_str}.parquet"
        if config.reuse_cache and out_single.exists() and out_single.stat().st_size > 500:
            all_results.append(pl.read_parquet(out_single))
            continue

        df_fracs = pl.read_parquet(ff)
        metadata_cols = {"sample_id", "cohort", "cancer_type"}
        cell_states = tuple(c for c in df_fracs.columns if c not in metadata_cols)
        df_merged = df_fracs.join(df_clin_pl, on="sample_id", how="inner")

        loco_auc_map = compute_loco_multivariate_aucs(df_merged, cell_states, cohorts)

        strata: list[tuple[str, pl.DataFrame]] = [
            ("Melanoma", df_merged.filter(pl.col("cancer_type") == "Melanoma")),
            ("Pan-Cancer", df_merged),
        ]
        for ch in cohorts:
            sub = df_merged.filter(pl.col("cohort") == ch)
            if sub.height >= 12 and sub.filter(pl.col("response") == 1).height >= 2:
                strata.append((f"Cohort_{ch}", sub))

        records: list[dict[str, object]] = []

        for stratum_name, stratum_df in strata:
            if stratum_df.height < 8:
                continue

            y_arr = stratum_df["response"].to_numpy().astype(np.int32)
            stratum_pvals: list[float] = []
            stratum_temp_records: list[dict[str, object]] = []
            multi_auc, multi_lo, multi_hi = loco_auc_map.get(stratum_name, (0.5, 0.5, 0.5))

            for cs in cell_states:
                x_arr = stratum_df[cs].to_numpy().astype(np.float64)
                fit_res = fit_univariate_logistic(x_arr, y_arr)

                rec: dict[str, object] = {
                    "reference_type": ref_id,
                    "reference_category": get_reference_category(ref_id),
                    "resolution": res_val,
                    "stratum": stratum_name,
                    "cell_state": cs,
                    "multivariate_auc": multi_auc,
                    "multivariate_auc_ci_lower": multi_lo,
                    "multivariate_auc_ci_upper": multi_hi,
                    **fit_res,
                }
                stratum_temp_records.append(rec)
                stratum_pvals.append(fit_res["p_value"])

            fdrs = compute_fdr(stratum_pvals)
            for rec, fdr in zip(stratum_temp_records, fdrs):
                rec["fdr"] = fdr
                rec["log10_pval"] = float(-np.log10(max(float(rec["p_value"]), 1e-12)))  # type: ignore[arg-type]
                rec["significant_fdr01"] = bool(fdr < 0.1)
                records.append(rec)

        if records:
            df_res = pl.DataFrame(records)
            df_res.write_parquet(out_single)
            all_results.append(df_res)

        if (idx_f + 1) % 50 == 0:
            print(f"  Completed {idx_f + 1}/{len(frac_files)} configurations...")

    if not all_results:
        return Failure("No logistic regression results could be computed.")

    df_master = pl.concat(all_results, how="vertical")
    out_master = config.out_dir / "logistic_regression_results_all_resolutions.parquet"
    df_master.write_parquet(out_master)
    print(f"\nSaved master 9-trial LOCO logistic regression results ({df_master.height} rows) -> {out_master}")

    return Success(out_master)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Step 3: Fit univariate and 9-trial LOCO multivariate logistic regression predicting ICB response."
    )
    parser.add_argument(
        "--deconv-dir",
        type=str,
        default="output/sc9_milo_deconv_validation/02_deconvolution",
        help="Directory containing deconv_fractions_*.parquet files",
    )
    parser.add_argument(
        "--out-dir",
        type=str,
        default="output/sc9_milo_deconv_validation/03_logistic_regression",
        help="Directory to save logistic regression results",
    )
    parser.add_argument(
        "--reuse-cache",
        action="store_true",
        help="Reuse existing per-reference parquet caches if present",
    )
    args = parser.parse_args()

    config = LogRegConfig(
        deconv_dir=Path(args.deconv_dir),
        out_dir=Path(args.out_dir),
        reuse_cache=args.reuse_cache,
    )

    match run_logistic_regression(config):
        case Success(p):
            print(f"Logistic regression succeeded: {p}")
            sys.exit(0)
        case Failure(err):
            print(f"Logistic regression failed: {err}", file=sys.stderr)
            sys.exit(1)


if __name__ == "__main__":
    main()
