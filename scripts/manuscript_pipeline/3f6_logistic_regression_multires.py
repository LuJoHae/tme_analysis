#!/usr/bin/env python3
"""
Step 3: Logistic Regression of Inferred Cell State Fractions vs. Immunotherapy Response.
Computes univariate logistic regression effect sizes, Odds Ratios (95% CI), p-values, FDR, and ROC AUC.
Evaluates melanoma cohorts (matching tissue) and pan-cancer cohorts.
Outputs logistic_regression_results.parquet and sample_fractions_with_response.parquet.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Final

import numpy as np
import pandas as pd
import polars as pl
from pydantic import BaseModel, ConfigDict
from returns.maybe import Nothing, Some
from returns.result import Failure, Result, Success
from scipy import stats  # type: ignore
from sklearn.linear_model import LogisticRegression  # type: ignore
from sklearn.metrics import roc_auc_score  # type: ignore
from sklearn.model_selection import GroupKFold  # type: ignore

# Local repo packages
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.append(str(Path(__file__).resolve().parent.parent.parent / "packages"))
from scripts.manuscript_pipeline._helpers.paths import (  # noqa: E402
    discover_upstream_glob,
    resolve_upstream_artifact,
)
from tme_datasets import load_dataset  # noqa: E402


RESPONSE_VALUE_MAP: Final[dict[str, int]] = {
    "complete response": 1,
    "partial response": 1,
    "cr": 1,
    "pr": 1,
    "r": 1,
    "responder": 1,
    "stable disease": 0,
    "progressive disease": 0,
    "sd": 0,
    "pd": 0,
    "nr": 0,
    "non-responder": 0,
    "nonresponder": 0,
}

RESPONSE_COL_CANDIDATES: Final[tuple[str, ...]] = (
    "response",
    "best_response",
    "recist",
    "clinical_response",
    "overall_response",
)


class LogRegConfig(BaseModel):
    model_config = ConfigDict(frozen=True)
    fractions_path: Path
    lair_dir: Path | None = None
    out_dir: Path
    output_name: str = "logistic_regression_results.parquet"
    benchmark_mode: bool = False


def load_cohort_clinical_response(
    cohort_name: str,
    lair_dir: Path | None = None,
) -> Result[pd.DataFrame, str]:
    """Extract binary clinical response (1 = R, 0 = NR) from tme_datasets H5AD metadata."""
    match load_dataset(cohort_name, auto_download=False):
        case Success(adata):
            try:
                obs = adata.obs.copy()
                obs.index = obs.index.astype(str)
                obs = obs[~obs.index.duplicated(keep="first")]
                if "response_binary" in obs.columns:
                    raw_bin = pd.to_numeric(obs["response_binary"], errors="coerce")
                    valid = raw_bin[raw_bin.isin([0.0, 1.0])].astype(int)
                    return Success(pd.DataFrame({"response": valid}))

                resp_col = next(
                    (c for c in obs.columns if c.strip().lower() in RESPONSE_COL_CANDIDATES),
                    None,
                )
                if resp_col is None:
                    return Failure(f"No response column recognized in {cohort_name}")
                clean_resp = obs[resp_col].astype(str).str.strip().str.lower().map(RESPONSE_VALUE_MAP)
                df_valid = pd.DataFrame({"response": clean_resp}).dropna()
                df_valid["response"] = df_valid["response"].astype(int)
                return Success(df_valid)
            except Exception as exc:
                return Failure(f"Failed to parse H5AD clinical response for {cohort_name}: {exc}")
        case Failure(tme_err):
            _ = lair_dir
            return Failure(f"Failed to load {cohort_name} via tme_datasets.load_dataset(): {tme_err}")


def fit_univariate_logistic(
    x_raw: np.ndarray,
    y: np.ndarray,
) -> dict[str, float]:
    """Fit univariate logistic regression and calculate Wald stats, OR, CI, and AUC."""
    n = len(y)
    n_r = int(np.sum(y == 1))
    n_nr = int(np.sum(y == 0))

    if n_r == 0 or n_nr == 0:
        return {
            "beta": 0.0,
            "se": np.nan,
            "or": 1.0,
            "or_ci_lower": 1.0,
            "or_ci_upper": 1.0,
            "p_value": 1.0,
            "beta_z": 0.0,
            "or_z": 1.0,
            "or_z_lower": 1.0,
            "or_z_upper": 1.0,
            "auc": 0.5,
            "n_total": float(n),
            "n_responders": float(n_r),
            "n_non_responders": float(n_nr),
        }

    # Standardize x for standardized effect size
    std_x = np.std(x_raw)
    x_z = (x_raw - np.mean(x_raw)) / (std_x if std_x > 0 else 1.0)

    # Scikit-learn LogisticRegression with no penalty for exact MLE
    try:
        clf = LogisticRegression(penalty=None, solver="lbfgs", max_iter=500)
        clf.fit(x_raw.reshape(-1, 1), y)
        beta = float(clf.coef_[0, 0])
        p_hat = clf.predict_proba(x_raw.reshape(-1, 1))[:, 1]
        p_hat = np.clip(p_hat, 1e-6, 1.0 - 1e-6)

        # Variance-covariance matrix of beta: inv(X^T W X)
        W = p_hat * (1.0 - p_hat)
        X_design = np.column_stack([np.ones_like(x_raw), x_raw])
        fisher_info = X_design.T @ (W[:, np.newaxis] * X_design)
        cov_mat = np.linalg.pinv(fisher_info)
        se_beta = float(np.sqrt(max(cov_mat[1, 1], 1e-12)))

        wald_stat = (beta / se_beta) ** 2
        p_val = float(1.0 - stats.chi2.cdf(wald_stat, df=1))

        # Standardized fit
        clf_z = LogisticRegression(penalty=None, solver="lbfgs", max_iter=500)
        clf_z.fit(x_z.reshape(-1, 1), y)
        beta_z = float(clf_z.coef_[0, 0])
        p_hat_z = np.clip(clf_z.predict_proba(x_z.reshape(-1, 1))[:, 1], 1e-6, 1.0 - 1e-6)
        W_z = p_hat_z * (1.0 - p_hat_z)
        X_design_z = np.column_stack([np.ones_like(x_z), x_z])
        cov_mat_z = np.linalg.pinv(X_design_z.T @ (W_z[:, np.newaxis] * X_design_z))
        se_beta_z = float(np.sqrt(max(cov_mat_z[1, 1], 1e-12)))

        or_val = float(np.exp(np.clip(beta, -15, 15)))
        or_ci_lower = float(np.exp(np.clip(beta - 1.96 * se_beta, -15, 15)))
        or_ci_upper = float(np.exp(np.clip(beta + 1.96 * se_beta, -15, 15)))

        or_z = float(np.exp(np.clip(beta_z, -15, 15)))
        or_z_lower = float(np.exp(np.clip(beta_z - 1.96 * se_beta_z, -15, 15)))
        or_z_upper = float(np.exp(np.clip(beta_z + 1.96 * se_beta_z, -15, 15)))

        auc = float(roc_auc_score(y, x_raw))
    except Exception:
        # Robust fallback using Mann-Whitney U test and simple rank stats
        u_stat, p_val = stats.mannwhitneyu(x_raw[y == 1], x_raw[y == 0], alternative="two-sided")
        auc = float(u_stat / (n_r * n_nr))
        beta = 0.0
        se_beta = np.nan
        or_val = 1.0
        or_ci_lower = 1.0
        or_ci_upper = 1.0
        beta_z = 0.0
        or_z = 1.0
        or_z_lower = 1.0
        or_z_upper = 1.0

    return {
        "beta": beta,
        "se": se_beta,
        "or": or_val,
        "or_ci_lower": or_ci_lower,
        "or_ci_upper": or_ci_upper,
        "p_value": p_val,
        "beta_z": beta_z,
        "or_z": or_z,
        "or_z_lower": or_z_lower,
        "or_z_upper": or_z_upper,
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
        rank = i + 1
        fdr_sorted[i] = sorted_p[i] * m / rank
    # Monotonicity enforcement from back
    for i in range(m - 2, -1, -1):
        fdr_sorted[i] = min(fdr_sorted[i], fdr_sorted[i + 1])
    fdr_sorted = np.clip(fdr_sorted, 0.0, 1.0)
    orig_fdr = np.zeros(m)
    orig_fdr[sorted_idx] = fdr_sorted
    return orig_fdr.tolist()


def get_reference_category(name: str) -> str:
    if name.startswith("Random"):
        return "Random-Combined"
    elif any(k in name for k in ("Duo", "Trio", "Contrast", "Combined", "Atlas", "Mega")):
        return "Criteria-Combined"
    else:
        return "Single Dataset"


def analyze_single_fractions_matrix(
    df_fracs: pl.DataFrame,
    df_clin_pl: pl.DataFrame,
    ref_type: str,
    resolution: float,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Fit univariate and multivariate models on a single deconvolution fractions table."""
    metadata_cols = {"sample_id", "cohort", "cancer_type"}
    cell_states = tuple(c for c in df_fracs.columns if c not in metadata_cols)
    cohorts = tuple(sorted(df_fracs["cohort"].unique().to_list()))

    df_merged = df_fracs.join(df_clin_pl, on="sample_id", how="inner")

    # Compute out-of-cohort LOCO multivariate AUCs across valid cohorts (eliminating in-sample training overfitting)
    valid_cohorts = [
        ch
        for ch in cohorts
        if df_merged.filter(pl.col("cohort") == ch).height >= 12
        and df_merged.filter((pl.col("cohort") == ch) & (pl.col("response") == 1)).height >= 2
        and df_merged.filter((pl.col("cohort") == ch) & (pl.col("response") == 0)).height >= 2
    ]
    loco_auc_map: dict[str, float] = {}
    if len(cell_states) > 1 and len(valid_cohorts) >= 2:
        coh_x: dict[str, np.ndarray] = {}
        coh_y: dict[str, np.ndarray] = {}
        coh_cancer: dict[str, str] = {}
        for ch in valid_cohorts:
            sub_c = df_merged.filter(pl.col("cohort") == ch)
            th_c = sub_c.select(list(cell_states)).to_numpy().astype(np.float64)
            l2_th = np.log2(np.clip(th_c, 0.0, None) + 1e-4)
            clr_c = l2_th - np.mean(l2_th, axis=1, keepdims=True)
            vst_c = np.arcsin(np.sqrt(np.clip(th_c, 0.0, 1.0)))
            vst_c = vst_c - np.mean(vst_c, axis=1, keepdims=True)
            coh_x[ch] = np.column_stack([clr_c, vst_c])
            coh_y[ch] = sub_c["response"].to_numpy().astype(int)
            coh_cancer[ch] = str(sub_c["cancer_type"][0]) if "cancer_type" in sub_c.columns else ""

        loco_etas: dict[str, np.ndarray] = {}
        for held_c in valid_cohorts:
            tr_cids = [c for c in valid_cohorts if c != held_c]
            x_tr = np.vstack([coh_x[c] for c in tr_cids])
            y_tr = np.concatenate([coh_y[c] for c in tr_cids])
            mu_tr = np.mean(x_tr, axis=0, keepdims=True)
            sd_tr = np.maximum(np.std(x_tr, axis=0, keepdims=True), 1e-6)
            x_tr_s = (x_tr - mu_tr) / sd_tr
            x_te_s = (coh_x[held_c] - mu_tr) / sd_tr
            try:
                clf_m = LogisticRegression(C=0.02, solver="lbfgs", class_weight="balanced", max_iter=400, random_state=42)
                clf_m.fit(x_tr_s, y_tr)
                eta_tr = clf_m.decision_function(x_tr_s)
                eta_te = (clf_m.decision_function(x_te_s) - float(np.mean(eta_tr))) / max(float(np.std(eta_tr)), 1e-6)
                loco_etas[held_c] = eta_te
                loco_auc_map[f"Cohort_{held_c}"] = float(roc_auc_score(coh_y[held_c], eta_te))
            except Exception:
                loco_etas[held_c] = np.zeros(len(coh_y[held_c]), dtype=np.float64)
                loco_auc_map[f"Cohort_{held_c}"] = 0.5

        mel_cids = [c for c in valid_cohorts if "melanoma" in coh_cancer[c].lower()]
        if len(mel_cids) >= 2:
            y_m = np.concatenate([coh_y[c] for c in mel_cids])
            e_m = np.concatenate([loco_etas[c] for c in mel_cids])
            if len(np.unique(y_m)) == 2:
                loco_auc_map["Melanoma"] = float(roc_auc_score(y_m, e_m))
        y_p = np.concatenate([coh_y[c] for c in valid_cohorts])
        e_p = np.concatenate([loco_etas[c] for c in valid_cohorts])
        if len(np.unique(y_p)) == 2:
            loco_auc_map["Pan-Cancer"] = float(roc_auc_score(y_p, e_p))

    strata: list[tuple[str, pl.DataFrame]] = [
        ("Melanoma", df_merged.filter(pl.col("cancer_type") == "Melanoma")),
        ("Pan-Cancer", df_merged),
    ]
    for ch in cohorts:
        sub = df_merged.filter(pl.col("cohort") == ch)
        if sub.height >= 15 and sub.filter(pl.col("response") == 1).height >= 3:
            strata.append((f"Cohort_{ch}", sub))

    results_records: list[dict[str, object]] = []

    for stratum_name, stratum_df in strata:
        if stratum_df.height < 10:
            continue

        y_arr = stratum_df["response"].to_numpy().astype(int)
        stratum_pvals: list[float] = []
        stratum_temp_records: list[dict[str, object]] = []
        multi_auc = loco_auc_map.get(stratum_name, 0.5)

        for cs in cell_states:
            x_arr = stratum_df[cs].to_numpy().astype(np.float64)
            fit_res = fit_univariate_logistic(x_arr, y_arr)

            rec: dict[str, object] = {
                "reference_type": ref_type,
                "reference_category": get_reference_category(ref_type),
                "resolution": float(resolution),
                "stratum": stratum_name,
                "cell_state": cs,
                "multivariate_auc": multi_auc,
                **fit_res,
            }
            stratum_temp_records.append(rec)
            stratum_pvals.append(fit_res["p_value"])

        # Compute Benjamini-Hochberg FDR within this stratum
        fdrs = compute_fdr(stratum_pvals)
        for rec, fdr in zip(stratum_temp_records, fdrs):
            rec["fdr"] = fdr
            rec["log10_pval"] = float(-np.log10(max(rec["p_value"], 1e-12)))  # type: ignore
            rec["significant_fdr01"] = bool(fdr < 0.1)
            results_records.append(rec)

    return df_merged, pl.DataFrame(results_records)


def run_logistic_regression_pipeline(config: LogRegConfig) -> Result[Path, str]:
    """Run logistic regression across single or all benchmark fraction matrices."""
    config.out_dir.mkdir(parents=True, exist_ok=True)

    # Identify cohorts from fractions
    sample_file = config.fractions_path if config.fractions_path.exists() else None
    if sample_file is None:
        sample_file = config.out_dir / "deconv_fractions.parquet"
        if not sample_file.exists():
            sample_candidates = list(config.out_dir.glob("deconv_fractions_*.parquet"))
            if not sample_candidates:
                sample_candidates = list(config.fractions_path.parent.glob("deconv_fractions_*.parquet"))
            if sample_candidates:
                sample_file = sample_candidates[0]

    if sample_file is None or not sample_file.exists():
        return Failure(f"No deconvolution fractions files found in {config.out_dir}")

    df_sample = pl.read_parquet(sample_file)
    cohorts = tuple(sorted(df_sample["cohort"].unique().to_list()))

    clin_records: list[dict[str, object]] = []
    for cohort in cohorts:
        clin_res = load_cohort_clinical_response(cohort, config.lair_dir)
        match clin_res:
            case Failure(err):
                print(f"Warning: {cohort} clinical response missing: {err}")
            case Success(df_clin):
                for sid, row in df_clin.iterrows():
                    clin_records.append({"sample_id": str(sid), "response": int(row["response"])})

    if not clin_records:
        return Failure("No clinical response records could be loaded from cBioPortal.")

    df_clin_pl = pl.DataFrame(clin_records)
    print(f"Loaded clinical response for {df_clin_pl.height} unique patient samples.")

    if config.benchmark_mode:
        print("\n=== RUNNING MULTI-RESOLUTION LOGISTIC REGRESSION BENCHMARK ===")
        targets: list[tuple[str, str, float, Path, str]] = []
        name_map: dict[str, str] = {
            "sf": "Sade-Feldman",
            "comb": "Combined-Atlas",
            "jerby": "Jerby-Arnon",
            "maynard": "Maynard-NSCLC",
            "ma": "Ma-Liver",
            "yost": "Yost-BCC",
            "atlas": "PanCancer-Atlas",
            "combo_melanoma": "Melanoma-Duo",
            "combo_plat_ss2": "Platform-SS2-Duo",
            "combo_plat_10x": "Platform-10x-Duo",
            "combo_cross_tissue": "Cross-Tissue-Contrast",
            "combo_tri_ici": "ICI-Trio",
            "random_pair1": "Random-Pair-1",
            "random_pair2": "Random-Pair-2",
            "random_triplet1": "Random-Triplet-1",
            "random_triplet2": "Random-Triplet-2",
        }

        explicit_frac_dirs = (config.out_dir, config.fractions_path.parent)
        fallback_frac_dirs = (
            Path("output/output/sade_feldman_deconv_validation"),
            Path("output/sade_feldman_deconv_validation"),
        )

        # 1. Standard Sade-Feldman & Integrated Multi-Atlas
        for res in (0.5, 1.0, 1.5, 2.0):
            match resolve_upstream_artifact(
                f"deconv_fractions_sf_res{res}.parquet",
                ("3f5_deconvolute_iatlas_multires",),
                explicit_dirs=explicit_frac_dirs,
                fallback_dirs=fallback_frac_dirs,
            ):
                case Some(sf_file):
                    targets.append(("sf_res" + str(res), "Sade-Feldman", res, sf_file, f"logistic_results_sf_res{res}.parquet"))
                case Nothing:
                    pass
            match resolve_upstream_artifact(
                f"deconv_fractions_comb_res{res}.parquet",
                ("3f5_deconvolute_iatlas_multires",),
                explicit_dirs=explicit_frac_dirs,
                fallback_dirs=fallback_frac_dirs,
            ):
                case Some(comb_file):
                    targets.append(("comb_res" + str(res), "Combined-Atlas", res, comb_file, f"logistic_results_comb_res{res}.parquet"))
                case Nothing:
                    pass

        # 2. Any additional dataset fractions: deconv_fractions_{dataset_id}_res{res}.parquet
        for frac_file in discover_upstream_glob(
            "deconv_fractions_*_res*.parquet",
            ("3f5_deconvolute_iatlas_multires",),
            explicit_dirs=explicit_frac_dirs,
            fallback_dirs=fallback_frac_dirs,
        ):
            fname = frac_file.name
            m = re.match(r"deconv_fractions_([a-zA-Z0-9_\.-]+)_res([0-9\.]+)\.parquet", fname)
            if m:
                d_id, r_str = m.group(1), m.group(2)
                res_val = float(r_str)
                d_name = name_map.get(d_id, d_id.replace("_", "-").title())
                tag = f"{d_id}_res{r_str}"
                out_name = f"logistic_results_{d_id}_res{r_str}.parquet"
                if not any(t[0] == tag for t in targets):
                    targets.append((tag, d_name, res_val, frac_file, out_name))

        if not targets:
            if config.fractions_path.exists():
                targets.append(("primary", "Sade-Feldman", 0.5, config.fractions_path, "logistic_regression_results.parquet"))
            else:
                return Failure("No fraction parquets found for benchmarking.")

        print(f"Discovered {len(targets)} fraction configurations for logistic regression benchmarking.")
        all_results_dfs: list[pl.DataFrame] = []
        last_out: Path = config.out_dir / "logistic_regression_results.parquet"

        for tag, ref_type, res, frac_path, out_name in targets:
            out_p = config.out_dir / out_name
            if out_p.exists() and out_p.stat().st_size > 1000:
                print(f"[{tag}] Logistic results already exist at {out_p.name} (cached).")
                df_res = pl.read_parquet(out_p)
                all_results_dfs.append(df_res)
                last_out = out_p
                continue

            print(f"--- Fitting logistic models for {ref_type} (res={res}) ---")
            df_fracs = pl.read_parquet(frac_path)
            df_merged, df_res = analyze_single_fractions_matrix(df_fracs, df_clin_pl, ref_type, res)

            df_res.write_parquet(out_p)
            all_results_dfs.append(df_res)
            last_out = out_p

            if tag == "sf_res0.5":
                df_merged.write_parquet(config.out_dir / "sample_fractions_with_response.parquet")
                df_res.write_parquet(config.out_dir / "logistic_regression_results.parquet")
                print("Saved default logistic_regression_results.parquet (from sf_res0.5).")

        df_all_results = pl.concat(all_results_dfs, how="diagonal")
        out_all_res = config.out_dir / "logistic_regression_results_all_resolutions.parquet"
        df_all_results.write_parquet(out_all_res)
        print(f"\nSaved combined multi-resolution logistic results ({df_all_results.height} rows) to: {out_all_res}")
        return Success(last_out)

    else:
        # Single execution
        if not config.fractions_path.exists():
            return Failure(f"Fractions file not found: {config.fractions_path}")

        df_fracs = pl.read_parquet(config.fractions_path)
        df_merged, df_results = analyze_single_fractions_matrix(
            df_fracs, df_clin_pl, "Sade-Feldman", 0.5
        )

        out_merged = config.out_dir / "sample_fractions_with_response.parquet"
        df_merged.write_parquet(out_merged)

        out_results = config.out_dir / config.output_name
        df_results.write_parquet(out_results)
        print(f"\nCompleted logistic regression analysis. Saved to: {out_results}")
        return Success(out_results)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Step 3: Univariate logistic regression of cell state fractions vs immunotherapy response."
    )
    parser.add_argument(
        "--fractions",
        type=str,
        default="output/manuscript_pipeline/3f5_deconvolute_iatlas_multires/deconv_fractions.parquet",
        help="Path to deconv_fractions.parquet from Step 3f5",
    )
    parser.add_argument(
        "--lair-dir",
        type=str,
        default="",
        help="Unused deprecated CLI flag retained for backward compatibility",
    )
    parser.add_argument(
        "--out-dir",
        type=str,
        default="output/manuscript_pipeline/3f6_logistic_regression_multires",
        help="Directory to save output parquets",
    )
    parser.add_argument(
        "--output-name",
        type=str,
        default="logistic_regression_results.parquet",
        help="Filename for single output results parquet",
    )
    parser.add_argument(
        "--benchmark-mode",
        action="store_true",
        help="Execute logistic regression across all 8 multi-resolution fractions matrices",
    )
    args = parser.parse_args()

    config = LogRegConfig(
        fractions_path=Path(args.fractions),
        lair_dir=Path(args.lair_dir) if args.lair_dir else None,
        out_dir=Path(args.out_dir),
        output_name=args.output_name,
        benchmark_mode=args.benchmark_mode,
    )

    match run_logistic_regression_pipeline(config):
        case Success(out_file):
            print(f"Step 3 finished successfully: {out_file}")
            sys.exit(0)
        case Failure(err):
            print(f"Step 3 failed with error: {err}", file=sys.stderr)
            sys.exit(1)


if __name__ == "__main__":
    main()
