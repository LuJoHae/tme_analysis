"""Metadata harmonization for clinical response and biological annotations."""

from __future__ import annotations

import re
import numpy as np
import pandas as pd
import polars as pl
from returns.result import Failure, Result, Success

RESPONDER_TOKENS = frozenset({
    "CR", "PR", "RESPONDER", "RESPONSE", "YES", "TRUE", "1", "1.0", "DCB", "R",
    "COMPLETE RESPONSE", "PARTIAL RESPONSE",
})
NON_RESPONDER_TOKENS = frozenset({
    "PD", "SD", "NON-RESPONDER", "NON_RESPONDER", "NR", "NO", "FALSE", "0", "0.0", "NDB",
    "PROGRESSIVE DISEASE", "STABLE DISEASE", "PROGRESSION",
})

PRE_TIMEPOINT_TOKENS = frozenset({
    "pre", "pretreatment", "baseline", "naive", "screening", "untreated", "pretx",
})
POST_TIMEPOINT_TOKENS = frozenset({
    "post", "posttreatment", "progression", "resistant", "relapse", "posttx",
})
ON_TIMEPOINT_TOKENS = frozenset({
    "on", "ontreatment", "during", "cycle", "edt", "ontx",
})

EXCLUDED_TIMEPOINT_COLS = frozenset({
    "biopsy_site",
    "sample_type",
    "tumor_tissue_type",
    "cancer_tissue",
    "tissue_subtype",
    "specimen_preservation_type",
})

PRIORITY_TIMEPOINT_COLS = (
    "biopsy_timepoint",
    "sample_treatment",
    "treatment_timepoint",
    "timepoint",
    "time_point",
    "treatment_status",
    "treatment_phase",
)

PRIORITY_PATIENT_COLS = (
    "patient_id",
    "patientid",
    "donor_id",
    "subject_id",
    "participant_id",
    "case_id",
)


def binarize_response(val: object) -> float:
    """Standardize heterogeneous clinical annotations into binary 1.0 (Responder) vs 0.0 (Non-Responder)."""
    if val is None:
        return np.nan
    if isinstance(val, (int, float, np.integer, np.floating)):
        if np.isnan(val):
            return np.nan
        if val == 1.0:
            return 1.0
        if val == 0.0:
            return 0.0
    clean = str(val).strip().upper()
    if clean in RESPONDER_TOKENS:
        return 1.0
    if clean in NON_RESPONDER_TOKENS:
        return 0.0
    return np.nan


def standardize_recist(val: object) -> str:
    """Map string annotation into standard RECIST 1.1 category."""
    if val is None:
        return "Unknown"
    clean = str(val).strip().upper()
    if clean in ("CR", "COMPLETE RESPONSE"):
        return "CR"
    if clean in ("PR", "PARTIAL RESPONSE"):
        return "PR"
    if clean in ("SD", "STABLE DISEASE"):
        return "SD"
    if clean in ("PD", "PROGRESSIVE DISEASE", "PROGRESSION"):
        return "PD"
    return "Unknown"


def standardize_timepoint(val: object) -> str:
    """Standardize biopsy timepoint relative to therapy using exact token boundaries."""
    if val is None:
        return "Unknown"
    if isinstance(val, (float, np.floating)) and np.isnan(val):
        return "Unknown"
    clean = str(val).strip().lower()
    if not clean or clean in {"nan", "none", "na", "null", "unknown"}:
        return "Unknown"
    tokens = frozenset(t for t in re.split(r"[^a-z0-9]+", clean) if t)
    if tokens & PRE_TIMEPOINT_TOKENS:
        return "Pre"
    if tokens & POST_TIMEPOINT_TOKENS:
        return "Post"
    if tokens & ON_TIMEPOINT_TOKENS:
        return "On-Treatment"
    return "Unknown"


def _select_timepoint_col(cols: list[str]) -> str | None:
    """Select canonical treatment-timepoint column while excluding anatomical biopsy site columns."""
    lower_to_orig = {
        c.lower(): c for c in cols if c.lower() not in EXCLUDED_TIMEPOINT_COLS
    }
    for cand in PRIORITY_TIMEPOINT_COLS:
        if cand in lower_to_orig:
            return lower_to_orig[cand]
    return next(
        (
            c
            for c in cols
            if c.lower() not in EXCLUDED_TIMEPOINT_COLS
            and any(
                k in c.lower()
                for k in (
                    "timepoint",
                    "time_point",
                    "sample_treatment",
                    "treatment_status",
                    "treatment_phase",
                )
            )
        ),
        None,
    )


def _select_patient_col(cols: list[str]) -> str | None:
    """Select canonical patient identifier column when present."""
    lower_to_orig = {c.lower(): c for c in cols}
    for cand in PRIORITY_PATIENT_COLS:
        if cand in lower_to_orig:
            return lower_to_orig[cand]
    return None


def harmonize_obs_metadata(obs_df: pd.DataFrame | pl.DataFrame) -> Result[pl.DataFrame, str]:
    """Harmonize AnnData .obs table into a unified Polars DataFrame."""
    try:
        df = pl.from_pandas(obs_df) if isinstance(obs_df, pd.DataFrame) else obs_df
        cols = list(df.columns)
        lower_to_orig = {c.lower(): c for c in cols}

        # 1. Harmonize binary response without clobbering pre-existing response_recist
        str_resp_col = next(
            (
                lower_to_orig[k]
                for k in (
                    "response_recist",
                    "recist",
                    "response",
                    "clinical_benefit",
                    "dcb",
                    "responder",
                )
                if k in lower_to_orig
            ),
            next(
                (
                    c
                    for c in cols
                    if c != "response_binary"
                    and any(k in c.lower() for k in ("response", "recist", "clinical_benefit", "dcb"))
                ),
                None,
            ),
        )
        if "response_binary" not in cols:
            src_bin = str_resp_col or lower_to_orig.get("response_binary")
            if src_bin is not None:
                df = df.with_columns(
                    pl.col(src_bin).map_elements(binarize_response, return_dtype=pl.Float64).alias("response_binary")
                )
        else:
            df = df.with_columns(
                pl.col("response_binary").map_elements(binarize_response, return_dtype=pl.Float64).alias("response_binary")
            )

        if "response_recist" not in cols and str_resp_col is not None:
            df = df.with_columns(
                pl.col(str_resp_col).map_elements(standardize_recist, return_dtype=pl.String).alias("response_recist")
            )
        elif "response_recist" in cols:
            df = df.with_columns(
                pl.col("response_recist").map_elements(standardize_recist, return_dtype=pl.String).alias("response_recist")
            )

        # 2. Harmonize treatment timepoint (strictly excluding BIOPSY_SITE / tissue columns)
        tp_col = _select_timepoint_col(cols)
        if tp_col is not None:
            df = df.with_columns(
                pl.col(tp_col).map_elements(standardize_timepoint, return_dtype=pl.String).alias("biopsy_timepoint")
            )

        # 3. Harmonize canonical patient_id for longitudinal split isolation
        pat_col = _select_patient_col(cols)
        if pat_col is not None:
            raw_pat = pl.col(pat_col).cast(pl.String).str.strip_chars()
            invalid_pat = raw_pat.is_null() | raw_pat.str.to_lowercase().is_in(["", "nan", "none", "na", "null"])
            fallback_pat = pl.col("sample_id").cast(pl.String) if "sample_id" in df.columns else pl.lit("")
            df = df.with_columns(
                pl.when(invalid_pat).then(fallback_pat).otherwise(raw_pat).alias("patient_id")
            )

        return Success(df)
    except Exception as exc:
        return Failure(f"Failed to harmonize metadata: {exc}")
