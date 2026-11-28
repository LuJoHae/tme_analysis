"""In silico pseudobulk benchmark validation for deconvolution and infiltrate estimators."""

from __future__ import annotations

import anndata as ad  # type: ignore[import-untyped]
import numpy as np
import polars as pl
from returns.maybe import Some
from returns.result import Failure, Result, Success

from tme_datasets.models import PseudobulkConfig
from tme_datasets.simulation import simulate_pseudobulk


def benchmark_pseudobulk_deconvolution(
    adata_sc: ad.AnnData,
    sample_key: str = "sample_id",
    cell_type_key: str = "cell_type",
) -> Result[pl.DataFrame, str]:
    """Benchmark in silico deconvolution accuracy using simulated pseudobulk from single-cell data."""
    try:
        if cell_type_key not in adata_sc.obs.columns:
            return Failure(f"Single-cell AnnData missing '{cell_type_key}' in .obs.")

        def _evaluate_simulated(pair: tuple[ad.AnnData, pl.DataFrame]) -> Result[pl.DataFrame, str]:
            pb_adata, truth_df = pair
            var_names = [str(v) for v in pb_adata.var_names]
            var_map = {name: idx for idx, name in enumerate(var_names)}
            if "CD8A" not in var_map:
                return Failure("CD8A not found in simulated pseudobulk.")

            x_dense = (
                pb_adata.X.toarray()
                if hasattr(pb_adata.X, "toarray")
                else np.asarray(pb_adata.X, dtype=np.float64)
            )
            cd8_expr = np.log2(np.asarray(x_dense, dtype=np.float64)[:, var_map["CD8A"]] + 1.0)
            sids = [str(x) for x in pb_adata.obs_names]

            cd8_cols = [
                c
                for c in truth_df.columns
                if any(tok in c.lower() for tok in ("cd8", "cytotoxic", "t_cell"))
            ]
            true_cd8 = (
                np.sum(truth_df.select(cd8_cols).to_numpy().astype(np.float64), axis=1).tolist()
                if cd8_cols
                else [0.0 for _ in sids]
            )
            return Success(
                pl.DataFrame({
                    sample_key: sids,
                    "est_cd8_score": [float(v) for v in cd8_expr],
                    "true_cd8_fraction": true_cd8,
                })
            )

        return simulate_pseudobulk(
            adata_sc,
            PseudobulkConfig(seed=Some(42)),
            cell_type_key=cell_type_key,
        ).bind(_evaluate_simulated)
    except Exception as exc:
        return Failure(f"Pseudobulk benchmark failed: {exc}")
