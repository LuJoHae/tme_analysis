#!/usr/bin/env bash
#SBATCH --account=em25
#SBATCH --partition=normal
#SBATCH --job-name=clf_benchmark
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00

# Submit from the repository root on Eiger:
#   mkdir -p "$SCRATCH/slurm_logs"
#   sbatch -o "$SCRATCH/slurm_logs/%x_%j.out" scripts/benchmark_classifiers/run_classifier_benchmark_eiger.sbatch

set -euo pipefail

export PATH="$HOME/.local/bin:$PATH"
export TME_DATA_DIR="$SCRATCH/data"
export TME_DISABLE_DOWNLOADS=1
export UV_PROJECT_ENVIRONMENT="$SCRATCH/.venvs/tme_analysis"
export UV_CACHE_DIR="$SCRATCH/.cache/uv"
export UV_PYTHON_INSTALL_DIR="$SCRATCH/.local/share/uv/python"
export TMPDIR="$SCRATCH/tmp"
export XDG_CACHE_HOME="$SCRATCH/.cache"
export MPLCONFIGDIR="$SCRATCH/.cache/matplotlib"
export NUMBA_CACHE_DIR="$SCRATCH/.cache/numba"
export JAX_PLATFORMS=cpu
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export POLARS_MAX_THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$TMPDIR" "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR" "$TME_DATA_DIR/output/classifier_benchmark"

uv run --no-sync python scripts/benchmark_classifiers/run_classifier_benchmark.py \
    --preset simple_competitors \
    --eval-mode repeated_cv
