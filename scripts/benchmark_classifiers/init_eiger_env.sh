#!/usr/bin/env bash
# Run from the repository root on an Eiger login node to sync the uv venv on $SCRATCH:
#   bash scripts/benchmark_classifiers/init_eiger_env.sh
set -euo pipefail

export PATH="$HOME/.local/bin:$PATH"
export UV_PROJECT_ENVIRONMENT="$SCRATCH/.venvs/tme_analysis"
export UV_CACHE_DIR="$SCRATCH/.cache/uv"
export UV_PYTHON_INSTALL_DIR="$SCRATCH/.local/share/uv/python"
export TMPDIR="$SCRATCH/tmp"

mkdir -p "$TMPDIR" "$UV_CACHE_DIR" "$(dirname "$UV_PROJECT_ENVIRONMENT")"

srun -A em25 -p xfer -n 1 -c 4 --mem=16G -t 00:45:00 \
    uv sync --frozen --python 3.14 \
        --package tme_response \
        --package tme_datasets \
        --package plotting-utils \
        --package instaprism
