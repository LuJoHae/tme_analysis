#!/usr/bin/env bash
#SBATCH --account=em25
#SBATCH --partition=normal
#SBATCH --job-name=clf_benchmark
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#
# CSCS Alps Eiger SLURM launcher for scripts/benchmark_classifiers/run_classifier_benchmark.py
#
# Designed for running from a repository checkout inside $STORE while keeping all
# datasets ($SCRATCH/data), outputs ($SCRATCH/data/output/classifier_benchmark),
# Python virtual environment ($SCRATCH/.venvs/tme_analysis), caches, and SLURM logs
# strictly on high-IOPS $SCRATCH.
#
# Usage (from an Eiger login node, anywhere inside the $STORE repo):
#   bash scripts/benchmark_classifiers/run_classifier_benchmark_eiger.sbatch [BENCHMARK_CLI_ARGS...]
#
# Examples:
#   # Train & test all 32 classifiers (LOCO + Repeated CV):
#   bash scripts/benchmark_classifiers/run_classifier_benchmark_eiger.sbatch --preset all_32
#
#   # Train & test a single classifier vs. the simple competitor group:
#   bash scripts/benchmark_classifiers/run_classifier_benchmark_eiger.sbatch \
#       --classifier Supervised_Ayers_GEP --vs-simple --eval-mode loco
#
#   # Pre-initialize or refresh the $SCRATCH virtual environment only (runs via SLURM xfer):
#   bash scripts/benchmark_classifiers/run_classifier_benchmark_eiger.sbatch --init-env
#
# Optional SLURM resource overrides via environment variables:
#   SLURM_ACCOUNT (default: em25)          SLURM_PARTITION (default: normal)
#   SLURM_STAGE_PARTITION (default: xfer)  JOB_NAME (default: clf_benchmark)
#   CPUS_PER_TASK (default: 8)             MEM_GB (default: 64)
#   WALLTIME (default: 04:00:00)           TME_DATA_DIR (default: $SCRATCH/data)

set -euo pipefail

SLURM_ACCOUNT="${SLURM_ACCOUNT:-em25}"
SLURM_PARTITION="${SLURM_PARTITION:-normal}"
SLURM_STAGE_PARTITION="${SLURM_STAGE_PARTITION:-xfer}"
JOB_NAME="${JOB_NAME:-clf_benchmark}"
CPUS_PER_TASK="${CPUS_PER_TASK:-8}"
MEM_GB="${MEM_GB:-64}"
WALLTIME="${WALLTIME:-04:00:00}"

print_wrapper_help() {
    sed -n '10,35p' "$0" | sed 's/^# \{0,1\}//'
}

resolve_scratch_base() {
    if [[ -n "${SCRATCH:-}" ]]; then
        echo "${SCRATCH}"
        return 0
    fi
    local candidate
    for candidate in \
        "/iopsstor/scratch/cscs/${USER:-}" \
        "/capstor/scratch/cscs/${USER:-}" \
        "/ritom/scratch/cscs/${USER:-}"; do
        if [[ -d "${candidate}" ]]; then
            echo "${candidate}"
            return 0
        fi
    done
    return 1
}

resolve_uv_bin() {
    local candidate
    for candidate in \
        "${REMOTE_UV:-}" \
        "$(command -v uv 2>/dev/null || true)" \
        "/users/${USER:-}/.local/bin/uv" \
        "${HOME:-}/.local/bin/uv"; do
        if [[ -n "${candidate}" && -x "${candidate}" ]]; then
            echo "${candidate}"
            return 0
        fi
    done
    return 1
}

resolve_repo_root() {
    if [[ -n "${REPO_ROOT:-}" && -f "${REPO_ROOT}/pyproject.toml" && -d "${REPO_ROOT}/packages/tme_response" ]]; then
        (cd "${REPO_ROOT}" && pwd -P)
        return 0
    fi
    local script_repo=""
    script_repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." 2>/dev/null && pwd -P || true)"
    local start_dir
    for start_dir in "${script_repo}" "${SLURM_SUBMIT_DIR:-}" "$(pwd -P)"; do
        [[ -z "${start_dir}" || ! -d "${start_dir}" ]] && continue
        local walk="${start_dir}"
        while [[ "${walk}" != "/" ]]; do
            if [[ -f "${walk}/pyproject.toml" && -d "${walk}/packages/tme_response" ]]; then
                echo "${walk}"
                return 0
            fi
            walk="$(dirname "${walk}")"
        done
    done
    return 1
}

reject_store_runtime_path() {
    local label="$1"
    local target="$2"
    if [[ "${target}" == /capstor/store || "${target}" == /capstor/store/* ]]; then
        echo "ERROR: ${label} ('${target}') cannot reside on persistent \$STORE (/capstor/store). Use \$SCRATCH instead." >&2
        exit 1
    fi
    if [[ -n "${STORE:-}" ]]; then
        local store_clean="${STORE%/}"
        if [[ -n "${store_clean}" && ( "${target}" == "${store_clean}" || "${target}" == "${store_clean}"/* ) ]]; then
            echo "ERROR: ${label} ('${target}') cannot reside on persistent \$STORE ('${store_clean}'). Use \$SCRATCH instead." >&2
            exit 1
        fi
    fi
}

if [[ "${1:-}" == "--wrapper-help" ]]; then
    print_wrapper_help
    exit 0
fi

SCRATCH_BASE="$(resolve_scratch_base || true)"
if [[ -z "${SCRATCH_BASE}" ]]; then
    echo "ERROR: \$SCRATCH is not set and no CSCS scratch directory was found for user '${USER:-unknown}'." >&2
    exit 1
fi
export SCRATCH="${SCRATCH_BASE}"

UV_BIN="$(resolve_uv_bin || true)"
if [[ -z "${UV_BIN}" ]]; then
    echo "ERROR: Could not locate 'uv' binary (checked PATH, \$REMOTE_UV, /users/${USER:-}/.local/bin/uv, ~/.local/bin/uv)." >&2
    exit 1
fi

REPO_ROOT="$(resolve_repo_root || true)"
if [[ -z "${REPO_ROOT}" ]]; then
    echo "ERROR: Could not locate tme_analysis repository root (pyproject.toml + packages/tme_response)." >&2
    echo "Invoke this script from inside your \$STORE repo checkout or export REPO_ROOT=/path/to/repo." >&2
    exit 1
fi
export REPO_ROOT

DATA_DIR="${TME_DATA_DIR:-${SCRATCH}/data}"
VENV_DIR="${UV_PROJECT_ENVIRONMENT:-${SCRATCH}/.venvs/tme_analysis}"
LOG_DIR="${SCRATCH}/slurm_logs"
TMP_DIR="${TMPDIR:-${SCRATCH}/tmp}"

reject_store_runtime_path "TME_DATA_DIR" "${DATA_DIR}"
reject_store_runtime_path "UV_PROJECT_ENVIRONMENT" "${VENV_DIR}"
reject_store_runtime_path "TMPDIR" "${TMP_DIR}"

if [[ "${1:-}" != "--init-env" && ! -d "${DATA_DIR}" ]]; then
    echo "ERROR: Runtime data directory '${DATA_DIR}' does not exist on \$SCRATCH." >&2
    echo "Ensure datasets are staged at \$SCRATCH/data (or set TME_DATA_DIR to a valid \$SCRATCH directory)." >&2
    exit 1
fi

ACTIVE_THREADS="${SLURM_CPUS_PER_TASK:-${CPUS_PER_TASK}}"

export TME_DATA_DIR="${DATA_DIR}"
export TME_PIPELINE_OUTPUT_ROOT="${TME_PIPELINE_OUTPUT_ROOT:-${DATA_DIR}/output/manuscript_pipeline}"
export TME_DISABLE_DOWNLOADS=1
export UV_PROJECT_ENVIRONMENT="${VENV_DIR}"
export UV_PYTHON="${UV_PYTHON:-3.14}"
export UV_CACHE_DIR="${UV_CACHE_DIR:-${SCRATCH}/.cache/uv}"
export UV_PYTHON_INSTALL_DIR="${UV_PYTHON_INSTALL_DIR:-${SCRATCH}/.local/share/uv/python}"
export UV_TOOL_DIR="${UV_TOOL_DIR:-${SCRATCH}/.local/share/uv/tools}"
export TMPDIR="${TMP_DIR}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${SCRATCH}/.cache}"
export MPLCONFIGDIR="${MPLCONFIGDIR:-${SCRATCH}/.cache/matplotlib}"
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${SCRATCH}/.cache/numba}"
export PYENSEMBL_CACHE_DIR="${PYENSEMBL_CACHE_DIR:-${DATA_DIR}/ensembl}"
export JAX_PLATFORMS=cpu
export OMP_NUM_THREADS="${ACTIVE_THREADS}"
export OPENBLAS_NUM_THREADS="${ACTIVE_THREADS}"
export MKL_NUM_THREADS="${ACTIVE_THREADS}"
export NUMEXPR_MAX_THREADS="${ACTIVE_THREADS}"
export POLARS_MAX_THREADS="${ACTIVE_THREADS}"

mkdir -p \
    "${LOG_DIR}" \
    "${TMP_DIR}" \
    "${UV_CACHE_DIR}" \
    "${MPLCONFIGDIR}" \
    "${NUMBA_CACHE_DIR}" \
    "$(dirname "${VENV_DIR}")"

if [[ -d "${DATA_DIR}" ]]; then
    mkdir -p "${DATA_DIR}/output/classifier_benchmark"
fi

sync_scratch_venv_via_slurm() {
    echo "=== Initializing Python virtual environment at ${VENV_DIR} via SLURM (${SLURM_STAGE_PARTITION}) ==="
    srun \
        -A "${SLURM_ACCOUNT}" \
        -p "${SLURM_STAGE_PARTITION}" \
        -n 1 \
        -c 4 \
        --mem=16G \
        -t 00:45:00 \
        bash -c "cd '${REPO_ROOT}' && '${UV_BIN}' sync --frozen --python '${UV_PYTHON}'"
}

# ------------------------------------------------------------------------------
# Mode 1: Invoked on an Eiger login node -> initialize venv if needed & sbatch
# ------------------------------------------------------------------------------
if [[ -z "${SLURM_JOB_ID:-}" ]]; then
    if [[ "${1:-}" == "--init-env" ]]; then
        sync_scratch_venv_via_slurm
        echo "=== Virtual environment ready at ${VENV_DIR} ==="
        exit 0
    fi

    if [[ ! -x "${VENV_DIR}/bin/python" || "${FORCE_UV_SYNC:-0}" == "1" ]]; then
        sync_scratch_venv_via_slurm
    fi

    echo "=== Submitting Classifier Benchmark SLURM Job ==="
    echo "  Account / Partition : ${SLURM_ACCOUNT} / ${SLURM_PARTITION}"
    echo "  Resources           : ${CPUS_PER_TASK} CPUs, ${MEM_GB}G RAM, walltime ${WALLTIME}"
    echo "  Code Repo (\$STORE)  : ${REPO_ROOT}"
    echo "  Data Dir (\$SCRATCH) : ${DATA_DIR}"
    echo "  Venv Dir (\$SCRATCH) : ${VENV_DIR}"
    echo "  SLURM Logs          : ${LOG_DIR}/${JOB_NAME}_<jobid>.{out,err}"

    exec sbatch \
        -A "${SLURM_ACCOUNT}" \
        -p "${SLURM_PARTITION}" \
        -J "${JOB_NAME}" \
        -n 1 \
        -c "${CPUS_PER_TASK}" \
        --mem="${MEM_GB}G" \
        -t "${WALLTIME}" \
        --export="ALL,REPO_ROOT=${REPO_ROOT},TME_DATA_DIR=${DATA_DIR},UV_PROJECT_ENVIRONMENT=${VENV_DIR}" \
        -o "${LOG_DIR}/${JOB_NAME}_%j.out" \
        -e "${LOG_DIR}/${JOB_NAME}_%j.err" \
        "$0" "$@"
fi

# ------------------------------------------------------------------------------
# Mode 2: Executing inside a SLURM compute allocation
# ------------------------------------------------------------------------------
echo "=== CSCS Alps Eiger Classifier Benchmark (SLURM Job ${SLURM_JOB_ID}) ==="
echo "  Node                : $(hostname)"
echo "  CPUs Allocated      : ${ACTIVE_THREADS}"
echo "  Code Repo           : ${REPO_ROOT}"
echo "  Runtime Data Dir    : ${TME_DATA_DIR}"
echo "  Python Venv         : ${UV_PROJECT_ENVIRONMENT}"

if [[ ! -x "${VENV_DIR}/bin/python" ]]; then
    echo "  [INFO] Virtual environment not found at ${VENV_DIR}; attempting cached offline sync..."
    (cd "${REPO_ROOT}" && "${UV_BIN}" sync --frozen --offline --python "${UV_PYTHON}") || \
    (cd "${REPO_ROOT}" && "${UV_BIN}" sync --frozen --python "${UV_PYTHON}") || {
        echo "ERROR: Virtual environment '${VENV_DIR}' is not initialized and compute node has no wheel cache/network." >&2
        echo "Initialize once from an Eiger login node via:" >&2
        echo "  bash '${REPO_ROOT}/scripts/benchmark_classifiers/run_classifier_benchmark_eiger.sbatch' --init-env" >&2
        exit 1
    }
fi

cd "${REPO_ROOT}"
exec "${UV_BIN}" run --no-sync python scripts/benchmark_classifiers/run_classifier_benchmark.py "$@"
