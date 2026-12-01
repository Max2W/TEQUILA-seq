#!/bin/bash
# Rebuild the analysis conda environment (python 3.11, pandas, scipy, matplotlib, pysam, python-pptx, samtools,
# minimap2) at ${ANALYSIS_ENV} from envs/analysis_env.txt. Needed by steps 03 and 07-15.
# Run once on a login node (it downloads packages; about 5-15 minutes). Safe to run again: a finished environment is
# kept, an unfinished one is removed and made again. Downloaded packages are cached on scratch, not in home.
# Usage: bash 00b_analysis_env.sh
set -euo pipefail

_TEQ_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${_TEQ_DIR}/config.sh"

if ! command -v conda >/dev/null 2>&1; then
  source "${HOME}/.bashrc"
fi
eval "$(conda shell.bash hook)"
SOLVER=conda
if command -v mamba >/dev/null 2>&1; then SOLVER=mamba; fi

reqs="${ANALYSIS_DIR}/envs/analysis_env.txt"
[[ -s "${reqs}" ]] || { echo "[env] missing ${reqs}" >&2; exit 1; }
export CONDA_PKGS_DIRS="${SHARED_DIR}/conda_pkgs"
mkdir -p "${CONDA_PKGS_DIRS}" "$(dirname "${ANALYSIS_ENV}")"

if [[ -f "${ANALYSIS_ENV}/.teq_env_ok" && -x "${ANALYSIS_ENV}/bin/python" ]]; then
  echo "[env] already there: ${ANALYSIS_ENV}"
else
  if [[ -e "${ANALYSIS_ENV}" ]]; then
    echo "[env] removing unfinished environment ${ANALYSIS_ENV}"
    rm -rf "${ANALYSIS_ENV}"
  fi
  echo "[env] creating ${ANALYSIS_ENV} with ${SOLVER} (package cache: ${CONDA_PKGS_DIRS})"
  ${SOLVER} create -y --prefix "${ANALYSIS_ENV}" --override-channels -c conda-forge -c bioconda --file "${reqs}"
  touch "${ANALYSIS_ENV}/.teq_env_ok"
fi

conda activate "${ANALYSIS_ENV}"
python - <<'PY'
import matplotlib, numpy, pandas, pptx, pysam, scipy
print("[env] python packages ok: pysam", pysam.__version__, "| pandas", pandas.__version__, "| matplotlib",
      matplotlib.__version__)
PY
samtools --version | head -1
minimap2 --version
echo "[env] ready: ${ANALYSIS_ENV}"
