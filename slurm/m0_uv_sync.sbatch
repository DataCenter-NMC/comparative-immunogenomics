#!/usr/bin/env bash
#SBATCH --job-name=m0_uv_sync
#SBATCH --cluster=discovery8
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.err

set -euo pipefail

REPO_ROOT="/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics"
source "$REPO_ROOT/slurm/submit_common.sh"

trap 'rc=$?; record_slurm_job "$rc" "M0" "BOTH" "m0_uv_sync.sbatch"; exit "$rc"' EXIT

cd "$REPO_ROOT"
echo "[M0_uv] Host: $(hostname) | UV_BIN=$UV_BIN"
echo "[M0_uv] UV_PROJECT_ENVIRONMENT=$UV_PROJECT_ENVIRONMENT"
echo "[M0_uv] UV_CACHE_DIR=$UV_CACHE_DIR"

"$UV_BIN" --version
"$UV_BIN" lock
"$UV_BIN" sync --frozen

echo "[M0_uv] Verifying uv Python packages..."
"$UV_PROJECT_ENVIRONMENT/bin/python" -c "
import sys, scanpy, anndata, h5py, scipy, numpy, pandas, matplotlib, seaborn, pyarrow, pytest, requests
print('Python:', sys.executable, sys.version.split()[0])
print('Packages OK: scanpy=', scanpy.__version__, 'anndata=', anndata.__version__, 'h5py=', h5py.__version__, 'pandas=', pandas.__version__, 'seaborn=', seaborn.__version__)
"
echo "[M0_uv] m0_uv_sync.sbatch completed cleanly."
