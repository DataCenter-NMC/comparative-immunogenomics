#!/usr/bin/env bash
#SBATCH --job-name=m0_env_dl
#SBATCH --cluster=discovery8
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.err

set -euo pipefail

REPO_ROOT="/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics"
source "$REPO_ROOT/slurm/submit_common.sh"

trap 'rc=$?; record_slurm_job "$rc" "M0" "BOTH" "m0_env_and_download.sbatch"; exit "$rc"' EXIT

echo "[M0] Running on host: $(hostname) | Job ID: ${SLURM_JOB_ID:-local}"
echo "[M0] Scratch root: $SCRATCH_ROOT"

# 1. Check outbound HTTPS connectivity from compute node BEFORE heavy work
echo "[M0] Testing outbound HTTPS connectivity..."
if ! curl -sIf --max-time 20 "https://www.ebi.ac.uk/biostudies/files/E-MTAB-10026/E-MTAB-10026.idf.txt" >/dev/null; then
  echo "ERROR: NO_OUTBOUND_INTERNET_ON_COMPUTE_NODE (BioStudies unreachable)" >&2
  exit 2
fi
if ! curl -sIf --max-time 20 "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144744/suppl/GSE144744_metadata_per_sample.csv.gz" >/dev/null; then
  echo "ERROR: NO_OUTBOUND_INTERNET_ON_COMPUTE_NODE (NCBI GEO unreachable)" >&2
  exit 2
fi
echo "[M0] Outbound HTTPS connectivity confirmed."

# 2. Build isolated Conda + R environment in scratch
# shellcheck source=/dev/null
source /optnfs/common/miniconda3/etc/profile.d/conda.sh

if [[ ! -x "$ENV_PREFIX/bin/python" || ! -x "$ENV_PREFIX/bin/Rscript" ]]; then
  echo "[M0] Creating conda environment at $ENV_PREFIX ..."
  conda create -y -p "$ENV_PREFIX" --override-channels -c conda-forge -c bioconda \
    "python=3.11" \
    scanpy anndata h5py scipy numpy pandas matplotlib pyarrow pytest requests \
    "r-base=4.4.*" \
    bioconductor-edger bioconductor-limma bioconductor-fgsea \
    r-msigdbr bioconductor-singscore bioconductor-gseabase \
    bioconductor-biocparallel \
    r-ggplot2 r-patchwork r-matrix r-data.table \
    "r-seurat>=5.0" "r-seuratobject>=5.0" r-uwot \
    r-testthat r-renv r-biocmanager \
    quarto make
else
  echo "[M0] Reusing existing conda environment at $ENV_PREFIX"
fi

conda activate "$ENV_PREFIX"
export R_LIBS_USER="$ENV_PREFIX/lib/R/library"

# 3. Install UCell and MetaNeighbor (conda first, BiocManager fallback)
if ! Rscript -e 'stopifnot(requireNamespace("UCell", quietly=TRUE), requireNamespace("MetaNeighbor", quietly=TRUE))' 2>/dev/null; then
  echo "[M0] Attempting conda install for UCell & MetaNeighbor..."
  if ! conda install -y -p "$ENV_PREFIX" --override-channels -c conda-forge -c bioconda \
    bioconductor-ucell bioconductor-metaneighbor; then
    echo "[M0] Conda binary install unavailable/incomplete; falling back to BiocManager::install..."
    Rscript -e '
      lib_dir <- Sys.getenv("R_LIBS_USER", .libPaths()[1])
      options(repos = c(CRAN = "https://cloud.r-project.org"))
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib_dir)
      pkgs <- c()
      if (!requireNamespace("UCell", quietly = TRUE)) pkgs <- c(pkgs, "UCell")
      if (!requireNamespace("MetaNeighbor", quietly = TRUE)) pkgs <- c(pkgs, "MetaNeighbor")
      if (length(pkgs) > 0L) {
        BiocManager::install(pkgs, lib = lib_dir, update = FALSE, ask = FALSE)
      }
    '
  fi
fi

# 4. Verify all required Python, R, and CLI tools load cleanly
echo "[M0] Verifying installed Python packages..."
python -c "
import scanpy, anndata, h5py, scipy, numpy, pandas, matplotlib, pyarrow, pytest, requests
print('Python OK:', scanpy.__version__, anndata.__version__, h5py.__version__, pandas.__version__)
"

echo "[M0] Verifying installed R packages..."
Rscript -e '
pkgs <- c("edgeR", "limma", "fgsea", "msigdbr", "singscore", "GSEABase",
          "BiocParallel", "ggplot2", "patchwork", "Matrix", "data.table",
          "Seurat", "SeuratObject", "uwot", "UCell", "MetaNeighbor", "testthat", "renv")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package: ", p)
  cat(sprintf("  %-14s %s\n", p, as.character(packageVersion(p))))
}
stopifnot(packageVersion("Seurat") >= "5.0.0", packageVersion("SeuratObject") >= "5.0.0")
'

echo "[M0] Verifying Quarto & make..."
quarto --version
make --version | head -n 2

# 5. Export lockfiles to repo envs/ WITHOUT creating renv/library in /dartfs-hpc/rc
mkdir -p "$REPO_ROOT/envs"
conda env export -p "$ENV_PREFIX" --no-builds | grep -v '^prefix:' > "$REPO_ROOT/envs/environment.yml"
conda list -p "$ENV_PREFIX" --explicit > "$REPO_ROOT/envs/environment.explicit.txt"

cd "$REPO_ROOT"
Rscript -e '
lib_dir <- Sys.getenv("R_LIBS_USER", .libPaths()[1])
renv::snapshot(library = lib_dir, lockfile = "envs/renv.lock", type = "all", force = TRUE, prompt = FALSE)
'
# Safety guard: ensure renv/library is never left in repo
rm -rf "$REPO_ROOT/renv"

# 6. Download datasets into scratch & write provenance_manifest.tsv
echo "[M0] Running python/m0_download.py ..."
python "$REPO_ROOT/python/m0_download.py"

echo "[M0] m0_env_and_download.sbatch finished cleanly."
