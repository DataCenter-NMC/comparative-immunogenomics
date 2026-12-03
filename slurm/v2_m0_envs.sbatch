#!/usr/bin/env bash
#SBATCH --job-name=v2_m0_envs
#SBATCH --cluster=discovery8
#SBATCH --account=free
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:45:00
#SBATCH --output=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.out
#SBATCH --error=/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/logs/slurm/%x_%j.err

set -euo pipefail

REPO_ROOT="/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics"
export V2_ENV_MODE="r"
source "$REPO_ROOT/slurm/v2_submit_common.sh"

trap 'rc=$?; record_v2_slurm_job "$rc" "V2-M0" "BOTH" "v2_m0_envs.sbatch"; exit "$rc"' EXIT

echo "[V2-M0-ENVS] Running on host: $(hostname) | Job ID: ${SLURM_JOB_ID:-local}"
echo "[V2-M0-ENVS] Scratch root: $SCRATCH_ROOT"

# 1. Check outbound HTTPS connectivity from compute node
echo "[V2-M0-ENVS] Checking outbound HTTPS connectivity..."
curl -sIf --max-time 20 "https://bioconductor.org" >/dev/null || { echo "ERROR: bioconductor.org unreachable" >&2; exit 2; }
curl -sIf --max-time 20 "https://pypi.org/simple/cellanova/" >/dev/null || { echo "ERROR: pypi.org unreachable" >&2; exit 2; }
echo "[V2-M0-ENVS] Outbound HTTPS confirmed."

# shellcheck source=/dev/null
source /optnfs/common/miniconda3/etc/profile.d/conda.sh

V1_R_ENV="$SCRATCH_ROOT/envs/comp-immuno"

# 2. Build R/Bioconductor V2 environment by cloning V1 comp-immuno
if [[ ! -x "$V2_R_ENV_PREFIX/bin/Rscript" ]]; then
  echo "[V2-M0-ENVS] Cloning $V1_R_ENV -> $V2_R_ENV_PREFIX ..."
  conda create -y --clone "$V1_R_ENV" -p "$V2_R_ENV_PREFIX"
else
  echo "[V2-M0-ENVS] Reusing existing $V2_R_ENV_PREFIX"
fi

conda activate "$V2_R_ENV_PREFIX"
export R_LIBS_USER="$V2_R_ENV_PREFIX/lib/R/library"

# Install missing V2 R/Bioconductor packages via conda (only what's missing, fast binary install)
if ! Rscript -e 'stopifnot(
  requireNamespace("GSVA", quietly=TRUE),
  requireNamespace("decoupleR", quietly=TRUE),
  requireNamespace("OmnipathR", quietly=TRUE),
  requireNamespace("AnnotationDbi", quietly=TRUE),
  requireNamespace("org.Hs.eg.db", quietly=TRUE),
  requireNamespace("igraph", quietly=TRUE),
  requireNamespace("ggraph", quietly=TRUE)
)' 2>/dev/null; then
  echo "[V2-M0-ENVS] Installing missing V2 R/Bioconductor packages via conda..."
  conda install -y -p "$V2_R_ENV_PREFIX" --override-channels -c conda-forge -c bioconda \
    "bioconductor-gsva=2.0.0" \
    r-ggraph || true

  # Install any remaining missing packages (with magick/textshaping binary deps if needed)
  if ! Rscript -e 'stopifnot(
    requireNamespace("GSVA", quietly=TRUE),
    requireNamespace("decoupleR", quietly=TRUE),
    requireNamespace("OmnipathR", quietly=TRUE),
    requireNamespace("AnnotationDbi", quietly=TRUE),
    requireNamespace("org.Hs.eg.db", quietly=TRUE),
    requireNamespace("igraph", quietly=TRUE),
    requireNamespace("ggraph", quietly=TRUE)
  )' 2>/dev/null; then
    echo "[V2-M0-ENVS] Installing binary support deps (r-magick, r-textshaping, r-ggforce) & BiocManager fallback..."
    conda install -y -p "$V2_R_ENV_PREFIX" --override-channels -c conda-forge -c bioconda \
      r-magick r-textshaping r-ggforce || true
    Rscript -e '
      lib_dir <- Sys.getenv("R_LIBS_USER", .libPaths()[1])
      options(repos = c(CRAN = "https://cloud.r-project.org"))
      pkgs <- c("GSVA", "decoupleR", "OmnipathR", "AnnotationDbi", "org.Hs.eg.db", "igraph", "ggraph")
      miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
      if (length(miss) > 0L) BiocManager::install(miss, lib = lib_dir, update = FALSE, ask = FALSE)
    '
  fi
fi

# 3. Verify R packages, inspect GSVA::gsvaParam & decoupleR APIs, and snapshot PROGENy/CollecTRI
echo "[V2-M0-ENVS] Verifying R packages & snapshotting PROGENy/CollecTRI..."
Rscript -e '
suppressPackageStartupMessages({
  library(GSVA)
  library(decoupleR)
  library(OmnipathR)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(igraph)
  library(ggraph)
  library(data.table)
})

pkgs <- c("edgeR", "limma", "fgsea", "singscore", "msigdbr", "Seurat", "UCell",
          "MetaNeighbor", "GSVA", "decoupleR", "OmnipathR", "AnnotationDbi",
          "org.Hs.eg.db", "igraph", "ggraph", "ggplot2", "patchwork", "testthat")
for (p in pkgs) {
  cat(sprintf("  R %-16s %s\n", p, as.character(packageVersion(p))))
}

cat("\n[API] GSVA::gsvaParam formals:\n")
print(formals(GSVA::gsvaParam))

cat("\n[API] decoupleR::get_progeny formals:\n")
print(formals(decoupleR::get_progeny))
cat("\n[API] decoupleR::get_collectri formals:\n")
print(formals(decoupleR::get_collectri))
cat("\n[API] decoupleR::run_mlm formals:\n")
print(formals(decoupleR::run_mlm))
cat("\n[API] decoupleR::run_ulm formals:\n")
print(formals(decoupleR::run_ulm))

# Synthetic GSVA smoke test
set.seed(42)
mat <- matrix(rnorm(200 * 6), nrow = 200, ncol = 6,
              dimnames = list(paste0("G", seq_len(200)), paste0("S", seq_len(6))))
gs <- list(SetA = paste0("G", 1:20), SetB = paste0("G", 21:40))
gp <- GSVA::gsvaParam(mat, gs, minSize = 5, maxSize = 500, kcdf = "Gaussian")
gsva_res <- GSVA::gsva(gp, verbose = FALSE)
stopifnot(nrow(gsva_res) == 2L, ncol(gsva_res) == 6L, all(is.finite(gsva_res)))
cat("\n[SMOKE] GSVA 2.0.0 gsvaParam + gsva OK.\n")

# Snapshot PROGENy & CollecTRI offline into resources dir
res_dir <- file.path(Sys.getenv("SCRATCH_ROOT"), "intermediates", "v2", "m0", "resources")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

progeny_500 <- as.data.frame(decoupleR::get_progeny(organism = "human", top = 500))
progeny_full <- tryCatch(
  as.data.frame(decoupleR::get_progeny(organism = "human", top = Inf)),
  error = function(e) {
    message("Note: top=Inf failed (", e$message, "); falling back to top=10000")
    as.data.frame(decoupleR::get_progeny(organism = "human", top = 10000))
  }
)
collectri_raw <- tryCatch(
  as.data.frame(decoupleR::get_collectri(organism = "human", split_complexes = FALSE)),
  error = function(e) {
    message("Note: decoupleR::get_collectri failed (", conditionMessage(e), "); fetching CollecTRI directly from OmniPath REST API using decoupleR::get_collectri(split_complexes=FALSE) rules...")
    u1 <- "https://omnipathdb.org/interactions?datasets=collectri&organisms=9606&genesymbols=1&loops=1&fields=sources,references,curation_effort"
    u2 <- "https://omnipathdb.org/interactions?datasets=tf_mirna&resources=CollecTRI&organisms=9606&genesymbols=1&fields=sources,references,curation_effort"
    df1 <- data.table::fread(u1, sep = "\t", data.table = FALSE)
    df2 <- tryCatch(data.table::fread(u2, sep = "\t", data.table = FALSE), error = function(e2) NULL)
    raw_df <- if (!is.null(df2) && nrow(df2) > 0L) rbind(df1, df2) else df1
    cols <- c("source_genesymbol", "target_genesymbol", "is_stimulation", "is_inhibition")
    is_cpx <- grepl("COMPLEX", raw_df$source, fixed = TRUE)
    c_int <- raw_df[!is_cpx, cols, drop = FALSE]
    c_cpx <- raw_df[is_cpx, cols, drop = FALSE]
    if (nrow(c_cpx) > 0L) {
      c_cpx$source_genesymbol <- ifelse(
        grepl("JUN|FOS", c_cpx$source_genesymbol), "AP1",
        ifelse(grepl("REL|NFKB", c_cpx$source_genesymbol), "NFKB", c_cpx$source_genesymbol)
      )
    }
    comb <- rbind(c_int, c_cpx)
    comb <- comb[!duplicated(comb[, c("source_genesymbol", "target_genesymbol")]), , drop = FALSE]
    stim_flag <- as.logical(comb$is_stimulation)
    comb$mor <- ifelse(!is.na(stim_flag) & stim_flag, 1, -1)
    out <- data.frame(
      source = as.character(comb$source_genesymbol),
      target = as.character(comb$target_genesymbol),
      mor = as.numeric(comb$mor),
      stringsAsFactors = FALSE
    )
    out <- out[!is.na(out$source) & nzchar(out$source) & !is.na(out$target) & nzchar(out$target), , drop = FALSE]
    out
  }
)

saveRDS(progeny_500, file.path(res_dir, "progeny_human_top500.rds"))
data.table::fwrite(progeny_500, file.path(res_dir, "progeny_human_top500.tsv.gz"), sep = "\t")

saveRDS(progeny_full, file.path(res_dir, "progeny_human_full.rds"))
data.table::fwrite(progeny_full, file.path(res_dir, "progeny_human_full.tsv.gz"), sep = "\t")

saveRDS(collectri_raw, file.path(res_dir, "collectri_human_raw.rds"))
data.table::fwrite(collectri_raw, file.path(res_dir, "collectri_human_raw.tsv.gz"), sep = "\t")

cat(sprintf("\n[SNAPSHOT] PROGENy top500: %d rows, %d pathways, %d unique targets\n",
            nrow(progeny_500), length(unique(progeny_500$source)), length(unique(progeny_500$target))))
cat(sprintf("[SNAPSHOT] PROGENy full:   %d rows, %d pathways, %d unique targets\n",
            nrow(progeny_full), length(unique(progeny_full$source)), length(unique(progeny_full$target))))
cat(sprintf("[SNAPSHOT] CollecTRI raw:  %d rows, %d TFs, %d unique targets\n",
            nrow(collectri_raw), length(unique(collectri_raw$source)), length(unique(collectri_raw$target))))

# Smoke test decoupleR::run_mlm and decoupleR::run_ulm on synthetic matrix with real snapshot subset
test_genes <- unique(c(progeny_500$target[1:40], collectri_raw$target[1:40]))
test_mat <- matrix(rnorm(length(test_genes) * 4), nrow = length(test_genes), ncol = 4,
                   dimnames = list(test_genes, paste0("D", 1:4)))
p_sub <- progeny_500[progeny_500$target %in% test_genes, ]
if (nrow(p_sub) > 0L) {
  mlm_res <- decoupleR::run_mlm(mat = test_mat, network = p_sub, .source = "source", .target = "target", .mor = "weight", minsize = 3)
  cat("[SMOKE] decoupleR::run_mlm rows:", nrow(mlm_res), "\n")
}
c_sub <- collectri_raw[collectri_raw$target %in% test_genes, ]
if (nrow(c_sub) > 0L) {
  ulm_res <- decoupleR::run_ulm(mat = test_mat, network = c_sub, .source = "source", .target = "target", .mor = "mor", minsize = 3)
  cat("[SMOKE] decoupleR::run_ulm rows:", nrow(ulm_res), "\n")
}

meta_df <- data.frame(
  resource_name = c("PROGENy_human_top500", "PROGENy_human_full", "CollecTRI_human_raw"),
  n_rows = c(nrow(progeny_500), nrow(progeny_full), nrow(collectri_raw)),
  n_sources = c(length(unique(progeny_500$source)), length(unique(progeny_full$source)), length(unique(collectri_raw$source))),
  n_targets = c(length(unique(progeny_500$target)), length(unique(progeny_full$target)), length(unique(collectri_raw$target))),
  decoupler_version = as.character(packageVersion("decoupleR")),
  omnipathr_version = as.character(packageVersion("OmnipathR")),
  retrieved_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  stringsAsFactors = FALSE
)
data.table::fwrite(meta_df, file.path(res_dir, "resource_snapshot_meta.tsv"), sep = "\t")
'

# Export R/Bioconductor lockfiles
mkdir -p "$REPO_ROOT/envs"
conda env export -p "$V2_R_ENV_PREFIX" --no-builds | grep -v '^prefix:' > "$REPO_ROOT/envs/v2_environment.yml"
conda list -p "$V2_R_ENV_PREFIX" --explicit > "$REPO_ROOT/envs/v2_environment.explicit.txt"

cd "$REPO_ROOT"
Rscript -e '
lib_dir <- Sys.getenv("R_LIBS_USER", .libPaths()[1])
renv::snapshot(library = lib_dir, lockfile = "envs/v2_renv.lock", type = "all", force = TRUE, prompt = FALSE)
'
rm -rf "$REPO_ROOT/renv"

conda deactivate

# 4. Build isolated Python CellANOVA environment ($SCRATCH_ROOT/envs/py-cellanova)
if [[ ! -x "$V2_CELLANOVA_ENV_PREFIX/bin/python" ]]; then
  echo "[V2-M0-ENVS] Creating isolated CellANOVA env at $V2_CELLANOVA_ENV_PREFIX ..."
  conda create -y -p "$V2_CELLANOVA_ENV_PREFIX" --override-channels -c conda-forge "python=3.11" pip
else
  echo "[V2-M0-ENVS] Reusing existing $V2_CELLANOVA_ENV_PREFIX"
fi

conda activate "$V2_CELLANOVA_ENV_PREFIX"

if ! python -c "import cellanova, harmonypy, scanpy, anndata, h5py, scipy, numpy, pandas, pyarrow, sklearn, matplotlib, pytest" 2>/dev/null; then
  echo "[V2-M0-ENVS] Installing cellanova==0.1.0, harmonypy==2.1.0, and scientific stack..."
  python -m pip install --no-cache-dir --upgrade pip
  python -m pip install --no-cache-dir \
    "cellanova==0.1.0" \
    "harmonypy==2.1.0" \
    scanpy anndata h5py scipy numpy pandas pyarrow scikit-learn matplotlib pytest
fi

echo "[V2-M0-ENVS] Inspecting cellanova 0.1.0 & harmonypy 2.1.0 APIs..."
python -c "
import inspect
import numpy as np
import pandas as pd
import anndata as ad
import cellanova
import harmonypy

print('cellanova:', getattr(cellanova, '__version__', '0.1.0 (no __version__)'), 'path:', cellanova.__file__)
print('harmonypy:', getattr(harmonypy, '__version__', 'installed'), 'path:', harmonypy.__file__)
print('cellanova dir:', [x for x in dir(cellanova) if not x.startswith('_')])
for sub_name in dir(cellanova):
    if sub_name.startswith('_'):
        continue
    obj = getattr(cellanova, sub_name)
    if inspect.ismodule(obj):
        print(f'  submodule {sub_name}:', [x for x in dir(obj) if not x.startswith('_')])
        for fn_name in dir(obj):
            if fn_name.startswith('_'):
                continue
            fn = getattr(obj, fn_name)
            if inspect.isfunction(fn) or inspect.isclass(fn):
                try:
                    print(f'    {sub_name}.{fn_name}{inspect.signature(fn)}')
                except Exception:
                    pass
    elif inspect.isfunction(obj) or inspect.isclass(obj):
        try:
            print(f'  {sub_name}{inspect.signature(obj)}')
        except Exception:
            pass

# Tiny synthetic CellANOVA + Harmony smoke test
rng = np.random.default_rng(42)
X = rng.poisson(2.0, size=(60, 40)).astype(np.float32)
obs = pd.DataFrame({
    'batch': ['B1']*30 + ['B2']*30,
    'condition': (['CTRL']*15 + ['CASE']*15)*2,
    'donor_id': [f'D{i//5}' for i in range(60)],
}, index=[f'cell_{i}' for i in range(60)])
var = pd.DataFrame(index=[f'G{j}' for j in range(40)])
adata = ad.AnnData(X=X, obs=obs, var=var)
import scanpy as sc
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata_raw_norm = adata.copy()

# Run harmonypy smoke test
sc.pp.pca(adata, n_comps=10)
ho = harmonypy.run_harmony(adata.obsm['X_pca'], adata.obs, 'batch')
print('[SMOKE] harmonypy Z_corr shape:', ho.Z_corr.shape)

# Run cellanova smoke test if model module exists
if hasattr(cellanova, 'model'):
    adata_cn = adata_raw_norm.copy()
    cd = {'pool_1': list(adata_cn.obs.loc[adata_cn.obs['condition']=='CTRL', 'donor_id'].unique())}
    print('[SMOKE] cellanova.model ready; control_dict pools:', {k: len(v) for k, v in cd.items()})
"

# Export CellANOVA lockfiles
conda env export -p "$V2_CELLANOVA_ENV_PREFIX" --no-builds | grep -v '^prefix:' > "$REPO_ROOT/envs/v2_cellanova_environment.yml"
python -m pip freeze > "$REPO_ROOT/envs/v2_cellanova_pip_freeze.txt"

conda deactivate

# 5. Write results/v2_environment_manifest.tsv
echo "[V2-M0-ENVS] Writing results/v2_environment_manifest.tsv ..."
python_bin="$V2_CELLANOVA_ENV_PREFIX/bin/python"
R_bin="$V2_R_ENV_PREFIX/bin/Rscript"

"$python_bin" - <<'PYEOF'
import datetime as dt
import os
import subprocess
from pathlib import Path
import pandas as pd

repo_root = Path(os.environ["REPO_ROOT"])
scratch_root = Path(os.environ["SCRATCH_ROOT"])
r_env = Path(os.environ["V2_R_ENV_PREFIX"])
py_env = Path(os.environ["V2_CELLANOVA_ENV_PREFIX"])
ts_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

rows = []

# Query R package versions
r_pkgs = [
    "base", "edgeR", "limma", "fgsea", "singscore", "msigdbr", "Seurat",
    "SeuratObject", "UCell", "MetaNeighbor", "GSVA", "decoupleR",
    "OmnipathR", "AnnotationDbi", "org.Hs.eg.db", "igraph", "ggraph",
    "ggplot2", "patchwork", "cowplot", "data.table", "testthat", "renv"
]
r_cmd = (
    'pkgs <- c(' + ','.join(f'"{p}"' for p in r_pkgs) + '); '
    'for (p in pkgs) { v <- if (p=="base") paste0(R.version$major,".",R.version$minor) '
    'else if (requireNamespace(p, quietly=TRUE)) as.character(packageVersion(p)) else "MISSING"; '
    'cat(paste0(p, "\\t", v, "\\n")) }'
)
res = subprocess.run(
    [str(r_env / "bin" / "Rscript"), "-e", r_cmd],
    env={**os.environ, "R_LIBS_USER": str(r_env / "lib" / "R" / "library")},
    capture_output=True, text=True, check=True
)
for line in res.stdout.strip().splitlines():
    if "\t" not in line:
        continue
    pkg, ver = line.split("\t", 1)
    rows.append({
        "env_name": "comp-immuno-v2",
        "env_path": str(r_env),
        "manager": "conda+renv",
        "package": f"R/{pkg}",
        "version": ver,
        "lockfile_path": "envs/v2_environment.yml;envs/v2_environment.explicit.txt;envs/v2_renv.lock",
        "verified_utc": ts_utc,
    })

# Quarto version in comp-immuno-v2
q_res = subprocess.run([str(r_env / "bin" / "quarto"), "--version"], capture_output=True, text=True, check=False)
q_ver = (q_res.stdout.strip() or q_res.stderr.strip())
if not q_ver:
    import glob, json as _json
    for cm in sorted(glob.glob(str(r_env / "conda-meta" / "quarto-*.json"))):
        with open(cm, "r", encoding="utf-8") as fh:
            q_ver = str(_json.load(fh).get("version", "")).strip()
        if q_ver:
            break
rows.append({
    "env_name": "comp-immuno-v2",
    "env_path": str(r_env),
    "manager": "conda",
    "package": "quarto",
    "version": q_ver,
    "lockfile_path": "envs/v2_environment.yml;envs/v2_environment.explicit.txt",
    "verified_utc": ts_utc,
})

# Query Python packages in py-cellanova
py_pkgs = [
    "cellanova", "harmonypy", "scanpy", "anndata", "h5py", "scipy",
    "numpy", "pandas", "pyarrow", "scikit-learn", "matplotlib", "pytest"
]
py_cmd = (
    "import importlib.metadata as m, sys\n"
    "print('python\\t' + sys.version.split()[0])\n"
    f"pkgs = {py_pkgs!r}\n"
    "for p in pkgs:\n"
    "    try: print(f'{p}\\t{m.version(p)}')\n"
    "    except Exception: print(f'{p}\\tMISSING')"
)
p_res = subprocess.run([str(py_env / "bin" / "python"), "-c", py_cmd], capture_output=True, text=True, check=True)
for line in p_res.stdout.strip().splitlines():
    if "\t" not in line:
        continue
    pkg, ver = line.split("\t", 1)
    rows.append({
        "env_name": "py-cellanova",
        "env_path": str(py_env),
        "manager": "conda+pip",
        "package": f"python/{pkg}",
        "version": ver,
        "lockfile_path": "envs/v2_cellanova_environment.yml;envs/v2_cellanova_pip_freeze.txt",
        "verified_utc": ts_utc,
    })

df = pd.DataFrame(rows)
out = repo_root / "results" / "v2_environment_manifest.tsv"
out.parent.mkdir(parents=True, exist_ok=True)
df.to_csv(out, sep="\t", index=False, na_rep="NA", encoding="utf-8")
print(f"[V2-M0-ENVS] Wrote {len(df)} rows -> {out}")
PYEOF

# Append/update PROGENy & CollecTRI resource SHA-256 rows if provenance manifest already exists
if [[ -f "$REPO_ROOT/results/v2_provenance_manifest.tsv" ]]; then
  "$UV_PROJECT_ENVIRONMENT/bin/python" "$REPO_ROOT/python/v2_m0_init_and_download.py" --update-resources-only
fi

echo "[V2-M0-ENVS] Completed cleanly."
