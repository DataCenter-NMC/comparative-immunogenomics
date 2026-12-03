# Research Preservation, Archival Inventory, and Backup Plan (`PRESERVATION.md`)

This document records the archival provenance, input-data checksums, software environment versions, scratch intermediate inventory, and persistent-storage backup plan for the finalized **Comparative Immunogenomics** project (*Shared and Distinct Immune Transcriptional Programs in COVID-19 and Multiple Sclerosis*).

---

## 1. Release Provenance and Software Stack

- **Private Repository:** `https://github.com/DataCenter-NMC/comparative-immunogenomics` (visibility: **private**)
- **Accepted Scientific Baseline Commit:** `0847e685124a215f335c741834482cf93d629e0e` (all primary M0–M5 numerical outputs and M6 remediation tables frozen; followed by lightweight editorial/archival closeout commit on `main`)
- **Pinned Software Environments (Tracked Lockfiles):**
  - **Python (`uv` — `pyproject.toml`, `uv.lock`):** `Python 3.12.16`, `anndata`, `scanpy`, `h5py`, `scipy`, `pandas`, `pyarrow`, `pytest 9.2.0`
  - **R / Bioconductor / Quarto (`Conda` + `renv` — `envs/environment.yml`, `envs/environment.explicit.txt`, `envs/renv.lock`):** `R 4.4.3`, `edgeR 4.4.0`, `limma 3.62.1`, `fgsea 1.32.2`, `singscore 1.26.0`, `Seurat 5.5.1`, `UCell 2.10.1`, `MetaNeighbor 1.26.0`, `msigdbr 26.1.1`, `ggplot2`, `patchwork 1.3.2`, `cowplot 1.2.0`, `testthat 3.3.2`, `Quarto 1.11.9`

---

## 2. Input-Data Provenance and SHA-256 Checksums

All six primary input files were retrieved programmatically via `python/m0_download.py` (`fallback_used = FALSE`) and are recorded in `results/provenance_manifest.tsv`. Raw input archives are never redistributed in Git.

| Dataset | Filename | Bytes | SHA-256 Checksum | Source URL |
|---|---|---:|---|---|
| `COVID19_EMTAB10026` | `E-MTAB-10026.idf.txt` | `4,096` | `4e54306ad232022f851d7619587720ea98cf7504466b2ebcf9e534ca4ce16991` | `https://www.ebi.ac.uk/biostudies/files/E-MTAB-10026/E-MTAB-10026.idf.txt` |
| `COVID19_EMTAB10026` | `E-MTAB-10026.sdrf.txt` | `155,174` | `68a27790e45b025f71f445c5ab6dbdc15d5fd74312f8d5366390759ff0580dc5` | `https://www.ebi.ac.uk/biostudies/files/E-MTAB-10026/E-MTAB-10026.sdrf.txt` |
| `COVID19_EMTAB10026` | `covid_portal_210320_with_raw.h5ad` | `7,187,322,881` | `ec48f328f2e884c23376c8aa1f26041e11625762be5c30b0bd0869aa8bb1a334` | `https://www.ebi.ac.uk/biostudies/files/E-MTAB-10026/covid_portal_210320_with_raw.h5ad` |
| `MS_GSE144744` | `GSE144744_metadata_per_sample.csv.gz` | `3,145` | `40d8089e46c2eac8924b36f92a6dfb67622314ceaefabe34aea2e35bb69d64ba` | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144744/suppl/GSE144744_metadata_per_sample.csv.gz` |
| `MS_GSE144744` | `GSE144744_metadata_per_cell.csv.gz` | `13,415,174` | `8736ac0e56cedf6e835c279c0dbfc9f9ece49fa0a1387c96a4b815f57dd3bfda` | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144744/suppl/GSE144744_metadata_per_cell.csv.gz` |
| `MS_GSE144744` | `GSE144744_RNA_counts.tar.gz` | `1,586,974,788` | `c417065accb4dd6a1e9047d5d5e03a7b8fb75ab9af1a7e5e2271f22600521231` | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144744/suppl/GSE144744_RNA_counts.tar.gz` |

---

## 3. Scratch Intermediate Inventory (`$SCRATCH_ROOT`)

Scratch storage (`$SCRATCH_ROOT`, currently `/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/`) is temporary, non-backed-up HPC storage. Its contents fall into three distinct preservation tiers:

### Tier 1 — Compact Figure-Regeneration Essentials (`~11.5 MB`, 12 Files — **High Preservation Priority**)

These exact 12 scratch files (in addition to tracked `results/*.tsv`) are required to re-run `R/m5_figures.R` (`make local_figures`) without reprocessing raw single-cell matrices:

| Intermediate Path (relative to `$SCRATCH_ROOT/intermediates/`) | Size | Consumed By |
|---|---:|---|
| `m1/covid_whole_pbmc_donors.tsv`, `m1/ms_whole_pbmc_donors.tsv` | `19 KB` | Fig. 1c (donor age distributions) |
| `m2/covid_umap_viz.tsv.gz`, `m2/ms_umap_viz.tsv.gz` | `~1.5 MB` | Fig. 2c (harmonized downsampled UMAP landscapes) |
| `m3b/covid_ref_to_ms_ref_umap.tsv.gz`, `m3b/covid_ref_to_ms_query_projected.tsv.gz` | `1.6 MB` | Fig. 4a, 4c (COVID Ref → MS projections & confusion) |
| `m3b/ms_ref_to_covid_ref_umap.tsv.gz`, `m3b/ms_ref_to_covid_query_projected.tsv.gz` | `1.5 MB` | Fig. 4a, 4c (MS HI2 Ref → COVID projections & confusion) |
| `m3c/covid_umap_ucell.tsv.gz`, `m3c/ms_umap_ucell.tsv.gz` | `4.7 MB` | Fig. 5a (single-cell Type I IFN spatial UMAPs) |
| `m6/ms_primary_matched_stratum_de.tsv`, `m6/covid_excl_sanger_de.tsv` | `2.7 MB` | Supp. Fig. `supp_m4_lodo_and_sensitivities` (panels b–c) |

### Tier 2 — Scientifically Important / Expensive Intermediates (`~153 MB` compact / `505 MB` full `intermediates/` — **Recommended Archival Preservation**)

Preserving `intermediates/` enables rapid future sensitivity analyses, custom figure panels, and cell-level `UCell` or pseudobulk re-modeling without re-downloading `16 GB` of raw archives or rerunning the longest Slurm jobs (`M3C UCell`: `25 min`; `M3B Seurat v5`: `15 min`; `M4 LODO`: `9 min`):

| Directory | Total Size | Contents & Scientific Role |
|---|---:|---|
| `intermediates/m0/` | `65 MB` | Harmonized per-cell metadata (`*.parquet`, `*.tsv.gz`), donor metadata, 10x lane tables, HGNC gene maps |
| `intermediates/m1/` | `7.2 MB` | Donor-level raw UMI whole-PBMC count matrices (`covid_whole_pbmc_counts.tsv.gz`, `ms_whole_pbmc_counts.tsv.gz`), donor metadata, raw DE tables |
| `intermediates/m2/` | `15 MB` | Cell-type raw UMI pseudobulk count matrices, donor composition/eligibility tables, UMAP viz exports |
| `intermediates/m3c/` | `40 MB` | Per-cell `UCell` scores (`covid_cell_ucell.tsv.gz` 26 MB, `ms_cell_ucell.tsv.gz` 9.0 MB), UMAP-joined `UCell` tables, gene lists *(avoids rerunning 25-min UCell job)* |
| `intermediates/m4/` | `9.4 MB` | Full gene-level DE and `fgsea` tables for sensitivities S1–S4 |
| `intermediates/m6/` | `7.1 MB` | Full gene-level DE and `fgsea` tables for `limma-voom`, MS matched-stratum (`S5`), and COVID excl. `Sanger` (`S6`) |
| `intermediates/m3d/` | `3.5 KB` | Full `MetaNeighbor` symmetric AUROC matrix |
| `intermediates/m3b/` | `364 MB` | Projected UMAPs & withheld eval labels (`~11 MB`, high value) + sparse `.mtx.gz` reference/query exports (`352 MB`, regenerable from `data/` if space is tight) |

### Tier 3 — Easily Reproducible Archives, Environments, and Caches (**Do NOT Back Up to Limited Home Quota**)

| Directory | Size | Regeneration Path |
|---|---:|---|
| `data/` | `16 GB` | Deterministically re-downloadable with SHA-256 verification via `python/m0_download.py` (`make m0_env_download`) |
| `envs/` | Multi-GB | Rebuildable from tracked `pyproject.toml`, `uv.lock`, `envs/environment.yml`, `envs/environment.explicit.txt`, and `envs/renv.lock` |
| `cache/` | Multi-GB | Disposable `uv`, Conda, `renv`, `pip`, XDG, and `pdf_qa/` raster PNG caches |
| `logs/` | `1.2 MB` | Raw Slurm stdout/stderr; structured resource provenance is already preserved in Git (`logs/execution_summary.tsv`) |

---

## 4. Recommended Persistent-Storage Backup Plan

Observed HPC storage constraints (verified at closeout):
- **Persistent Home (`/dartfs-hpc/rc`):** `50 GB` total quota (`43 GB` used, **`7.9 GB` available**, 85% full).
- **Temporary Scratch (`/dartfs-hpc/scratch`):** High-capacity non-backed-up working space subject to purge policies.

**Recommended low-footprint preservation strategy (no existing files deleted or relocated):**

1. **Code, Protocol, Compact Summaries, Reports, and Vector Figures (`<55 MB`):** Already preserved in the private GitHub repository (`DataCenter-NMC/comparative-immunogenomics`) and persistent home directory.
2. **Release Archives (`releases/v1.0-collaborator-release/`):** Copy the two compact release ZIP archives (`comparative-immunogenomics_collaborator_release_v1.0.zip` and `comparative-immunogenomics_figures_bundle_v1.0.zip`) plus `SHA256SUMS.txt` (~40–50 MB combined) to institutional/lab persistent storage (e.g., lab network share, Dartmouth Research Data Archive, or encrypted cloud backup) alongside sharing with collaborators.
3. **Scientific Intermediates (`153 MB` compact or `505 MB` full):** When ready to archive off scratch, create a single verified tarball of Tier 1 + Tier 2 compact intermediates (excluding `m3b/*.mtx.gz`, `~153 MB`) or full `intermediates/` (`505 MB`) onto institutional/lab persistent storage—do **not** copy `data/` (`16 GB`), `envs/`, or `cache/` into the `50 GB` home quota. Example archival command (run only when authorized):
   ```bash
   tar -czf /path/to/lab-persistent-archive/comp_immuno_intermediates_v1.0.tar.gz \
     -C "$SCRATCH_ROOT" --exclude='intermediates/m3b/*.mtx.gz' intermediates/
   sha256sum /path/to/lab-persistent-archive/comp_immuno_intermediates_v1.0.tar.gz
   ```

---

## 5. Reproduction Quick Reference

```bash
# Configure portable paths
export REPO_ROOT="$(pwd)"
export SCRATCH_ROOT="/path/to/storage/comparative-immunogenomics"

# Rebuild locked environments
UV_PROJECT_ENVIRONMENT="$SCRATCH_ROOT/envs/py-uv" uv sync --frozen
mamba env create -p "$SCRATCH_ROOT/envs/comp-immuno" -f envs/environment.yml

# Verify tracked tables, contracts, and hygiene locally (no raw downloads needed)
COMP_IMMUNO_STRICT=1 make test

# Rebuild reports locally from tracked results/*.tsv and figures/main/*
make local_reports

# Or reproduce full pipeline end-to-end from public archives on Slurm
make m0_uv_sync && make m0_env_download && make m0_verify
make m1 && make m2 && make m3 && make m4 && make m6 && make m5
```

---

## 6. V2.0 Three-Cohort Intermediates & Collaborator Release Archive (`v2.0`)

Under [`V2_PROTOCOL.md`](V2_PROTOCOL.md), all V1.0 baseline inputs, intermediates, and deliverables (`v1.0-release`) remain untouched. V2.0 adds the independent `GSE137143` sorted bulk MS cohort, `K=24` fine MS subclusters, control-pool `CellANOVA` batch integration, donor-level `GSVA`/`PROGENy`/`CollecTRI` models, cross-modality replication, and the `v2.0` collaborator release bundle.

| Tier / Directory | Contents | Storage Location | Retention & Notes |
|---|---|---|---|
| **V2 Raw Public Data (`GSE137143`)** | NCBI GRCh38.p13 gene counts + Series Matrix + GPL + Kim et al. `RSEM` archives (checksum-verified in `results/v2_provenance_manifest.tsv`) | `$SCRATCH_ROOT/data/gse137143/` | Re-downloadable from GEO/NCBI; excluded from Git |
| **V2 Intermediates (`m0`–`m6`)** | Pre-DE marker purity JSON (`m0`), `GSE137143` QC counts (`m1`), `K=24` MS fine pseudobulks/UMAP (`m2`), `CellANOVA`/Harmony `.h5ad` & UMAPs (`m3`), `GSVA` (`m4`), `PROGENy`/`CollecTRI` (`m5`), secondary/CAMERA/meta-LODO synthesis (`m6`) | `$SCRATCH_ROOT/intermediates/v2/{m0..m6}/` | Excluded from Git; compact (`m0..m6` TSV/JSON/RDS + UMAP viz); keep `<1 GB` on scratch |
| **V2 Collaborator Release (`v2.0`)** | `comparative-immunogenomics_collaborator_release_v2.0.zip`, `comparative-immunogenomics_figures_bundle_v2.0.zip`, `RELEASE_GUIDE.md`, `SHA256SUMS.txt` | `$SCRATCH_ROOT/releases/v2.0-collaborator-release/` | Primary working release bundle (~20–30 MB combined) |
| **Persistent Archive Backup (`v2.0`)** | Verified low-footprint mirror of the V2.0 collaborator ZIPs, `RELEASE_GUIDE.md`, and `SHA256SUMS.txt` | `/dartfs-hpc/rc/home/c/f008hzc/archives/comparative-immunogenomics-v2/` | Persistent `/dartfs-hpc/rc` backup fitting safely within remaining home quota |

```bash
# Rebuild V2 release ZIPs + persistent home backup
/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/envs/py-uv/bin/python python/v2_m8_build_release.py

# Verify V1 + V2 test suites strictly
COMP_IMMUNO_STRICT=1 make test
COMP_IMMUNO_STRICT=1 make v2_test
```

---

## 7. V2.1 Remediation Release & Persistent Archive (`v2.1`)

Preserving both `v1.0-collaborator-release` and `v2.0-collaborator-release` untouched, V2.1 adds reconciled donor accounting, exploratory candidate qualification, Slurm-verified `CellANOVA` equivalence & scale-matched IFN tables, redesigned Figures 1–7 + 13 supplementary suites, rewritten collaborator reports, and the `v2.1` release bundle:

| Artifact / Directory | Contents | Storage Location | Retention & Notes |
|---|---|---|---|
| **V2.1 Collaborator Release (`v2.1`)** | `comparative-immunogenomics_collaborator_release_v2.1.zip`, `comparative-immunogenomics_figures_bundle_v2.1.zip`, `RELEASE_GUIDE.md`, `SHA256SUMS.txt` | `$SCRATCH_ROOT/releases/v2.1-collaborator-release/` | Primary collaborator release bundle (~22–26 MB combined) |
| **Persistent Archive Backup (`v2.1`)** | Verified low-footprint mirror of V2.1 collaborator ZIPs, `RELEASE_GUIDE.md`, and `SHA256SUMS.txt` | `/dartfs-hpc/rc/home/c/f008hzc/archives/comparative-immunogenomics-v2.1/` | Persistent `/dartfs-hpc/rc` backup fitting safely within remaining home quota |

```bash
# Rebuild V2.1 release ZIPs + persistent home backup (without overwriting V1 or V2.0)
/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/envs/py-uv/bin/python python/v2_1_build_release.py
```
