# Comparative Immunogenomics: COVID-19 vs. Multiple Sclerosis PBMC scRNA-seq

Comparative analysis of human peripheral blood mononuclear cell (PBMC) single-cell RNA-seq responses across acute symptomatic **COVID-19** (Stephenson et al., *Nature Medicine* 2021; `E-MTAB-10026`) and **Multiple Sclerosis** (Kaufmann et al., *Med* 2021; `GSE144744`), including cross-cohort Seurat v5 reference mapping (M3B), individual-cell `UCell` immune signature scoring (M3C), and optional `MetaNeighbor` replicability analysis (M3D).

## Key Design & Storage Principles

- **Lean Git Repository (`/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics`)**: Tracks code, `PROTOCOL.md`, environment lockfiles (`envs/`), compact summary TSVs (`results/*.tsv`), publication figures (`figures/`), Quarto report (`report/`), execution logs (`logs/execution_summary.tsv`), and automated tests (`tests/`). No raw matrices, `.h5ad`, `.rds`, `.gz`, or package caches are committed.
- **Scratch Storage (`/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics`)**: Stores all raw datasets (`data/`), sparse intermediates (`intermediates/`), the isolated `uv` Python environment (`envs/py-uv`), the isolated Conda R/Quarto environment (`envs/comp-immuno`), and all `uv`/Conda/renv/pip/Bioconductor/XDG/tmp caches (`cache/`).
- **Slurm Compute (`discovery8`, account `free`, partition `standard`)**: All environment builds, dataset downloads, matrix integrity verification, pseudobulk DE, pathway enrichment, reference mapping, `UCell` scoring, and figure/report rendering run via Slurm using `slurm/submit_common.sh`.
- **Figure Organization**: Main publication figures are organized under `figures/main/fig1_*..fig5_*` and supplementary/diagnostic figures under `figures/supplementary/<topic>/`.

## Cohorts & Analytical Workflow

- **M0 (Environment, Provenance & Count Integrity)**: Build scratch environment, download `E-MTAB-10026` and `GSE144744`, verify raw nonnegative integer UMI counts, RNA-only (`Gene Expression`) filtering, barcode/metadata correspondence, technical lane structure, and freeze verified cohort rules in `PROTOCOL.md`.
- **M1 (Whole-PBMC Pseudobulk DE, Common-Universe `fgsea`, Donor `singscore`)**: Donor-level `edgeR` quasi-likelihood DE, post-DE common tested universe `fgseaMultilevel`, and 10 prespecified donor-level `singscore` immune signatures.
- **M2 (Annotation Verification, Composition/CLR, Cell-Type Pseudobulk)**: 6 major immune populations (`CD4_T`, `CD8_T`, `B`, `NK`, `Classical_Mono`, `Nonclassical_Mono`) + `Other_PBMC`, canonical marker verification, CLR composition tests, and eligible donor-by-cell-type pseudobulk DE & `fgsea`.
- **M3B/M3C/M3D (Cross-Cohort Mapping, `UCell` Scoring, Optional `MetaNeighbor`)**: Seurat v5 label transfer with strict query label isolation and held-out reference evaluation; chunked donor-independent `UCell` scoring across 6 immune axes; optional `MetaNeighbor` AUROC similarity.
- **M4 (Cross-Disease Comparison, LODO, 4 Sensitivity Analyses)**: 4-way gene/pathway classification on common tested universes, targeted LODO stability checks, and all 4 mandatory sensitivity analyses.
- **M5 (Figures 1–5, Quarto Report, Audit & Reproducibility Tests)**: Publication-quality figures (PDF/SVG + PNG), self-contained HTML + PDF Quarto report, `AUDIT.md`, and `make test`.

## Quick Commands

```bash
make m0_env_download   # Submit M0 Slurm R/Quarto Conda env build + data download
make m0_uv_sync        # Submit M0 Slurm uv Python env lock & sync on scratch
make m0_verify         # Submit M0 Slurm integrity & cohort verification
make m1                # Submit M1 COVID + MS parallel DE + barrier fgsea
make m2                # Submit M2 COVID + MS parallel sc prep/DE + barrier fgsea
make m3                # Submit M3B (Seurat v5), M3C (UCell), M3D (MetaNeighbor)
make m4                # Submit M4 cross-disease, LODO, and sensitivity analyses
make m5                # Submit M5 figures 1-5 and Quarto HTML+PDF report
make test              # Run pytest and testthat reproducibility suite
```
