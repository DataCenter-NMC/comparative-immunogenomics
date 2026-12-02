# Comparative Immunogenomics: COVID-19 vs. Multiple Sclerosis PBMC scRNA-seq

Comparative immunogenomics workflow comparing human peripheral blood mononuclear cell (PBMC) single-cell RNA-seq responses across acute symptomatic **COVID-19** (Stephenson et al., *Nature Medicine* 2021; ArrayExpress `E-MTAB-10026`) and treatment-naive **Multiple Sclerosis** (Kaufmann et al., *Med* 2021; GEO `GSE144744`), extended with bidirectional Seurat v5 cross-cohort reference mapping (**M3B**), individual-cell `UCell` immune signature scoring (**M3C**), and `MetaNeighbor` cell-type replicability (**M3D**).

## Key Architecture & Storage Principles

- **Lean Git Repository (`/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics`)**: Tracks source scripts (`python/`, `R/`, `slurm/`), `PROTOCOL.md`, environment lockfiles (`pyproject.toml`, `uv.lock`, `envs/environment.yml`, `envs/environment.explicit.txt`, `envs/renv.lock`), compact summary tables (`results/*.tsv`), publication figures (`figures/`), Quarto scientific report (`report/`), Slurm resource logs (`logs/execution_summary.tsv`), `AUDIT.md`, and automated tests (`tests/`). Zero raw matrices, `.h5ad`, `.rds`, `.gz`, or package caches are tracked.
- **Scratch Storage (`/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics`)**: Stores raw datasets (`data/`), sparse intermediates (`intermediates/{m0,m1,m2,m3b,m3c,m3d,m4}/`), the isolated `uv` Python environment (`envs/py-uv`), the isolated Conda R/Bioconductor/Seurat/UCell/MetaNeighbor/Quarto environment (`envs/comp-immuno`), and all caches (`cache/{uv,conda_pkgs,conda_envs,renv,pip,bioconductor,xdg,tmp}/`).
- **Slurm Compute (`discovery8`, account `free`, partition `standard`)**: All substantial compute jobs run via Slurm sourcing `slurm/submit_common.sh` (8 CPUs, 64 GB RAM, 6h walltime, no GPU) and logging metrics to `logs/execution_summary.tsv`.

## Hierarchical Figure & Report Layout

- **Main Figures (`figures/main/`)** (exported in `.pdf`, `.svg`, and `300 DPI .png`):
  - `fig1_cohort_design_whole_pbmc.{pdf,svg,png}` — Cohort design, whole-PBMC `edgeR` QL volcanoes, common-universe `fgsea`, and donor `singscore`.
  - `fig2_composition_celltype_de.{pdf,svg,png}` — Downsampled COVID-19 & MS UMAPs, canonical marker dotplot, 7-population CLR composition, and cell-type pseudobulk DE/`fgsea`.
  - `fig3_cross_disease_sensitivity.{pdf,svg,png}` — Common-universe gene & pathway 4-way classification plus all 4 mandatory sensitivity analyses (`S1`–`S4`).
  - `fig4_lodo_pathway_concordance.{pdf,svg,png}` — Targeted LODO stability (`104` COVID / `22` MS folds) & multi-level `UCell`/pseudobulk concordance.
  - `fig5_cross_cohort_mapping_ucell.{pdf,svg,png}` — *Cross-Cohort Immune Cell Annotation Transfer and Cellular Signature Heterogeneity* (M3B reference projection & agreement, donor confidence by `cohort_subset`, M3C `UCell` heatmap & feature UMAPs, M3D `MetaNeighbor` AUROC).
- **Supplementary Figures (`figures/supplementary/<topic>/`)** (zero flat files in `figures/` or `figures/supplementary/`):
  - `qc/`, `whole_pbmc/`, `single_cell/`, `reference_mapping/`, `ucell/`, `cross_disease/`, `robustness/`.
- **Scientific Report**: `report/report.qmd` $\rightarrow$ `report/report.html` (self-contained) and `report/report.pdf` (`xelatex`).

## Cohorts & Key Analytical Findings

| Cohort | Arm | Donors (F/M) | Qualifying Cells | Role |
|---|---|---|---|---|
| **COVID-19 (`E-MTAB-10026`)** | `COVID` vs `CTRL` | `81` vs `23` (`38F/43M` vs `12F/11M`) | `459,799` vs `94,008` | Primary COVID-19 (1 sample/donor; `192` ADT features excluded) |
| **MS (`GSE144744`)** | `MS2` vs `HI2` | `11` vs `11` (`11F/0M` vs `11F/0M`) | `62,526` vs `60,280` | **Primary MS** (strictly treatment-naive female RRMS; sex excluded) |
| **MS Secondary (`GSE144744`)** | `MS1+MS2` vs `HI1+HI2` | `20` vs `21` | `95,065` vs `99,225` | Sensitivity S2 (`MS1` explicitly previously treated) |
| **Excluded Arms** | `PPMS`, `HI3`, `MS1_nat`, `Non_covid`, `LPS`, `Asymptomatic` | — | — | Excluded per `PROTOCOL.md` / R1 |

- **Whole-PBMC & Cell-Type DE (`edgeR` QL)**: `5,736 / 15,218` DE genes in COVID-19 (`FDR < 0.05`) vs `1 / 13,930` (`ARHGEF25`) in primary MS (`11 vs 11`). Across `12,005` common tested genes and `70` pathways, `17` pathways are `supported_divergent` (IFN-$\alpha$/$\gamma$, cross-presentation, OXPHOS, IL-6/JAK/STAT3) and `2` are `supported_shared` (`HALLMARK_E2F_TARGETS`, `HALLMARK_SPERMATOGENESIS`).
- **M3B Reference Mapping (Seurat v5)**: Bidirectional transfer (`covid_ref_to_ms` & `ms_ref_to_covid`) with strict query-label isolation achieved `93.5%–94.7%` accepted agreement (`balanced_accuracy = 0.929–0.933`) across the 6 major populations, with no significant disease-vs-control prediction confidence drop (`all FDR > 0.36`).
- **M3C `UCell` & M3D `MetaNeighbor`**: Donor-level `UCell` tests confirm multi-lineage `Type_I_IFN` and `Type_II_IFN` elevation in COVID-19 (`FDR < 0.0015`); `MetaNeighbor` (`completed`) yields matched cross-cohort diagonal AUROCs of `0.907–1.000`.

## Reproducible Workflow Commands

```bash
# 1. Environment setup & data verification (M0)
make m0_uv_sync        # Lock & sync Python uv environment on scratch
make m0_env_download   # Build R/Quarto Conda env on scratch & download datasets
make m0_verify         # Verify raw UMI counts, RNA-only filter, lane aggregation, cohorts

# 2. Primary inferential pipeline (M1-M2)
make m1                # Parallel COVID + MS whole-PBMC DE/singscore + common-universe fgsea
make m2                # Parallel COVID + MS 6-pop+Other_PBMC composition/DE + barrier fgsea

# 3. Supplementary cross-cohort modules (M3B, M3C, M3D) & cross-disease/sensitivity (M4)
make m3                # Submit M3B (Seurat v5), M3C (UCell), and M3D (MetaNeighbor)
make m4                # Cross-disease 4-way classification, LODO, and 4 sensitivity analyses

# 4. Figures, Quarto HTML+PDF report & full reproducibility tests (M5)
make m5                # Generate Figures 1-5 + supplementary figures + report.html & report.pdf
make test              # Run pytest (uv) and testthat (comp-immuno) suites
```

## Audit & Non-Overclaiming Guardrails

See `AUDIT.md` for step-by-step independent verification commands covering Git protocol precedence, count conservation (`diff = 0`), design-matrix rank/estimability, M3B zero label leakage, M3C donor-level independence, and figure-to-table traceability. All results are observational and hypothesis-generating; no external validation, clinical utility, causal claims, or validated biomarkers are inferred.
