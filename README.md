<div align="center">

<h1>Comparative Immunogenomics of Acute COVID-19 and Treatment-Naive Multiple Sclerosis</h1>

<p><em>Protocol-governed, donor-resolved PBMC single-cell transcriptomics across <code>E-MTAB-10026</code> and <code>GSE144744</code> — spanning whole-PBMC &amp; lineage pseudobulk (<code>edgeR</code> QL), compositional CLR, bidirectional Seurat v5 reference mapping (<strong>M3B</strong>), individual-cell <code>UCell</code> scoring (<strong>M3C</strong>), and <code>MetaNeighbor</code> replicability (<strong>M3D</strong>).</em></p>

<p>
  <img src="https://img.shields.io/badge/Datasets-E--MTAB--10026%20%C2%B7%20GSE144744-2b4c7e?style=flat-square" alt="Datasets: E-MTAB-10026 and GSE144744" />
  <img src="https://img.shields.io/badge/Protocol-Git--Frozen%20Pre--DE-1f2937?style=flat-square" alt="Protocol: Git-Frozen Pre-DE" />
  <img src="https://img.shields.io/badge/Stack-Python%203.11%20%C2%B7%20R%204.4%20%C2%B7%20Seurat%20v5-6b3fa0?style=flat-square" alt="Stack: Python 3.11, R 4.4, Seurat v5" />
  <img src="https://img.shields.io/badge/Compute-Slurm%20HPC%20%C2%B7%20Dual--Locked%20Envs-2f6f4e?style=flat-square" alt="Compute: Slurm HPC, Dual-Locked Envs" />
  <img src="https://img.shields.io/badge/Verification-27%20Automated%20Tests%20%C2%B7%20Audit%20Trail-9b2c2c?style=flat-square" alt="Verification: 27 Automated Tests and Audit Trail" />
</p>

<p>
  <a href="#tldr">TL;DR</a> &middot;
  <a href="#why-this-study-exists">Motivation</a> &middot;
  <a href="#cohorts--statistical-design">Cohorts &amp; Design</a> &middot;
  <a href="#principal-findings">Findings</a> &middot;
  <a href="#figure--report-atlas">Figure Atlas</a> &middot;
  <a href="#reproducibility--workflow-execution">Reproducibility</a> &middot;
  <a href="#methodological-rigor--non-overclaiming-guardrails">Guardrails</a> &middot;
  <a href="report/report.pdf">Full Report (PDF)</a> &middot;
  <a href="PROTOCOL.md">Protocol</a> &middot;
  <a href="AUDIT.md">Audit Guide</a>
</p>

</div>

---

## TL;DR

> We performed a pre-registered, donor-level comparative single-cell transcriptomic analysis of **676,613 qualifying human PBMCs** across **126 primary biological donors** (`81` acute symptomatic COVID-19 vs `23` unstimulated controls in `E-MTAB-10026`; `11` treatment-naive female RRMS vs `11` female controls in `GSE144744`, plus a `41`-donor `MS1+MS2` secondary sensitivity arm). Despite highly conserved cross-cohort cell-type identity (`93.5%–94.7%` blind bidirectional Seurat v5 transfer agreement; `0.907–1.000` `MetaNeighbor` diagonal AUROCs), peripheral immune transcription diverges sharply: acute COVID-19 drives broad pan-lineage interferon, metabolic, and cross-presentation remodeling (`5,736 / 15,218` DE genes), whereas treatment-naive female RRMS exhibits a focal peripheral signature (`1 / 13,930` gene, `ARHGEF25`) with **17 pathways moving in statistically supported opposition** and only **2 cell-cycle/proliferation-linked pathways** (`HALLMARK_E2F_TARGETS`, `HALLMARK_SPERMATOGENESIS`) shared in direction across `12,005` common tested genes and `70` pathways. Every raw UMI count (`diff = 0` conservation), model diagnostic, sensitivity analysis (`S1–S4`), LODO fold (`104` COVID / `22` MS), vector figure, and Quarto HTML/PDF report is independently auditable from a Git-frozen pre-DE protocol.

### At a Glance

| Dimension | Verified Scale & Result |
|---|---|
| **Data Scale & Count Integrity** | `1,145,071` raw cells audited → `676,613` qualifying PBMCs (`126` primary donors; `748,097` cells / `145` donors incl. secondary MS sensitivity); `192` ADT features excised; `diff = 0` dual UMI sum conservation across all donors |
| **Cross-Disease Signal (`12,005` Shared Genes · `70` Pathways)** | `5,736 / 15,218` DE genes (`2,782` up / `2,954` down, `FDR < 0.05`) in COVID-19 vs `1 / 13,930` (`ARHGEF25`) in primary MS; `17` `supported_divergent` & `2` `supported_shared` pathways; `0` LODO sign flips on `9/10` prioritized pathways |
| **Cross-Cohort Verification (M3B · M3C · M3D)** | `93.5%–94.7%` bidirectional Seurat v5 agreement (`balanced_accuracy = 0.929–0.933`) with strict query-label isolation; `0.907–1.000` `MetaNeighbor` diagonal AUROCs; donor-level `UCell` confirms pan-lineage COVID-19 Type I/II IFN (`FDR < 0.0015`) |
| **Engineering & Reproducibility** | Git-frozen [`PROTOCOL.md`](PROTOCOL.md) committed prior to DE; dual-locked `uv` (Python 3.11) + `Conda`/`renv` (R 4.4.3 / Seurat 5.5.1 / Quarto 1.11.9); `17` tracked Slurm HPC jobs (`3.19` wall-hrs, peak `14.4 GB` RSS); `27` automated tests (`14` `pytest` + `13` `testthat`) |

### Key Highlights

- **Pre-Registered Epistemic Discipline**: Froze statistical design, cohort exclusions, gene sets (`msigdbr 26.1.1`), and cross-disease classification rules in Git ([`PROTOCOL.md`](PROTOCOL.md)) prior to any differential expression execution—programmatically enforced via commit-chronology tests in `pytest`.
- **Zero-Loss Raw-Count Pseudobulk Pipeline**: Engineered chunked `h5py`/sparse count verification (`diff = 0` UMI conservation, `204` MS 10x lanes collapsed to `71` biological samples, zero imputed or batch-corrected inputs) feeding full-rank `edgeR` quasi-likelihood models across whole PBMC and all `6/6` eligible immune lineages.
- **Anti-Fallacy Cross-Disease Architecture**: Eliminated the "significant vs. non-significant = disease-specific" error via a common `12,005`-gene / `70`-pathway 4-way taxonomy, full-cohort leave-one-donor-out stability (`104` COVID / `22` MS folds), and four mandatory sensitivities (`S1–S4`, including female-only COVID-19 and severity stratification).
- **Zero-Leakage Cross-Cohort Validation (M3B–M3D)**: Executed blind bidirectional Seurat v5 reference projection (`14,604` shared HGNC genes), chunked individual-cell `UCell` scoring aggregated strictly to donor replicates, and `MetaNeighbor` replicability—empirically demonstrating why raw Seurat prediction scores (`>93%` ≥ `0.50` on unmatched `Other_PBMC`) are not calibrated probabilities.
- **Publication-Ready HPC Workflow**: Orchestrated `M0–M5` via `Makefile` + Slurm ([`logs/execution_summary.tsv`](logs/execution_summary.tsv)), generating 5 main figures + 7 supplementary suites (`.pdf`, `.svg`, `300 DPI .png`), a self-contained Quarto HTML + `pdflatex` PDF scientific report, and an independent reviewer audit guide ([`AUDIT.md`](AUDIT.md)).

---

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
