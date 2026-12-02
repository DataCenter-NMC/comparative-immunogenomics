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

## Why This Study Exists

Circulating human blood is the one accessible window into two opposite poles of immune dysregulation: an **acute systemic viral storm** (symptomatic COVID-19) and a **chronic, organ-targeted autoimmune disorder** (treatment-naive relapsing-remitting Multiple Sclerosis). Both leave molecular footprints in peripheral blood mononuclear cells—yet asking how much of that response is shared versus fundamentally opposed turns out to be far harder than placing two UMAPs side by side.

Most comparative single-cell studies reach for shortcuts that look seamless on a figure and quietly break statistical validity underneath. They merge cohorts through batch-correction algorithms and run differential expression on transformed or imputed values. They treat tens of thousands of cells from one patient—or technical 10x sequencing lanes—as independent biological replicates. They compare an underpowered 22-donor cohort against a 104-donor cohort and label the power gap *"disease-specific biology."* Or they project cells across studies and read uncalibrated similarity scores as evidence of novel disease states.

**We stripped away every shortcut.**

1. **Touch nothing in the counts.** Raw integer UMI matrices remain untouched, audited via chunked sparse verification to exact `diff = 0` sum conservation before a single statistical model fits.
2. **Freeze the rules before looking at the answer.** The full analysis protocol ([`PROTOCOL.md`](PROTOCOL.md))—cohort exclusions, covariate formulas, gene-set versions, and classification taxonomy—was committed to Git strictly before any differential expression script or result existed.
3. **Honor biological donors as the unit of inference.** Never individual cells, never 10x technical lanes, and never unrelated batch-paired controls.
4. **Separate cross-cohort auditing from primary inference.** Bidirectional Seurat v5 reference mapping (**M3B**), single-cell `UCell` scoring (**M3C**), and `MetaNeighbor` replicability (**M3D**) evaluate cellular comparability across studies—with query labels strictly blindfolded—without ever contaminating raw-count differential expression.

Through that disciplined lens, the separation is unmistakable. Across two independent laboratories, 10x chemistries, and clinical syndromes, the six canonical circulating immune lineages remain remarkably conserved (`0.907–1.000` `MetaNeighbor` AUROCs; `93.5%–94.7%` zero-leakage bidirectional transfer). Yet the transcriptional programs written onto that conserved cellular scaffold diverge in opposite directions: acute COVID-19 drives a pan-lineage interferon, oxidative phosphorylation, and antigen cross-presentation surge (`17` pathways in statistically supported opposition), whereas treatment-naive female RRMS presents a quiet, focal peripheral profile—converging with COVID-19 only along cell-cycle/proliferation axes (`HALLMARK_E2F_TARGETS`).

*One conserved immune architecture. Two sharply divergent peripheral programs. And an end-to-end auditable blueprint for comparative single-cell immunogenomics.*

---

## Study Architecture & Compute Design

```mermaid
flowchart LR
    M0["M0 · Provenance & Count Integrity<br/>1.15M raw cells · diff = 0 · 192 ADT excised"]
    M1["M1 · Whole-PBMC Pseudobulk<br/>edgeR QL · common fgsea · 10 singscores"]
    M2["M2 · Cell-Type Resolution<br/>6 pops + Other_PBMC · CLR · lineage DE"]
    M3B["M3B · Seurat v5 Mapping<br/>Bidirectional · labels withheld"]
    M3C["M3C · Single-Cell UCell<br/>6 axes · donor-aggregated tests"]
    M3D["M3D · MetaNeighbor<br/>2,838 HVGs · AUROC replicability"]
    M4["M4 · Cross-Disease & Robustness<br/>4-way taxonomy · LODO · S1–S4"]
    M5["M5 · Figures, Report & Audit<br/>Figs 1–5 + 7 Supp · Quarto HTML/PDF"]

    M0 --> M1
    M0 --> M2
    M2 --> M3B
    M2 --> M3C
    M2 --> M3D
    M1 --> M4
    M2 --> M4
    M3C --> M4
    M3B --> M5
    M3D --> M5
    M4 --> M5

    classDef data fill:#f4f6f9,stroke:#1f2937,stroke-width:1.4px,color:#111827
    classDef infer fill:#eef3f9,stroke:#2b4c7e,stroke-width:1.4px,color:#111827
    classDef xcohort fill:#f3eff8,stroke:#6b3fa0,stroke-width:1.4px,color:#111827
    classDef robust fill:#f9eff0,stroke:#9b2c2c,stroke-width:1.4px,color:#111827
    classDef report fill:#edf5f0,stroke:#2f6f4e,stroke-width:1.4px,color:#111827

    class M0 data
    class M1,M2 infer
    class M3B,M3C,M3D xcohort
    class M4 robust
    class M5 report
```

### Infrastructure & Separation of Concerns

| Tier | Location | Scope & Storage Discipline |
|---|---|---|
| **Lean Git Repository** | `/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics` | Tracks source code (`python/`, `R/`, `slurm/`), frozen [`PROTOCOL.md`](PROTOCOL.md), lockfiles (`pyproject.toml`, `uv.lock`, `envs/environment.yml`, `envs/environment.explicit.txt`, `envs/renv.lock`), compact `results/*.tsv`, vector/raster figures (`figures/`), Quarto report (`report/`), [`logs/execution_summary.tsv`](logs/execution_summary.tsv), [`AUDIT.md`](AUDIT.md), and `tests/`. **Zero** raw matrices, `.h5ad`, `.rds`, `.mtx`, `.gz`, or files `>25 MB` tracked. |
| **Isolated Scratch Tier** | `/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics` | Stores SHA-256–verified raw archives (`data/`), sparse milestone intermediates (`intermediates/{m0,m1,m2,m3b,m3c,m3d,m4}/`), isolated Python `uv` environment (`envs/py-uv`), Conda R/Bioconductor/Seurat/Quarto environment (`envs/comp-immuno`), and all caches (`cache/{uv,conda_pkgs,conda_envs,renv,pip,bioconductor,xdg,tmp}/`). |
| **Slurm HPC Compute** | Dartmouth `discovery8` (`account = free`, `partition = standard`) | All substantial jobs run via Slurm sourcing [`slurm/submit_common.sh`](slurm/submit_common.sh) (`8` CPUs, `64 GB` RAM, `6h` walltime, zero GPU) with automated resource accounting appended to [`logs/execution_summary.tsv`](logs/execution_summary.tsv). Login nodes run only lightweight edits, Git, `sbatch`, and unit tests. |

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

---

## Cohorts & Statistical Design

All cohort definitions, exclusions, and linear model formulas were frozen in [`PROTOCOL.md`](PROTOCOL.md) and verified programmatically against raw archives in [`results/m0_cohort_summary.tsv`](results/m0_cohort_summary.tsv) and [`results/m1_model_diagnostics.tsv`](results/m1_model_diagnostics.tsv).

| Cohort (`Accession`) | Arm | Donors (`F / M`) | Median Age (IQR) | Qualifying Cells | Design Formula & Audit Notes |
|---|---|---|---|---|---|
| **COVID-19** (`E-MTAB-10026`) | `COVID` vs `CTRL` *(Primary)* | `81` (`38/43`) vs `23` (`12/11`) | `54.5 (30.0)` vs `44.5 (20.0)` | `459,799` vs `94,008` | `~ 0 + group + sex + age_z + site` (`rank = 6`, `df = 98`); 1 sample/donor; `192` ADT features excluded; `Sanger` (`11/0`) absorbed by `siteSanger` |
| **MS Primary** (`GSE144744`) | `MS2` vs `HI2` *(Primary)* | `11` (`11/0`) vs `11` (`11/0`) | `31.0 (4.5)` vs `32.0 (6.5)` | `62,526` vs `60,280` | `~ 0 + group + age_z + exp_name` (`rank = 8`, `df = 14`); strictly **treatment-naive female RRMS**; `sex` excluded; `26` lanes summed to `22` donors |
| **MS Secondary** (`GSE144744`) | `MS1+MS2` vs `HI1+HI2` *(Sens. `S2`)* | `20` (`15/5`) vs `21` (`16/5`) | `36.0 (9.0)` / `31.0` vs `35.0` / `32.0` | `95,065` vs `99,225` | `~ 0 + group + sex + age_z + exp_name`; `MS1` (`n = 9`) explicitly **previously treated** (never labeled treatment-naive) |
| **Excluded Arms** | `PPMS`, `HI3`, `MS1_nat`, `Non_covid`, `LPS`, `Asymptomatic`, repeats | `66` donors excluded | — | Excluded from primary | Strictly excluded per [`PROTOCOL.md`](PROTOCOL.md) (R1); non-PBMC (`Platelets`, `RBC`, `HSC_erythroid`, `B_malignant`, `PT01`) excluded from denominators |

**Key Design Audits:**
- **Zero-loss lane collapse & UMI conservation**: All `204` `sample_10X` library rows in `GSE144744` collapse to `71` biological samples prior to modeling; dual exact pseudobulk sum conservation (`diff = 0` at both native feature and unique HGNC symbol levels) passed for all `104` COVID-19 and `22` primary MS donors ([`results/m1_pseudobulk_conservation.tsv`](results/m1_pseudobulk_conservation.tsv)).
- **True biological pairing audit (`true_biological_pairing = FALSE`)**: Zero donors overlap between `MS2` and `HI2`; metadata columns `match` and `batch_pair` link unrelated individuals co-processed in the same `exp_name` batch, preventing spurious within-donor paired modeling ([`results/m1_model_diagnostics.tsv`](results/m1_model_diagnostics.tsv)).
- **Site covariate overlap**: In `E-MTAB-10026`, `Cambridge` (`28 COVID / 11 CTRL`) and `Ncl` (`42 COVID / 12 CTRL`) span both arms whereas `Sanger` (`11 COVID / 0 CTRL`) lacks controls; `siteSanger` absorbs the Sanger intercept shift while estimating the disease contrast from `Cambridge + Ncl`, audited against an unadjusted model in Sensitivity `S1`.

---

## Principal Findings

### 1. Whole-PBMC & Cell-Type Transcriptional Asymmetry (M1–M2)

- **Whole-PBMC Pseudobulk DE (`edgeR` QL; not bulk RNA-seq)**: Acute symptomatic COVID-19 (`81 vs 23`) remodels **`5,736 / 15,218`** tested genes at Benjamini–Hochberg `FDR < 0.05` (`2,782` up, `2,954` down; top signals include `GRIP1`, `IGLV3-12`, `MCM10`, `MKI67`, `HJURP`, `CCNA2`), whereas treatment-naive female primary MS (`11 vs 11`) shows focal whole-PBMC signal with **`1 / 13,930`** gene reaching `FDR < 0.05` (`ARHGEF25`, `logFC = -11.42`, `FDR = 0.0195`).
- **Donor-Level `singscore` (10 Prespecified Immune Signatures)**: COVID-19 significantly elevates `B_Cell_Signaling` (`+0.074`, `FDR = 1.64e-05`), `IFN_alpha` (`+0.056`, `FDR = 1.13e-04`), `IFN_gamma` (`+0.030`, `FDR = 9.88e-04`), and `Antigen_Presentation` (`+0.008`, `FDR = 0.014`), while lowering whole-PBMC `Cytotoxicity` (`-0.017`, `FDR = 0.011`) and `T_Cell_Activation` (`-0.006`, `FDR = 0.0055`). No signature reaches `FDR < 0.05` in primary MS (`11 vs 11`). Transcriptional scores reflect pathway enrichment, not direct immune effector function.
- **Relative Composition (`CLR`, `K = 7` including `Other_PBMC`) & Lineage Pseudobulk DE**: Centered log-ratio modeling (`pseudocount +0.5`) identifies a significant **relative** decrease of **Nonclassical Monocytes** in COVID-19 (`lm_clr_est = -1.11`, `FDR = 0.0018`; median proportion `0.82%` vs `2.18%`), with no CLR shift surviving `FDR < 0.05` in primary MS (strongest nominal trend: `Other_PBMC`, `FDR = 0.091`). All `6/6` canonical lineages satisfied eligibility (`≥ 30` cells/donor-cell-type and `≥ 5` donors/group) in both cohorts, yielding `1,632–4,143` DE genes per lineage in COVID-19 (`Classical_Mono`: `4,143`, `Nonclassical_Mono`: `3,903`, `NK`: `2,650`, `CD4_T`: `2,444`, `B`: `1,789`, `CD8_T`: `1,632`) versus `0–5` per lineage in primary MS.

<p align="center">
  <img src="figures/main/fig1_cohort_design_whole_pbmc.png" alt="Figure 1: Cohort design and whole-PBMC pseudobulk transcriptional responses" width="100%" />
</p>

> **Figure 1 | Cohort design and whole-PBMC pseudobulk transcriptional responses.** Verified cohort arms and qualifying PBMC counts (**A**), whole-PBMC `edgeR` quasi-likelihood volcano plots for COVID-19 (**B**) and treatment-naive female primary MS (**C**), common-universe `fgseaMultilevel` NES across `12,005` shared HGNC genes (**D**), and donor-level `singscore` differences across 10 prespecified immune axes (**E**). Vector exports: [PDF](figures/main/fig1_cohort_design_whole_pbmc.pdf) · [SVG](figures/main/fig1_cohort_design_whole_pbmc.svg) · Source tables: [`m1_de_covid.tsv`](results/m1_de_covid.tsv), [`m1_fgsea_covid.tsv`](results/m1_fgsea_covid.tsv), [`m1_singscore_summary.tsv`](results/m1_singscore_summary.tsv).

---

### 2. Cross-Disease 4-Way Classification, LODO Stability & Sensitivities (M4)

Evaluating both diseases strictly on the **`12,005` common tested HGNC genes** and **`70` common pathways** (`50` Hallmark + `20` immune Reactome) avoids conflating asymmetric cohort power (`104` vs `22` donors) with disease specificity:

- **Gene-Level 4-Way Taxonomy**: `0` `supported_shared`, `0` `supported_divergent`, `4,442` `condition_enriched_candidate` (`1,925` same direction, `2,517` opposite direction), and `7,563` `unresolved`. Because significance in COVID-19 versus nonsignificance in primary MS reflects power asymmetry as much as biology, `condition_enriched_candidate` genes are never claimed as disease-specific and `unresolved` genes are never claimed as demonstrated null effects.
- **Pathway-Level 4-Way Taxonomy**: **`17` `supported_divergent`** pathways (significant in opposite directions, including `HALLMARK_INTERFERON_ALPHA_RESPONSE` [COVID `NES = +2.84`, MS `-1.63`], `HALLMARK_INTERFERON_GAMMA_RESPONSE` [`+2.58` vs `-1.94`], `REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION` [`+2.61` vs `-2.17`], `HALLMARK_OXIDATIVE_PHOSPHORYLATION` [`+2.61` vs `-1.84`], `HALLMARK_IL6_JAK_STAT3_SIGNALING` [`+1.48` vs `-1.91`], `HALLMARK_MYC_TARGETS_V1`, `HALLMARK_MTORC1_SIGNALING`, `REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR`) and **`2` `supported_shared`** pathways (`HALLMARK_E2F_TARGETS` [`+3.29` vs `+1.32`] and `HALLMARK_SPERMATOGENESIS` [`+1.82` vs `+1.69`]), alongside `32` `condition_enriched_candidate` and `19` `unresolved` pathways.
- **Targeted Leave-One-Donor-Out (LODO) Stability**: Across all `104` COVID-19 and `22` primary MS LODO folds, strong `singscore` axes and **`9/10` prioritized `fgsea` pathways** exhibited **`0` sign flips** in both diseases; sign flips occurred solely on near-zero signals (e.g., COVID `Inflammatory` `singscore` and `TNFA` `fgsea`).

| Sensitivity | Comparison | Cases / Ctrl | Sig. Genes (`FDR < 0.05`) | Spearman `ρ` vs Primary | Jaccard vs Primary | Key Takeaway |
|---|---|---:|---:|---:|---:|---|
| **S1** | COVID-19 Unadjusted vs Adjusted | `81 / 23` | `4,856` | `0.914` | `0.643` | Core signature robust to covariate adjustment (`Site`/`Sex`/`Age`) |
| **S1** | MS2 Primary Unadjusted vs Adjusted | `11 / 11` | `0` | `0.971` | `0.000` | Rank ordering highly preserved without batch/age adjustment |
| **S2** | Combined RRMS (`MS1+MS2` vs `HI1+HI2`) | `20 / 21` | `0` | `0.683` | `0.000` | Moderate concordance; `MS1` (`n = 9`) reflects prior treatment & sex heterogeneity |
| **S3** | Female-Only COVID-19 vs Female CTRL | `38 / 12` | `2,488` | `0.867` | `0.369` | Divergence from female-only MS2 is not an artifact of male COVID-19 donors |
| **S4** | COVID-19 Mild/Moderate vs CTRL | `53 / 23` | `5,025` | `0.979` | `0.763` | Acute transcriptional program present even in non-severe COVID-19 |
| **S4** | COVID-19 Severe/Critical vs CTRL | `28 / 23` | `4,945` | `0.907` | `0.619` | Conserved core axis amplified across severe/critical presentations |
| **S4** | COVID-19 Severe/Critical vs Mild/Mod | `28 / 53` | `268` | `0.107` | `0.016` | Within-case progression axis resolves `268` severity-associated genes |

<p align="center">
  <img src="figures/main/fig3_cross_disease_sensitivity.png" alt="Figure 3: Cross-disease 4-way classification and mandatory sensitivity analyses" width="100%" />
</p>

> **Figure 3 | Cross-disease concordance, divergence, and mandatory sensitivity analyses (S1–S4).** Common-universe gene `logFC` (**A**) and pathway `fgsea` NES (**B**) 4-way classifications across `12,005` genes and `70` pathways, Spearman `ρ` concordance across all four mandatory full-rank sensitivities (**C**), and `MS2` vs combined `MS1+MS2` (`MS1` previously treated) effect-size hexbin comparison (**D**). Vector exports: [PDF](figures/main/fig3_cross_disease_sensitivity.pdf) · [SVG](figures/main/fig3_cross_disease_sensitivity.svg) · Source tables: [`m4_cross_disease_pathways.tsv`](results/m4_cross_disease_pathways.tsv), [`m4_sensitivity_summary.tsv`](results/m4_sensitivity_summary.tsv).

---

### 3. Cross-Cohort Reference Mapping (M3B), `UCell` Scoring (M3C) & `MetaNeighbor` (M3D)

| Module | Method & Scope | Verified Quantitative Result | Epistemic Boundary |
|---|---|---|---|
| **M3B** | Bidirectional Seurat v5 (`Assay5`, `dims = 1:30`, `14,604` shared HGNC genes; donor-balanced unstratified query sampling with author labels strictly withheld) | `covid_ref_to_ms`: **`93.5%`** (`MS2_vs_HI2`, `bal. acc. = 0.929`, `macro F1 = 0.930`) & **`94.1%`** (`MS1+MS2`, `bal. acc. = 0.933`); reverse `ms_ref_to_covid`: **`94.7%`** (`bal. acc. = 0.929`, `macro F1 = 0.933`); held-out reference benchmarks `97.8%` / `94.6%`; no disease-vs-control `median_pred_score` drop (`all FDR > 0.36`) | Unmatched `Other_PBMC` cells still received score `≥ 0.50` in `>93%` of cases → raw Seurat scores are uncalibrated similarity metrics, never probabilities or evidence of novel cell states |
| **M3C** | Individual-cell `UCell` (`maxRank = 1500`, 6 shared axes on compatible HGNC universe) aggregated strictly to donor-level medians | COVID-19 confirms pan-lineage `Type_I_IFN` (`FDR < 0.0015`) & `Type_II_IFN` (`FDR < 0.0015`, except B cells `FDR = 0.064`), `Classical_Mono` `Type_I_IFN` `+0.068` (`FDR = 1.48e-04`), and `NK` `Cytotoxicity` `+0.031` (`FDR = 0.0066`); primary MS yields `all non-NA FDR ≥ 0.979` | Donors—never individual cells—serve as biological replicates; transcriptional ranks ≠ direct effector function |
| **M3D** | `MetaNeighborUS` (`fast_version = TRUE`, `2,838` recurrent HVGs; `24,123` COVID CTRL vs `14,785` MS HI2 balanced cells) | `status = completed`; matched cross-cohort diagonal AUROCs: `B = 1.000`, `NK = 0.990`, `Nonclassical_Mono = 0.975`, `Classical_Mono = 0.973`, `CD4_T = 0.937`, `CD8_T = 0.907` | Evaluates reference lineage replicability only; zero joint batch-corrected integration (`Harmony`/`scVI`) used in DE |

<p align="center">
  <img src="figures/main/fig5_cross_cohort_mapping_ucell.png" alt="Figure 5: Cross-cohort immune cell annotation transfer, UCell heterogeneity, and MetaNeighbor replicability" width="100%" />
</p>

> **Figure 5 | Cross-cohort immune cell annotation transfer and cellular signature heterogeneity.** Seurat v5 `MapQuery` projection of blind MS query cells onto the fixed COVID-19 healthy control UMAP (**A**), row-normalized bidirectional label-transfer agreement matrices at `score ≥ 0.50` (**B**), donor-level median prediction confidence stratified by `cohort_subset` (**C**), single-cell `UCell` mean scores across populations and cohorts (**D**), spatial localization of myeloid Type I IFN and NK/CD8 Cytotoxicity (**E**), and `MetaNeighbor` cross-cohort AUROC replicability matrix (**F**). Vector exports: [PDF](figures/main/fig5_cross_cohort_mapping_ucell.pdf) · [SVG](figures/main/fig5_cross_cohort_mapping_ucell.svg) · Source tables: [`m3b_mapping_metrics.tsv`](results/m3b_mapping_metrics.tsv), [`m3c_ucell_donor_tests.tsv`](results/m3c_ucell_donor_tests.tsv), [`m3d_metaneighbor_auroc.tsv`](results/m3d_metaneighbor_auroc.tsv).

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
