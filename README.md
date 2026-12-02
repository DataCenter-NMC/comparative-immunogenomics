<div align="center">

<h1>Comparative Immunogenomics of Acute COVID-19 and Treatment-Naive Multiple Sclerosis</h1>

<p><em>A pre-registered, donor-resolved single-cell transcriptomic comparison of human peripheral blood mononuclear cells across acute symptomatic COVID-19 (E-MTAB-10026) and treatment-naive relapsing-remitting multiple sclerosis (GSE144744).</em></p>

<p>
  <img src="https://img.shields.io/badge/Datasets-E--MTAB--10026%20%C2%B7%20GSE144744-2b4c7e?style=flat-square" alt="Datasets: E-MTAB-10026 and GSE144744" />
  <img src="https://img.shields.io/badge/Protocol-Git--Frozen%20Pre--DE-1f2937?style=flat-square" alt="Protocol: Git-Frozen Pre-DE" />
  <img src="https://img.shields.io/badge/Stack-Python%203.11%20%C2%B7%20R%204.4%20%C2%B7%20Seurat%20v5-6b3fa0?style=flat-square" alt="Stack: Python 3.11, R 4.4, Seurat v5" />
  <img src="https://img.shields.io/badge/Compute-Slurm%20HPC%20%C2%B7%20Dual--Locked%20Envs-2f6f4e?style=flat-square" alt="Compute: Slurm HPC, Dual-Locked Envs" />
  <img src="https://img.shields.io/badge/Verification-Automated%20Tests%20%C2%B7%20Audit%20Trail-9b2c2c?style=flat-square" alt="Verification: Automated Tests and Audit Trail" />
</p>

<p>
  <a href="#summary-tldr">Summary</a> &middot;
  <a href="#why-this-study-exists">Motivation</a> &middot;
  <a href="#study-design-and-cohorts">Study Design</a> &middot;
  <a href="#principal-findings">Findings</a> &middot;
  <a href="#setup--quick-start-guide">Quick Start</a> &middot;
  <a href="#figure--report-atlas">Figure Atlas</a> &middot;
  <a href="#workflow-architecture--reproducibility">Architecture</a> &middot;
  <a href="#methodological-rigor--non-overclaiming-guardrails">Guardrails</a> &middot;
  <a href="report/report.pdf">Full Report (PDF)</a> &middot;
  <a href="PROTOCOL.md">Protocol</a> &middot;
  <a href="AUDIT.md">Audit Guide</a>
</p>

</div>

---

## Summary (TL;DR)

> We performed a pre-registered, donor-level comparative single-cell transcriptomic analysis of **676,613 qualifying human peripheral blood mononuclear cells (PBMCs)** across **126 primary biological donors** (81 acute symptomatic COVID-19 patients versus 23 unstimulated healthy controls in E-MTAB-10026; 11 treatment-naive female relapsing-remitting multiple sclerosis [RRMS] patients versus 11 matched female healthy controls in GSE144744, alongside a 41-donor combined RRMS sensitivity cohort). Across independent laboratories and sequencing chemistries, the six canonical circulating immune lineages remain highly conserved (93.5–94.7% blind bidirectional Seurat v5 label-transfer agreement; MetaNeighbor diagonal AUROCs of 0.907–1.000). Yet peripheral transcriptional programs diverge markedly: acute COVID-19 induces broad pan-lineage interferon, metabolic, and antigen cross-presentation remodeling (5,736 of 15,218 tested genes at FDR < 0.05), whereas treatment-naive female RRMS displays a quiet peripheral profile (one gene reaching FDR < 0.05, *ARHGEF25*, driven entirely by two healthy controls in a single processing batch), yielding **17 pathways with bidirectionally supported divergence** and only **two cell-cycle-linked sets** (E2F targets and a curated spermatogenesis gene set) shared in direction across 12,005 common genes and 70 curated pathways, with correlation-aware CAMERA sensitivity confirming directional concordance while attenuating formal significance.

### At a Glance

| Dimension | Verified Scale and Key Result |
|---|---|
| **Cohort Scale and Data Integrity** | 1,145,071 raw cells audited into 676,613 qualifying PBMCs across 126 primary biological donors (748,097 cells and 145 donors including the combined RRMS sensitivity arm); 192 antibody-derived tag features excised; exact zero-discrepancy count conservation across all donors |
| **Peripheral Transcriptional Asymmetry** | 5,736 of 15,218 differentially expressed genes (2,782 upregulated, 2,954 downregulated; FDR < 0.05) in acute COVID-19 versus 1 of 13,930 (*ARHGEF25*, a two-donor control outlier) in primary RRMS; 17 bidirectionally divergent and 2 shared pathways across 12,005 common genes and 70 pathways (method-sensitive under empirical inter-gene correlation) |
| **Cross-Cohort Cellular Replicability** | 93.5–94.7% blind bidirectional Seurat v5 transfer agreement across the six major lineages (balanced accuracy 0.929–0.933) with zero query-label leakage; MetaNeighbor diagonal AUROCs of 0.907–1.000; donor-level single-cell scoring confirms pan-lineage COVID-19 type I and II interferon induction (FDR < 0.0015) |
| **Reproducibility and Auditability** | Git-frozen analysis protocol ([PROTOCOL.md](PROTOCOL.md)) committed prior to differential expression; dual-locked Python and R/Bioconductor/Quarto environments; 20 tracked Slurm HPC runs (3.31 cumulative wall-hours, peak 14.43 GB RSS); automated contract tests and an independent audit guide ([AUDIT.md](AUDIT.md)) |

### Key Highlights

- **Pre-Registered Analytical Governance**: Froze cohort eligibility criteria, covariate models, versioned gene-set definitions, and cross-disease classification rules in Git ([PROTOCOL.md](PROTOCOL.md)) strictly before executing any differential expression analysis, enforced programmatically by commit-chronology tests.
- **Zero-Loss Raw-Count Pseudobulk Modeling**: Verified integer unique molecular identifier (UMI) matrices via chunked sparse processing (exact zero-discrepancy sum conservation, 204 multiple sclerosis sequencing libraries collapsed to 71 biological samples, zero imputed or batch-corrected counts) feeding full-rank quasi-likelihood negative binomial models across whole PBMC and all six eligible immune lineages.
- **Anti-Fallacy Cross-Disease Architecture**: Prevented the "significant versus nonsignificant equals disease-specific" error through a common 12,005-gene and 70-pathway four-way taxonomy, correlation-aware competitive pathway testing (CAMERA), full-cohort leave-one-donor-out stability (104 COVID-19 and 22 MS folds), and six cohort and model sensitivity analyses.
- **Zero-Leakage Cross-Cohort Validation**: Executed blind bidirectional Seurat v5 reference projection across 14,604 shared genes, chunked single-cell UCell signature scoring aggregated strictly to donor replicates, and MetaNeighbor lineage replicability, empirically demonstrating why raw transfer scores (>93% scoring ≥ 0.50 on unsupported PBMC subsets) are uncalibrated similarity metrics rather than probabilities.
- **End-to-End Auditable HPC Workflow**: Orchestrated every stage from raw download provenance through publication vector figures (PDF, SVG, 300 DPI PNG), a compiled Quarto HTML and PDF manuscript, and an independent reviewer verification guide ([AUDIT.md](AUDIT.md)).

---

## Why This Study Exists

Circulating human blood is the one accessible window into two opposite poles of immune dysregulation: an **acute systemic viral storm** (symptomatic COVID-19) and a **chronic, organ-targeted autoimmune disorder** (treatment-naive relapsing-remitting multiple sclerosis). Both leave molecular footprints in peripheral blood mononuclear cells, yet asking how much of that response is shared versus fundamentally opposed turns out to be far harder than placing two embeddings side by side.

Most comparative single-cell studies reach for shortcuts that look seamless on a figure and quietly break statistical validity underneath. They merge cohorts through batch-correction algorithms and run differential expression on transformed or imputed values. They treat tens of thousands of cells from one patient, or technical sequencing lanes, as independent biological replicates. They compare an underpowered 22-donor cohort against a 104-donor cohort and label the power gap *"disease-specific biology."* Or they project cells across studies and read uncalibrated similarity scores as evidence of novel disease states.

**We stripped away every shortcut.**

1. **Touch nothing in the counts.** Raw integer UMI matrices remain untouched, audited via chunked sparse verification to exact zero-discrepancy sum conservation before a single statistical model fits.
2. **Freeze the rules before looking at the answer.** The complete analysis protocol ([PROTOCOL.md](PROTOCOL.md)), covering cohort exclusions, covariate specifications, gene-set versions, and classification criteria, was committed to Git strictly before any differential expression script or result existed.
3. **Honor biological donors as the unit of inference.** Never individual cells, never technical sequencing lanes, and never unrelated batch-paired controls.
4. **Separate cross-cohort auditing from primary inference.** Bidirectional Seurat v5 reference mapping, single-cell UCell scoring, and MetaNeighbor replicability evaluate cellular comparability across studies (with query labels strictly blindfolded) without ever contaminating raw-count differential expression.

Through that disciplined lens, the separation is unmistakable. Across two independent laboratories, sequencing chemistries, and clinical syndromes, the six canonical circulating immune lineages remain remarkably conserved (MetaNeighbor diagonal AUROCs of 0.907–1.000; 93.5–94.7% zero-leakage bidirectional transfer). Yet the transcriptional programs written onto that conserved cellular scaffold diverge in opposite directions: acute COVID-19 drives a pan-lineage interferon, oxidative phosphorylation, and antigen cross-presentation surge (17 pathways in bidirectionally supported opposition under rank-based enrichment), whereas treatment-naive female RRMS presents a quiet peripheral profile, converging with COVID-19 only along cell-cycle proliferation programs (E2F targets).

*One conserved immune architecture. Two sharply divergent peripheral programs. And an end-to-end auditable blueprint for comparative single-cell immunogenomics.*

---

## Study Design and Cohorts

All cohort inclusion criteria, exclusions, and donor-level linear model specifications were pre-registered in [PROTOCOL.md](PROTOCOL.md) and audited programmatically against raw archives in [results/m0_cohort_summary.tsv](results/m0_cohort_summary.tsv) and [results/m1_model_diagnostics.tsv](results/m1_model_diagnostics.tsv).

| Cohort (Accession) | Comparison Arm | Biological Donors (F / M) | Median Age in Years (IQR) | Qualifying PBMCs | Linear Model Covariates and Design Audit |
|---|---|---|---:|---:|---|
| **COVID-19** (E-MTAB-10026) | Acute symptomatic COVID-19 vs. unstimulated healthy controls *(Primary)* | 81 (38 / 43) vs. 23 (12 / 11) | 54.5 (30.0) vs. 44.5 (20.0) | 459,799 vs. 94,008 | Adjusted for sex, standardized age, and recruitment site (rank 6, 98 residual df); one sample per donor; 192 antibody-derived tag features excluded |
| **Multiple Sclerosis Primary** (GSE144744) | Treatment-naive female RRMS (MS2) vs. matched female healthy controls (HI2) *(Primary)* | 11 (11 / 0) vs. 11 (11 / 0) | 31.0 (4.5) vs. 32.0 (6.5) | 62,526 vs. 60,280 | Adjusted for standardized age and experimental processing batch (rank 8, 14 residual df); strictly **treatment-naive female RRMS**; sex omitted; 26 sequencing lanes summed across 22 donors |
| **Multiple Sclerosis Secondary** (GSE144744) | Combined RRMS (MS1 + MS2) vs. healthy controls (HI1 + HI2) *(Sensitivity S2)* | 20 (15 / 5) vs. 21 (16 / 5) | 36.0 (9.0) / 31.0 vs. 35.0 / 32.0 | 95,065 vs. 99,225 | Adjusted for sex, standardized age, and processing batch; MS1 (*n* = 9) explicitly **previously treated** (never described as treatment-naive) |
| **Excluded Arms** | Primary progressive MS, post-natalizumab MS, non-COVID illnesses, LPS-stimulated controls, asymptomatic cases, longitudinal repeats | 66 donors excluded | — | Excluded from primary | Strictly excluded per pre-registered scope; non-PBMC populations (platelets, erythrocytes, hematopoietic progenitors, malignant B cells) excluded from denominators |

**Key Design Audits:**
- **Zero-loss lane collapse and UMI conservation**: All 204 sequencing library rows in GSE144744 were collapsed to 71 biological samples prior to modeling; dual exact count conservation between single-cell UMI matrices and donor pseudobulk profiles passed with zero discrepancy for all 104 COVID-19 and 22 primary MS donors ([results/m1_pseudobulk_conservation.tsv](results/m1_pseudobulk_conservation.tsv)).
- **Biological pairing verification**: Zero donors overlap between primary MS cases and controls; metadata pairing labels link distinct, unrelated age- and sex-matched individuals co-processed in the same experimental batch rather than repeated within-donor measurements, preventing spurious paired modeling ([results/m1_model_diagnostics.tsv](results/m1_model_diagnostics.tsv), [results/m6_ms_matched_stratum_audit.tsv](results/m6_ms_matched_stratum_audit.tsv)).
- **Recruitment-site overlap and metadata provenance**: In E-MTAB-10026, two sites (Cambridge: 28 cases, 11 controls; Newcastle: 42 cases, 12 controls) span both arms, whereas the Sanger site (11 cases, 0 controls) lacks controls; its site-specific intercept absorbs the Sanger offset while estimating the disease contrast from Cambridge and Newcastle, independently verified by an excluding-Sanger sensitivity analysis. An upstream two-sample sequence-pool prefix transposition between the portal expression matrix and the ArrayExpress SDRF table was audited and confirmed to have zero impact on covariates or expression values ([results/m6_sdrf_sample_audit.tsv](results/m6_sdrf_sample_audit.tsv)).

---

## Principal Findings

### 1. Whole-PBMC and Lineage-Resolved Transcriptional Asymmetry

- **Whole-PBMC Pseudobulk Differential Expression** *(donor-aggregated single-cell UMI counts, not bulk RNA-seq)*: Acute symptomatic COVID-19 (*n* = 81 versus 23) broadly remodels peripheral blood transcription, with **5,736 of 15,218** tested genes reaching Benjamini–Hochberg FDR < 0.05 (2,782 upregulated and 2,954 downregulated; top signals include *GRIP1*, *IGLV3-12*, *MCM10*, *MKI67*, *HJURP*, and *CCNA2*). In contrast, treatment-naive female RRMS (*n* = 11 versus 11) shows minimal whole-PBMC differential expression, with **1 of 13,930** tested genes reaching FDR < 0.05 (*ARHGEF25*, log₂ fold change = −11.42, FDR = 0.0195). A targeted influence audit ([results/m6_arhgef25_influence.tsv](results/m6_arhgef25_influence.tsv)) confirmed that *ARHGEF25* expression arises exclusively from two healthy control donors in a single experimental batch (zero counts in all 11 MS cases and the other 9 controls); removing either control causes the gene to fail expression filtering, and linear modeling with limma-voom yields FDR = 0.445.
- **Donor-Level Immune Signature Scoring**: Across ten prespecified immune signatures (singscore), acute COVID-19 significantly elevates B cell receptor signaling (+0.074, FDR = 1.64 × 10⁻⁵), interferon-α (+0.056, FDR = 1.13 × 10⁻⁴), interferon-γ (+0.030, FDR = 9.88 × 10⁻⁴), and antigen presentation (+0.008, FDR = 0.014), while decreasing whole-PBMC cytotoxicity (−0.017, FDR = 0.011) and T cell receptor signaling (−0.006, FDR = 0.0055). No donor signature reaches FDR < 0.05 in primary MS. Covariate-adjusted ordinary least-squares models ([results/m6_signature_adjusted_models.tsv](results/m6_signature_adjusted_models.tsv)) corroborate interferon-α and interferon-γ elevation in COVID-19. Transcriptional scores reflect pathway enrichment rather than direct immune effector function.
- **Relative PBMC Composition and Lineage-Resolved Differential Expression**: Centered log-ratio (CLR) compositional modeling across seven mutually exclusive PBMC compartments (six canonical lineages plus remaining PBMC populations) identifies a significant **relative** depletion of nonclassical monocytes in acute COVID-19 (adjusted CLR estimate = −1.11, FDR = 0.0018; median proportion 0.82% versus 2.18%), whereas primary MS exhibits no relative compositional shift surviving FDR < 0.05 (strongest nominal trend in remaining PBMC populations, FDR = 0.091). All six canonical lineages satisfied donor eligibility thresholds (at least 30 qualifying cells per donor-lineage and at least 5 eligible donors per group) in both cohorts, resolving 1,632–4,143 differentially expressed genes per lineage in COVID-19 (classical monocytes: 4,143; nonclassical monocytes: 3,903; natural killer [NK] cells: 2,650; CD4⁺ T cells: 2,444; B cells: 1,789; CD8⁺ T cells: 1,632) versus 0–5 genes per lineage in primary MS.

<p align="center">
  <img src="figures/main/fig2_global_celltype_responses.png" alt="Figure 2: Global whole-PBMC differential expression, harmonized landscapes, relative composition, and lineage responses" width="100%" />
</p>

> **Figure 2 | Global whole-PBMC differential expression, harmonized cellular landscapes, relative composition, and lineage-resolved responses.** Whole-PBMC quasi-likelihood differential expression volcano plots for acute COVID-19 (**a**) and treatment-naive female primary MS, highlighting the two-donor *ARHGEF25* control outlier (**b**); harmonized downsampled UMAP landscapes across six canonical immune lineages plus remaining PBMC populations (**c**); donor-level relative PBMC proportions with adjusted CLR significance (**d**); and lineage-level differentially expressed gene counts across all six eligible populations (**e**). Vector exports: [PDF](figures/main/fig2_global_celltype_responses.pdf) · [SVG](figures/main/fig2_global_celltype_responses.svg) · Source tables: [results/m1_de_covid.tsv](results/m1_de_covid.tsv), [results/m2_composition_clr_tests.tsv](results/m2_composition_clr_tests.tsv), [results/m2_celltype_de_covid.tsv](results/m2_celltype_de_covid.tsv).

---

### 2. Cross-Disease Pathway Divergence, Correlation-Aware Checks, and Sensitivity Analyses

Restricting cross-disease comparison strictly to the **12,005 common tested human genes** and **70 curated pathways** (50 MSigDB Hallmark and 20 immune Reactome sets) prevents confounding asymmetric cohort power (104 versus 22 donors) with biological disease specificity:

- **Gene-Level Four-Way Taxonomy**: Zero genes achieve bidirectional statistical support in either shared or opposite directions; 4,442 genes fall into single-cohort candidate signals (1,925 concordant and 2,517 discordant in direction), and 7,563 remain unresolved. Single-cohort candidates are never interpreted as disease-specific, and unresolved genes are never interpreted as demonstrated null effects.
- **Pathway-Level Divergence and Correlation-Aware Sensitivity**: Under rank-based gene set enrichment (fgsea), **17 pathways display bidirectionally supported divergence**, with positive enrichment in COVID-19 and negative enrichment in primary MS across interferon-α response (NES = +2.84 versus −1.63), interferon-γ response (+2.58 versus −1.94), antigen processing and cross-presentation (+2.61 versus −2.17), oxidative phosphorylation (+2.61 versus −1.84), IL-6/JAK/STAT3 signaling (+1.48 versus −1.91), MYC targets, mTORC1 signaling, and B cell receptor signaling. Only **2 cell-cycle-linked pathways display concordantly supported shared enrichment**: E2F targets (NES = +3.29 versus +1.32) and a curated spermatogenesis gene set (+1.82 versus +1.69), alongside 32 single-cohort candidates and 19 unresolved sets. Crucially, correlation-aware competitive testing (CAMERA on limma-voom; [results/m6_camera_prioritized_summary.tsv](results/m6_camera_prioritized_summary.tsv)) preserves directional agreement across prioritized pathways, yet empirical inter-gene correlation estimation (*r* = 0.03–0.45) attenuates formal significance (0 of 70 sets at empirical FDR < 0.05, whereas fixed-correlation CAMERA at *r* = 0.01 retains major axes). Pathway-level divergence is therefore reported transparently as method-sensitive and hypothesis-generating.
- **Targeted Leave-One-Donor-Out Stability**: Across all 104 COVID-19 and 22 primary MS leave-one-donor-out folds, strong donor-level signatures and 9 of 10 prioritized pathways showed zero directional reversals in either cohort; sign reversals occurred solely on near-zero signals.

| Sensitivity | Comparison | Cases / Controls | Significant Genes (FDR < 0.05) | Spearman *ρ* vs. Primary | Jaccard vs. Primary | Scientific Interpretation |
|---|---|---:|---:|---:|---:|---|
| **S1** | COVID-19 unadjusted vs. covariate-adjusted | 81 / 23 | 4,856 | 0.914 | 0.643 | Core transcriptional axis is robust to sex, age, and site adjustment |
| **S1** | Primary MS unadjusted vs. covariate-adjusted | 11 / 11 | 0 | 0.971 | 0.000 | Global effect-size rank ordering is tightly preserved |
| **S2** | Combined RRMS (previously treated MS1 + naive MS2) vs. controls | 20 / 21 | 0 | 0.683 | 0.000 | Moderate concordance reflecting prior treatment and sex heterogeneity in MS1 |
| **S3** | Female-only COVID-19 vs. female controls | 38 / 12 | 2,488 | 0.867 | 0.369 | Cross-disease divergence from female-only MS is not an artifact of male COVID-19 donors |
| **S4** | COVID-19 mild or moderate vs. controls | 53 / 23 | 5,025 | 0.979 | 0.763 | Broad transcriptional remodeling is already established in non-severe COVID-19 |
| **S4** | COVID-19 severe or critical vs. controls | 28 / 23 | 4,945 | 0.907 | 0.619 | Conserved core response persists across severe and critical presentations |
| **S4** | COVID-19 severe or critical vs. mild or moderate | 28 / 53 | 268 | 0.107 | 0.016 | Within-case progression axis identifies 268 severity-associated genes |
| **S5** | Primary MS matched processing-stratum models (with / without age) | 11 / 11 | 1 | 0.932 / 0.958 | 0.000 / 1.000 | Rank concordance preserved when blocking on co-processed donor pairs |
| **S6** | COVID-19 excluding single-arm Sanger site | 70 / 23 | 5,612 | 0.998 | 0.892 | Near-identical effect sizes when restricted strictly to sites with both cases and controls |

<p align="center">
  <img src="figures/main/fig3_pathways_sensitivity.png" alt="Figure 3: Cross-disease pathway concordance, correlation-aware CAMERA sensitivity, and cohort/model sensitivities" width="100%" />
</p>

> **Figure 3 | Cross-disease pathway concordance, correlation-aware competitive testing, and expanded sensitivity analyses.** Four-way pathway enrichment concordance across 70 curated pathways on the 12,005-gene common universe (**a**); side-by-side comparison of rank-based enrichment (fgsea) versus fixed-correlation and empirical-correlation CAMERA tests (**b**); and whole-PBMC log₂ fold change Spearman *ρ* concordance across all six cohort and model sensitivity analyses (**c**). Vector exports: [PDF](figures/main/fig3_pathways_sensitivity.pdf) · [SVG](figures/main/fig3_pathways_sensitivity.svg) · Source tables: [results/m4_cross_disease_pathways.tsv](results/m4_cross_disease_pathways.tsv), [results/m6_camera_prioritized_summary.tsv](results/m6_camera_prioritized_summary.tsv), [results/m4_sensitivity_summary.tsv](results/m4_sensitivity_summary.tsv), [results/m6_additional_sensitivity_summary.tsv](results/m6_additional_sensitivity_summary.tsv).

---

### 3. Cross-Cohort Cell-Type Replicability, Reference Mapping, and Single-Cell Signature Heterogeneity

| Validation Axis | Analytical Design | Verified Quantitative Result | Interpretive Boundary |
|---|---|---|---|
| **Bidirectional Reference Mapping** *(Seurat v5)* | Donor-balanced unstratified query projection across 14,604 shared genes with author labels strictly withheld until post-mapping evaluation | COVID-19 controls → primary MS: **93.5%** accepted agreement across matched lineages (91.4% across all qualifying cells; balanced accuracy 0.929; macro-F1 0.930) and **94.1%** across combined RRMS. Reverse MS controls → COVID-19: **94.7%** matched agreement (86.1% all qualifying; balanced accuracy 0.929; macro-F1 0.933). Held-out within-cohort benchmarks: 97.8% and 94.6%. No disease-versus-control confidence drop (all FDR > 0.36). | Over 93% of unmatched PBMC cells outside the six reference lineages still receive scores ≥ 0.50, showing that raw transfer scores are uncalibrated similarity metrics rather than probabilities or markers of novel cell states. |
| **Lineage Replicability** *(MetaNeighbor)* | Symmetric cross-cohort replicability across 2,838 recurrent highly variable genes comparing healthy control references (24,123 COVID-19 versus 14,785 MS cells) | Uniformly high matched-lineage diagonal AUROCs: B cells (1.000), NK cells (0.990), nonclassical monocytes (0.975), classical monocytes (0.973), CD4⁺ T cells (0.937), and CD8⁺ T cells (0.907). | Quantifies reference cell-type replicability only; no joint batch-corrected integration is ever used for differential expression. |
| **Single-Cell Immune Signature Scoring** *(UCell)* | Rank-based individual-cell scoring across six shared immune axes on the compatible gene universe, aggregated strictly to donor-level medians | Acute COVID-19 confirms pan-lineage type I interferon (FDR < 0.0015 across all major populations) and type II interferon elevation (FDR < 0.0015 except B cells, FDR = 0.064), peaking in classical (+0.068, FDR = 1.48 × 10⁻⁴) and nonclassical monocytes (+0.066, FDR = 5.14 × 10⁻⁴), alongside elevated NK cell cytotoxicity (+0.031, FDR = 0.0066). Primary MS yields no lineage-signature shift surviving FDR correction (all non-missing FDR ≥ 0.979). | Donors (never individual cells) serve as biological replicates; single-cell transcriptional ranks do not directly measure effector function. |

<p align="center">
  <img src="figures/main/fig4_reference_mapping_replicability.png" alt="Figure 4: Bidirectional Seurat v5 reference projection, MetaNeighbor replicability, and donor-level transfer metrics" width="100%" />
</p>

> **Figure 4 | Cross-cohort immune cell-type replicability and zero-leakage bidirectional reference mapping.** Blind Seurat v5 query projections onto fixed healthy control reference embeddings in both directions (**a**); symmetric MetaNeighbor cross-cohort AUROC matrix across 2,838 recurrent highly variable genes (**b**); row-normalized confusion matrices at transfer score ≥ 0.50 demonstrating how unsupported PBMC subsets are absorbed into nearest reference lineages (**c**); and donor-level 95% bootstrap confidence intervals contrasting matched six-population versus all-qualifying evaluation scopes (**d**). Vector exports: [PDF](figures/main/fig4_reference_mapping_replicability.pdf) · [SVG](figures/main/fig4_reference_mapping_replicability.svg) · Source tables: [results/m3b_mapping_metrics.tsv](results/m3b_mapping_metrics.tsv), [results/m6_m3b_donor_uncertainty.tsv](results/m6_m3b_donor_uncertainty.tsv), [results/m3d_metaneighbor_auroc.tsv](results/m3d_metaneighbor_auroc.tsv).

---

## Setup & Quick Start Guide

This section provides a technical walkthrough for installing environments, running fast local audits without downloading raw single-cell archives, reproducing the complete pipeline on an HPC cluster, and navigating every analysis script.

### Prerequisites

- **Core tools**: `git`, GNU `make`, and `bash`
- **Python environment manager**: [`uv`](https://docs.astral.sh/uv/) (reads `pyproject.toml` and `uv.lock`)
- **R / Bioconductor / Quarto manager**: `conda` or `mamba` (reads `envs/environment.yml`, `envs/environment.explicit.txt`, and `envs/renv.lock`)
- **Optional HPC scheduler**: Slurm (`sbatch`) for full raw-data processing (`M0`–`M6`); local verification, figure regeneration, and report compilation require no Slurm cluster

### Step 1: Clone and Configure Portable Paths

All scripts and `Makefile` targets are portable via two environment variables: `REPO_ROOT` (defaults to the current directory) and `SCRATCH_ROOT` (defaults to `$(REPO_ROOT)/work`, or override to any high-speed external storage volume for raw archives, intermediates, environments, and caches).

```bash
git clone https://github.com/DataCenter-NMC/comparative-immunogenomics.git
cd comparative-immunogenomics

# Optional: point external data, environments, and caches to a dedicated storage volume
export REPO_ROOT="$(pwd)"
export SCRATCH_ROOT="/path/to/your/fast-storage/comparative-immunogenomics"

# Inspect available portable local and Slurm HPC targets
make help
```

To build the locked software environments locally (without Slurm):

```bash
# 1. Python environment (uv)
UV_PROJECT_ENVIRONMENT="$SCRATCH_ROOT/envs/py-uv" uv sync --frozen

# 2. R / Bioconductor / Seurat v5 / UCell / MetaNeighbor / Quarto environment (Conda/Mamba)
mamba env create -p "$SCRATCH_ROOT/envs/comp-immuno" -f envs/environment.yml
```

### Step 2: Quick Start (Local Audit, Figures, and Reports Without Raw Downloads)

Because all compact summary tables (`results/*.tsv`), execution logs (`logs/execution_summary.tsv`), and automated verification suites (`tests/`) are tracked in Git, you can audit results and rebuild publication figures or reports locally in minutes without downloading raw expression matrices:

```bash
# 1. Run strict automated verification (pytest + testthat schemas, protocol precedence, conservation)
COMP_IMMUNO_STRICT=1 make test

# 2. Regenerate all 5 main figures and 8 supplementary figures from tracked results/*.tsv
make local_figures

# 3. Recompile Quarto HTML and PDF reports locally
make local_reports
```

### Step 3: Full End-to-End Pipeline Execution (`M0`–`M6`)

To reproduce the entire study from raw public archives (`E-MTAB-10026` and `GSE144744`) on a Slurm HPC cluster, execute the milestone targets sequentially (or run the portable `make local_*` equivalents on a high-memory workstation):

```bash
# M0: Environment sync, SHA-256 dataset downloads, and raw UMI / cohort integrity verification
make m0_uv_sync              # Lock & sync isolated Python uv environment
make m0_env_download         # Build isolated R/Quarto Conda env & download raw archives
make m0_verify               # Verify raw UMI counts, RNA-only filter, lane collapse, and cohorts

# M1–M2: Primary donor-level whole-PBMC & cell-type pseudobulk inference
make m1                      # Parallel COVID + MS whole-PBMC DE/singscore + common-universe fgsea
make m2                      # Parallel COVID + MS 7-compartment CLR composition & lineage DE/fgsea

# M3B–M3D: Cross-cohort reference mapping, single-cell UCell scoring & MetaNeighbor replicability
make m3                      # Submit M3B (Seurat v5), M3C (UCell), and M3D (MetaNeighbor)

# M4 & M6: Cross-disease taxonomy, LODO stability, sensitivities S1–S6 & remediation audits
make m4                      # 4-way common-universe taxonomy, LODO (104/22 folds), sensitivities S1–S4
make m6                      # CAMERA sensitivity, SDRF audit, S5–S6 models, ARHGEF25 & donor CIs (or: make local_remediate)

# M5: Publication figures, Quarto HTML/PDF reports & strict contract verification
make m5                      # Generate Figures 1–5 + 8 supplementary suites + compiled reports
COMP_IMMUNO_STRICT=1 make test
```

### Script and Module Reference

#### Python Data Engineering & Preparation (`python/`)

| Script | Milestone | Responsibility |
|---|---|---|
| [`python/m0_download.py`](python/m0_download.py) | M0 | Resumable downloader for BioStudies (`E-MTAB-10026`) and NCBI GEO (`GSE144744`) writing SHA-256 checksums and provenance metadata to `results/provenance_manifest.tsv`. |
| [`python/m0_verify_covid.py`](python/m0_verify_covid.py) | M0 | Chunked `h5py` CSR validation of COVID-19 raw integer UMIs, RNA-only filtering (excising 192 ADT features), SDRF alignment, and deterministic 1-sample-per-donor selection. |
| [`python/m0_verify_ms.py`](python/m0_verify_ms.py) | M0 | Extracts and audits MS sparse counts, collapses 204 `sample_10X` technical lanes into 71 biological samples, and verifies `true_biological_pairing = FALSE`. |
| [`python/m1_pseudobulk.py`](python/m1_pseudobulk.py) | M1 | Aggregates donor-level whole-PBMC raw UMI pseudobulk matrices with dual exact sum-conservation checks (`diff = 0`) at native and unique HGNC symbol levels. |
| [`python/m2_prepare_sc.py`](python/m2_prepare_sc.py) | M2 | Harmonizes author annotations into 6 canonical lineages + `Other_PBMC`, verifies canonical markers, exports downsampled visualization UMAPs, and builds donor composition and lineage pseudobulk matrices. |
| [`python/m3b_export_subsets.py`](python/m3b_export_subsets.py) | M3B / M3D | Exports shared-gene sparse reference/query subsets using blind donor-balanced unstratified query sampling, isolating author labels in `*_query_eval_labels.tsv` for post-mapping evaluation only. |
| [`python/m3c_prepare_ucell.py`](python/m3c_prepare_ucell.py) | M3C | Prepares memory-safe `<=20k`-cell sparse `dgCMatrix` chunks across the shared HGNC universe for chunked `UCell` scoring. |
| [`python/m6_sdrf_audit.py`](python/m6_sdrf_audit.py) | M6 | Audits upstream `BGCV06`/`BGCV13` sample-ID prefix transpositions between the COVID-19 portal `.h5ad` and ArrayExpress SDRF table (`results/m6_sdrf_sample_audit.tsv`). |
| [`python/common/io.py`](python/common/io.py), [`cell_types.py`](python/common/cell_types.py), [`record_slurm.py`](python/common/record_slurm.py) | Shared | Portable path/TSV/chunked-HDF5 utilities, deterministic canonical cell-type harmonizer, and Slurm job resource logger. |

#### R Statistical Inference, Cross-Cohort Auditing & Visualization (`R/`)

| Script | Milestone | Responsibility |
|---|---|---|
| [`R/m1_de.R`](R/m1_de.R) & [`R/m1_pathway.R`](R/m1_pathway.R) | M1 | Parallel whole-PBMC design-matrix diagnostics, `edgeR` quasi-likelihood DE, donor `singscore` scoring (10 signatures), and post-DE common-universe `fgseaMultilevel` barrier (`12,005` genes / `70` pathways). |
| [`R/m2_composition_de.R`](R/m2_composition_de.R) & [`R/m2_pathway.R`](R/m2_pathway.R) | M2 | Seven-compartment CLR relative composition testing (`pseudocount +0.5`), lineage eligibility gating (`>=30` cells/donor, `>=5` donors/group), cell-type `edgeR` QL DE, and cell-type `fgsea` barrier. |
| [`R/m3b_seurat_mapping.R`](R/m3b_seurat_mapping.R) | M3B | Bidirectional Seurat v5 (`Assay5`, `FindTransferAnchors`, `TransferData`, `MapQuery`) reference projection with strict query-label isolation, held-out donor benchmarks, and `0.50`/`0.60` threshold evaluation. |
| [`R/m3c_ucell_scoring.R`](R/m3c_ucell_scoring.R) | M3C | Chunked individual-cell `UCell` scoring (`maxRank = 1500`) across 6 shared immune axes, donor-level aggregation and Wilcoxon tests, and pseudobulk concordance. |
| [`R/m3d_metaneighbor.R`](R/m3d_metaneighbor.R) | M3D | Symmetric `MetaNeighborUS` (`fast_version = TRUE`) cross-cohort cell-type replicability AUROCs across 2,838 recurrent highly variable genes. |
| [`R/m4_cross_disease.R`](R/m4_cross_disease.R) | M4 | Common-universe 4-way gene and pathway classification, targeted full-cohort LODO stability (`104` COVID / `22` MS folds), and mandatory sensitivities `S1–S4`. |
| [`R/m6_remediation.R`](R/m6_remediation.R) | M6 | Correlation-aware `limma-voom`/`CAMERA` pathway sensitivity, MS matched-stratum (`S5`) and COVID excluding-Sanger (`S6`) models, *ARHGEF25* donor influence audit, covariate-adjusted donor signatures, and M3B donor bootstrap CIs. |
| [`R/m5_figures.R`](R/m5_figures.R) | M5 | Generates all 5 publication main figures and 8 hierarchical supplementary figures (`.pdf`, `.svg`, `300 DPI .png`) directly from tracked `results/*.tsv`. |
| [`R/common/edgeR_utils.R`](R/common/edgeR_utils.R), [`genesets.R`](R/common/genesets.R), [`io_schemas.R`](R/common/io_schemas.R), [`plot_theme.R`](R/common/plot_theme.R) | Shared | Full-rank diagnostics and `edgeR` QL helpers (prohibiting invalid SEs), locked `msigdbr 26.1.1` gene-set definitions, portable I/O schemas, and unified plotting theme. |

#### Slurm HPC Orchestration (`slurm/`)

| Script | Responsibility |
|---|---|
| [`slurm/submit_common.sh`](slurm/submit_common.sh) | Shared runtime initializer redirecting all Conda, `uv`, `renv`, `pip`, and XDG caches under `SCRATCH_ROOT` and appending job resource metrics to `logs/execution_summary.tsv`. |
| `slurm/m{0..6}_*.sbatch` | Standardized batch submission wrappers (`partition = standard`, `8` CPUs, `64 GB` RAM, `6h` walltime, zero GPU) orchestrated via `Makefile` dependencies (`--dependency=afterok`). |

---

## Figure & Report Atlas

All figures are rendered programmatically from tracked `results/*.tsv` tables in [`R/m5_figures.R`](R/m5_figures.R) and exported in vector (`.pdf`, `.svg`) and publication raster (`300 DPI .png`) formats, with zero flat files under `figures/` or `figures/supplementary/`.

### Main Figures (`figures/main/`)

| Figure | Title & Analytical Content | Exports | Primary Source Tables |
|---|---|---|---|
| **Fig. 1** | Cohort design, whole-PBMC `edgeR` QL volcanoes, common-universe `fgsea`, and donor `singscore` | [PDF](figures/main/fig1_cohort_design_whole_pbmc.pdf) · [SVG](figures/main/fig1_cohort_design_whole_pbmc.svg) · [PNG](figures/main/fig1_cohort_design_whole_pbmc.png) | [`m0_cohort_summary.tsv`](results/m0_cohort_summary.tsv), [`m1_de_covid.tsv`](results/m1_de_covid.tsv), [`m1_fgsea_covid.tsv`](results/m1_fgsea_covid.tsv) |
| **Fig. 2** | Downsampled COVID-19 & MS UMAPs, canonical marker verification, 7-pop CLR composition, and cell-type pseudobulk DE/`fgsea` | [PDF](figures/main/fig2_composition_celltype_de.pdf) · [SVG](figures/main/fig2_composition_celltype_de.svg) · [PNG](figures/main/fig2_composition_celltype_de.png) | [`m2_composition_clr_tests.tsv`](results/m2_composition_clr_tests.tsv), [`m2_celltype_de_covid.tsv`](results/m2_celltype_de_covid.tsv), [`m2_celltype_fgsea_covid.tsv`](results/m2_celltype_fgsea_covid.tsv) |
| **Fig. 3** | Common-universe gene & pathway 4-way classification (`12,005` genes / `70` pathways) and mandatory sensitivities (`S1–S4`) | [PDF](figures/main/fig3_cross_disease_sensitivity.pdf) · [SVG](figures/main/fig3_cross_disease_sensitivity.svg) · [PNG](figures/main/fig3_cross_disease_sensitivity.png) | [`m4_cross_disease_genes.tsv`](results/m4_cross_disease_genes.tsv), [`m4_cross_disease_pathways.tsv`](results/m4_cross_disease_pathways.tsv), [`m4_sensitivity_summary.tsv`](results/m4_sensitivity_summary.tsv) |
| **Fig. 4** | Targeted LODO stability (`104` COVID / `22` MS folds) and multi-level donor-aggregated `UCell` vs pseudobulk `fgsea` concordance | [PDF](figures/main/fig4_lodo_pathway_concordance.pdf) · [SVG](figures/main/fig4_lodo_pathway_concordance.svg) · [PNG](figures/main/fig4_lodo_pathway_concordance.png) | [`m4_lodo_signatures.tsv`](results/m4_lodo_signatures.tsv), [`m3c_ucell_vs_pseudobulk.tsv`](results/m3c_ucell_vs_pseudobulk.tsv) |
| **Fig. 5** | Cross-cohort immune cell annotation transfer (M3B), single-cell `UCell` signature heterogeneity (M3C), and `MetaNeighbor` AUROC (M3D) | [PDF](figures/main/fig5_cross_cohort_mapping_ucell.pdf) · [SVG](figures/main/fig5_cross_cohort_mapping_ucell.svg) · [PNG](figures/main/fig5_cross_cohort_mapping_ucell.png) | [`m3b_mapping_metrics.tsv`](results/m3b_mapping_metrics.tsv), [`m3c_ucell_donor_tests.tsv`](results/m3c_ucell_donor_tests.tsv), [`m3d_metaneighbor_auroc.tsv`](results/m3d_metaneighbor_auroc.tsv) |

<details>
<summary><strong>Preview Figure 2:</strong> Single-cell harmonization, relative CLR composition, and cell-type pseudobulk responses</summary>

<p align="center">
  <img src="figures/main/fig2_composition_celltype_de.png" alt="Figure 2: Single-cell harmonization, relative composition, and cell-type pseudobulk responses" width="100%" />
</p>

> **Figure 2 | Single-cell harmonization, relative composition, and cell-type pseudobulk responses.** Downsampled UMAP visualizations (**A–B**), canonical marker verification dotplot (**C**), 7-population CLR relative composition (**D**), eligible cell-type pseudobulk DE counts (**E**), and cell-type common-universe `fgsea` NES (**F**).

</details>

<details>
<summary><strong>Preview Figure 4:</strong> Targeted LODO stability intervals and multi-level UCell vs pseudobulk concordance</summary>

<p align="center">
  <img src="figures/main/fig4_lodo_pathway_concordance.png" alt="Figure 4: Prioritized signature LODO stability and multi-level concordance" width="100%" />
</p>

> **Figure 4 | Prioritized signature leave-one-donor-out (LODO) stability and multi-level concordance.** Full-cohort vs LODO min/median/max ranges across `104` COVID-19 and `22` primary MS folds for `singscore` (**A**) and prioritized `fgsea` pathways (**B**), alongside donor-aggregated `UCell` vs pseudobulk `fgsea` NES concordance (**C**).

</details>

<details>
<summary><strong>Supplementary Figure Suites (7 Topics):</strong> <code>figures/supplementary/&lt;topic&gt;/</code></summary>

| Topic | Diagnostic Scope | Exports |
|---|---|---|
| `qc/` | Dual exact pseudobulk UMI conservation (`diff = 0` across all donors) | [PDF](figures/supplementary/qc/supp_qc_pseudobulk_conservation.pdf) · [PNG](figures/supplementary/qc/supp_qc_pseudobulk_conservation.png) |
| `whole_pbmc/` | Donor-level `singscore` distributions across 10 prespecified signatures | [PDF](figures/supplementary/whole_pbmc/supp_whole_pbmc_singscore_distributions.pdf) · [PNG](figures/supplementary/whole_pbmc/supp_whole_pbmc_singscore_distributions.png) |
| `single_cell/` | Cell-type pseudobulk eligibility coverage and canonical marker expression | [PDF](figures/supplementary/single_cell/supp_sc_celltype_eligibility_markers.pdf) · [PNG](figures/supplementary/single_cell/supp_sc_celltype_eligibility_markers.png) |
| `reference_mapping/` | Bidirectional M3B metrics, threshold sensitivity (`0.50` / `0.60`), and confusion matrices | [PDF](figures/supplementary/reference_mapping/supp_m3b_bidirectional_metrics_confusion.pdf) · [PNG](figures/supplementary/reference_mapping/supp_m3b_bidirectional_metrics_confusion.png) |
| `ucell/` | Donor-level M3C `UCell` Wilcoxon tests across all populations and signatures | [PDF](figures/supplementary/ucell/supp_m3c_ucell_donor_celltype_tests.pdf) · [PNG](figures/supplementary/ucell/supp_m3c_ucell_donor_celltype_tests.png) |
| `cross_disease/` | Cell-type-resolved cross-disease `fgsea` NES concordance across all 6 lineages | [PDF](figures/supplementary/cross_disease/supp_m4_cross_disease_celltype_fgsea.pdf) · [PNG](figures/supplementary/cross_disease/supp_m4_cross_disease_celltype_fgsea.png) |
| `robustness/` | Sensitivity `S1–S4` pairwise `logFC` correlations and rank concordance | [PDF](figures/supplementary/robustness/supp_m4_sensitivity_logfc_correlations.pdf) · [PNG](figures/supplementary/robustness/supp_m4_sensitivity_logfc_correlations.png) |

</details>

**Compiled Scientific Reports:**
- Source manuscript: [`report/report.qmd`](report/report.qmd) with BibTeX bibliography [`report/references.bib`](report/references.bib)
- Interactive self-contained HTML: [`report/report.html`](report/report.html)
- Print-ready PDF (`pdflatex`): [`report/report.pdf`](report/report.pdf)

---

## Reproducibility & Workflow Execution

### Pinned Computational Stack

| Environment | Manager & Lockfiles | Pinned Core Packages |
|---|---|---|
| **Python** | `uv` ([`pyproject.toml`](pyproject.toml), [`uv.lock`](uv.lock)) | `Python 3.11.18`, `anndata`, `scanpy`, `h5py`, `scipy`, `pandas`, `pyarrow`, `pytest` |
| **R / Bioconductor / Quarto** | `Conda` + `renv` ([`envs/environment.yml`](envs/environment.yml), [`envs/environment.explicit.txt`](envs/environment.explicit.txt), [`envs/renv.lock`](envs/renv.lock)) | `R 4.4.3`, `edgeR 4.4.0`, `fgsea 1.32.2`, `singscore 1.26.0`, `Seurat 5.5.1`, `UCell 2.10.1`, `MetaNeighbor 1.26.0`, `msigdbr 26.1.1`, `testthat 3.3.2`, `Quarto 1.11.9` |

### End-to-End `Makefile` Execution

```bash
# 1. Environment setup, SHA-256 download provenance & raw count verification (M0)
make m0_uv_sync              # Lock & sync isolated Python uv environment
make m0_env_download         # Build isolated R/Quarto Conda env & download raw archives
make m0_verify               # Verify raw UMI counts, RNA-only filter, lane collapse, cohorts

# 2. Primary donor-level inferential pipeline (M1–M2)
make m1                      # Parallel COVID + MS whole-PBMC DE/singscore + common-universe fgsea
make m2                      # Parallel COVID + MS 6-pop+Other_PBMC CLR/DE + barrier fgsea

# 3. Cross-cohort auditing (M3B, M3C, M3D) & cross-disease/sensitivity modeling (M4)
make m3                      # Submit M3B (Seurat v5), M3C (UCell), and M3D (MetaNeighbor)
make m4                      # 4-way common-universe taxonomy, LODO (104/22 folds), sensitivities S1–S4

# 4. Publication figures, Quarto HTML+PDF report & strict verification suite (M5)
make m5                      # Generate Figures 1–5 + 7 supplementary suites + report.{html,pdf}
COMP_IMMUNO_STRICT=1 make test  # Run 14 pytest + 13 testthat contract & provenance tests
```

<details>
<summary><strong>Slurm Execution Footprint &amp; Repository Layout</strong> (<code>17</code> jobs · <code>3.19</code> wall-hrs · peak <code>14.43 GB</code> RSS)</summary>

- **Compute Provenance ([`logs/execution_summary.tsv`](logs/execution_summary.tsv))**: All `17` substantial compute jobs ran on a Slurm HPC cluster (`partition = standard`, `8` CPUs, `64 GB` RAM, zero GPU), completing with exit code `0` across `M0–M5` in **`3.19` cumulative wall-hours** (`11,468 s`) and a peak memory footprint of **`14.43 GB` RSS**.

```text
comparative-immunogenomics/
├── PROTOCOL.md                  # Git-frozen pre-DE core protocol + M3B/M3C/M3D amendment
├── AUDIT.md                     # Step-by-step independent reviewer audit guide
├── Makefile                     # Staged M0–M5 Slurm orchestration & strict test target
├── pyproject.toml & uv.lock     # Locked Python environment specification
├── envs/                        # Conda environment.yml, explicit spec, and renv.lock
├── python/                      # M0 download/integrity, M1 pseudobulk, M2/M3B/M3C prep
├── R/                           # edgeR QL, fgsea, singscore, Seurat v5, UCell, MetaNeighbor, M4, M5
├── slurm/                       # Standardized Slurm HPC sbatch scripts + submit_common.sh
├── results/                     # Compact auditable TSV summaries (M0–M4) & provenance manifest
├── figures/
│   ├── main/                    # Figures 1–5 (.pdf, .svg, 300 DPI .png)
│   └── supplementary/           # 7 topic-organized supplementary suites (zero flat files)
├── report/                      # report.qmd, references.bib, compiled report.html & report.pdf
├── logs/execution_summary.tsv   # Tracked Slurm resource utilization across M0–M5
└── tests/                       # 14 pytest + 13 testthat automated verification tests
```

</details>

---

## Methodological Rigor & Non-Overclaiming Guardrails

| Common Comparative scRNA-seq Pitfall | Enforced Control & Independent Audit Trail |
|---|---|
| **Post-hoc protocol drift (HARKing)** | Core protocol and additive M3B/M3C/M3D amendment frozen in [`PROTOCOL.md`](PROTOCOL.md) strictly prior to any DE commit, verified chronologically by `test_git_protocol_precedence_and_file_sizes` in [`tests/pytest/test_outputs_schema.py`](tests/pytest/test_outputs_schema.py). |
| **Raw count corruption & non-RNA modality leakage** | Chunked `h5py`/sparse validation verifies nonnegative finite integer UMI counts (`max_frac = 0.0`), excises all `192` ADT features in `E-MTAB-10026`, and enforces dual exact pseudobulk sum conservation (`diff = 0`) across all `126` primary donors ([`results/m0_count_integrity.tsv`](results/m0_count_integrity.tsv), [`results/m1_pseudobulk_conservation.tsv`](results/m1_pseudobulk_conservation.tsv)). |
| **Cell/lane pseudoreplication & false biological pairing** | Donors (never individual cells or `sample_10X` lanes) are biological replicates (`204` MS lanes collapsed to `71` biological samples). Verified `true_biological_pairing = FALSE` so unrelated `match`/`batch_pair` controls are never mis-modeled as paired; `sex` is omitted in female-only primary MS ([`results/m1_model_diagnostics.tsv`](results/m1_model_diagnostics.tsv)). |
| **Imputed DE inputs & invalid `|logFC|/√F` SEs** | All `edgeR` quasi-likelihood models operate exclusively on untouched raw UMI pseudobulk counts (never `Harmony`/`scVI`/imputed matrices, never misrepresented as bulk RNA-seq) with zero `|logFC|/√F` SE derivation ([`R/common/edgeR_utils.R`](R/common/edgeR_utils.R)). |
| **"Significant vs. NS = disease-specific" fallacy** | Cross-disease classification is restricted strictly to the `12,005`-gene / `70`-pathway common tested universe; `condition_enriched_candidate` never implies disease specificity under asymmetric power (`n = 104` vs `22`), and `unresolved` never implies demonstrated null ([`results/m4_cross_disease_pathways.tsv`](results/m4_cross_disease_pathways.tsv)). |
| **Reference-mapping leakage & uncalibrated scores** | M3B uses donor-balanced unstratified query sampling with author labels withheld until post-mapping; unmatched `Other_PBMC` cells still score `≥ 0.50` in `>93%` of cases, empirically establishing that raw Seurat scores are uncalibrated similarity metrics and lower confidence ≠ novel cell states ([`results/m3b_mapping_metrics.tsv`](results/m3b_mapping_metrics.tsv)). |
| **Clinical, causal, or compositional overclaiming** | CLR tests (`K = 7` including `Other_PBMC`) reflect strictly **relative composition** (never absolute blood counts); `UCell`/`singscore` measure transcriptional enrichment (not direct effector function); `MS1` is always labeled **previously treated**; all findings are observational and hypothesis-generating with no external validation, causal claims, validated biomarkers, or clinical utility inferred. |

For complete, copy-pasteable verification commands covering every check above, see [`AUDIT.md`](AUDIT.md) or run:

```bash
COMP_IMMUNO_STRICT=1 make test
```

---

## References

1. Stephenson, E. *et al.* Single-cell multi-omics analysis of the immune response in COVID-19. *Nature Medicine* **27**, 904–916 (2021). [doi:10.1038/s41591-021-01329-2](https://doi.org/10.1038/s41591-021-01329-2) · ArrayExpress `E-MTAB-10026`.
2. Kaufmann, M. *et al.* Identifying CNS-colonizing T cells as potential therapeutic targets to prevent progression of multiple sclerosis. *Med* **2**, 296–312 (2021). [doi:10.1016/j.medj.2021.01.006](https://doi.org/10.1016/j.medj.2021.01.006) · GEO `GSE144744`.
3. Robinson, M. D., McCarthy, D. J. & Smyth, G. K. `edgeR`: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics* **26**, 139–140 (2010).
4. Chen, Y., Lun, A. T. L. & Smyth, G. K. From reads to genes to pathways: differential expression analysis of RNA-Seq experiments using `Rsubread` and the `edgeR` quasi-likelihood pipeline. *F1000Research* **5**, 1438 (2016).
5. Korotkevich, G. *et al.* Fast gene set enrichment analysis. *bioRxiv* 060012 (2021).
6. Foroutan, M. *et al.* Single sample scoring of molecular phenotypes. *BMC Bioinformatics* **19**, 404 (2018).
7. Hao, Y. *et al.* Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nature Biotechnology* **42**, 293–304 (2024).
8. Andreatta, M. & Carmona, S. J. `UCell`: robust and scalable single-cell gene signature scoring. *Computational and Structural Biotechnology Journal* **19**, 3796–3798 (2021).
9. Crow, M., Paul, A., Ballouz, S., Huang, Z. J. & Gillis, J. Characterizing the replicability of cell types defined by single cell RNA-sequencing data using `MetaNeighbor`. *Nature Communications* **9**, 884 (2018).
10. Aitchison, J. *The Statistical Analysis of Compositional Data* (Chapman and Hall, 1986).

---

## Citation

If you build upon this comparative workflow, audit structure, or reproducible analysis code, please cite this repository alongside the original COVID-19 (Stephenson *et al.*, 2021) and Multiple Sclerosis (Kaufmann *et al.*, 2021) PBMC studies:

```bibtex
@misc{comparative_immunogenomics_2026,
  title        = {Comparative Immunogenomics of Acute COVID-19 and Treatment-Naive Multiple Sclerosis Peripheral Blood Mononuclear Cells},
  author       = {{DataCenter-NMC}},
  year         = {2026},
  howpublished = {\url{https://github.com/DataCenter-NMC/comparative-immunogenomics}},
  note         = {Protocol-governed donor-level PBMC scRNA-seq comparative analysis across E-MTAB-10026 and GSE144744}
}
```
