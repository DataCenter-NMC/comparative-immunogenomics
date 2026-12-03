<div align="center">

<h1>Comparative Immunogenomics of Acute COVID-19 and Treatment-Naive Multiple Sclerosis</h1>

<p><em>A donor-resolved multi-cohort comparative immunogenomics synthesis spanning acute symptomatic COVID-19 (E-MTAB-10026 scRNA-seq) and treatment-naive relapsing-remitting multiple sclerosis across independent European scRNA-seq (GSE144744) and UCSF sorted bulk RNA-seq (GSE137143) cohorts, governed by pre-specified frozen protocols (V1 and V2).</em></p>

<p>
  <img src="https://img.shields.io/badge/Datasets-E--MTAB--10026%20%C2%B7%20GSE144744%20%C2%B7%20GSE137143-2b4c7e?style=flat-square" alt="Datasets: E-MTAB-10026, GSE144744, and GSE137143" />
  <img src="https://img.shields.io/badge/Protocol-Git--Frozen%20V1%20%2B%20V2-1f2937?style=flat-square" alt="Protocol: Git-Frozen V1 and V2" />
  <img src="https://img.shields.io/badge/Stack-Python%203.12%20%C2%B7%20R%204.4%20%C2%B7%20Seurat%20v5%20%C2%B7%20CellANOVA-6b3fa0?style=flat-square" alt="Stack: Python 3.12, R 4.4, Seurat v5, CellANOVA" />
  <img src="https://img.shields.io/badge/Compute-Slurm%20HPC%20%C2%B7%20Dual--Locked%20Envs-2f6f4e?style=flat-square" alt="Compute: Slurm HPC, Dual-Locked Envs" />
  <img src="https://img.shields.io/badge/Verification-V1%20%2B%20V2%20Strict%20Tests-9b2c2c?style=flat-square" alt="Verification: V1 and V2 Strict Tests" />
</p>

<p>
  <a href="#summary-tldr">Summary</a> &middot;
  <a href="#why-this-study-exists">Motivation</a> &middot;
  <a href="#study-design-and-cohorts">Study Design</a> &middot;
  <a href="#principal-findings">Findings</a> &middot;
  <a href="#v20-three-cohort-human-comparative-synthesis">V2.0 &amp; V2.1 Synthesis</a> &middot;
  <a href="#figure--report-atlas">Figure Atlas</a> &middot;
  <a href="report/v2_executive_brief.pdf">V2 Brief (PDF)</a> &middot;
  <a href="report/v2_report.pdf">V2 Report (PDF)</a> &middot;
  <a href="V2_PROTOCOL.md">V2 Protocol</a> &middot;
  <a href="PROTOCOL.md">V1 Protocol</a> &middot;
  <a href="AUDIT.md">Audit Guide</a>
</p>

</div>

---

## Summary (TL;DR)

> We performed a donor-level comparative single-cell transcriptomic analysis of **676,613 qualifying human peripheral blood mononuclear cells (PBMCs)** across **126 primary biological donors** under a protocol frozen in Git before differential expression (81 acute symptomatic COVID-19 patients versus 23 unstimulated healthy controls in E-MTAB-10026; 11 treatment-naive female relapsing-remitting multiple sclerosis [RRMS] patients versus 11 matched female healthy controls in GSE144744, alongside a 41-donor combined RRMS sensitivity cohort). Across independent laboratories and sequencing chemistries, the six canonical circulating immune lineages remain highly conserved (93.5–94.7% blind bidirectional Seurat v5 label-transfer agreement on matched lineages, and 91.4% / 86.1% across all qualifying PBMCs including unsupported populations; MetaNeighbor diagonal AUROCs of 0.907–1.000). Yet peripheral transcriptional programs diverge markedly: acute COVID-19 is robustly associated with broad pan-lineage interferon, metabolic, and antigen cross-presentation remodeling (5,736 of 15,218 tested genes at FDR < 0.05), whereas treatment-naive female RRMS displays a quiet peripheral profile (one gene reaching FDR < 0.05, *ARHGEF25*, a fragile two-donor-associated finding rather than a robust MS-associated marker). Across 12,005 common genes and 70 curated pathways, rank-based fgsea identifies **17 opposite-direction pathways** and **two cell-cycle-linked shared sets** (E2F targets and a curated spermatogenesis gene set), while a complementary correlation-aware CAMERA sensitivity analysis preserves directional concordance and shows that pathway significance is sensitive to statistical formulation and inter-gene correlation assumptions (contrasting robust COVID-19 interferon-associated signals against method-dependent cross-disease pathway findings).

### At a Glance

| Dimension | Verified Scale and Key Result |
|---|---|
| **Cohort Scale and Data Integrity** | 1,145,071 raw cells audited into 676,613 qualifying PBMCs across 126 primary biological donors (748,097 cells and 145 donors including the combined RRMS sensitivity arm; 192 unique donors total); 192 antibody-derived tag features excised; exact zero-discrepancy count conservation across all donors |
| **Peripheral Transcriptional Asymmetry** | 5,736 of 15,218 differentially expressed genes (2,782 upregulated, 2,954 downregulated; FDR < 0.05) and robust interferon-associated elevation in acute COVID-19 versus 1 of 13,930 (*ARHGEF25*, a fragile two-donor-associated finding) in primary RRMS; 17 opposite-direction and 2 shared pathways across 12,005 common genes and 70 pathways (method-dependent under correlation-aware CAMERA sensitivity) |
| **Cross-Cohort Cellular Replicability** | 93.5–94.7% blind bidirectional Seurat v5 transfer agreement across the six major lineages (91.4% / 86.1% across all qualifying PBMCs; 6-class balanced accuracy 0.929) with zero query-label leakage; MetaNeighbor diagonal AUROCs of 0.907–1.000; donor-level single-cell scoring confirms multi-lineage COVID-19 type I and II interferon elevation (unadjusted FDR < 0.0015 except B-cell type II IFN nominal only, FDR = 0.064; covariate-adjusted lineage details below) |
| **Reproducibility and Auditability** | Protocol frozen in Git before differential expression ([PROTOCOL.md](PROTOCOL.md)); dual-locked Python 3.12 and R/Bioconductor/Quarto environments; tracked Slurm HPC runs across M0–M6 (peak 14.43 GB RSS); 33 independent contract tests (204,789 testthat assertions), preservation manifest ([PRESERVATION.md](PRESERVATION.md)), and audit guide ([AUDIT.md](AUDIT.md)) |

### Key Highlights

- **Protocol Frozen in Git Before Differential Expression**: Froze cohort eligibility criteria, covariate models, versioned gene-set definitions, and cross-disease classification rules in Git ([PROTOCOL.md](PROTOCOL.md)) strictly before executing any differential expression analysis, enforced programmatically by commit-chronology tests.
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

Through that disciplined lens, the separation is unmistakable. Across two independent laboratories, sequencing chemistries, and clinical syndromes, the six canonical circulating immune lineages remain remarkably conserved (MetaNeighbor diagonal AUROCs of 0.907–1.000; 93.5–94.7% zero-leakage bidirectional transfer). Yet the transcriptional programs written onto that conserved cellular scaffold diverge in opposite directions: acute COVID-19 is associated with a pan-lineage interferon, oxidative phosphorylation, and antigen cross-presentation surge (17 pathways in bidirectionally supported opposition under rank-based enrichment), whereas treatment-naive female RRMS presents a quiet peripheral profile, converging with COVID-19 only along cell-cycle proliferation programs (E2F targets).

*One conserved immune architecture. Two sharply divergent peripheral programs. And an end-to-end auditable blueprint for comparative single-cell immunogenomics.*

---

## Study Design and Cohorts

All cohort inclusion criteria, exclusions, and donor-level linear model specifications were frozen in Git before differential expression in [PROTOCOL.md](PROTOCOL.md) and audited programmatically against raw archives in [results/m0_cohort_summary.tsv](results/m0_cohort_summary.tsv) and [results/m1_model_diagnostics.tsv](results/m1_model_diagnostics.tsv).

| Cohort (Accession) | Comparison Arm | Biological Donors (F / M) | Median Age in Years (IQR) | Qualifying PBMCs | Linear Model Covariates and Design Audit |
|---|---|---|---:|---:|---|
| **COVID-19** (E-MTAB-10026) | Acute symptomatic COVID-19 vs. unstimulated healthy controls *(Primary)* | 81 (38 / 43) vs. 23 (12 / 11) | 54.5 (30.0) vs. 44.5 (20.0) | 459,799 vs. 94,008 | Adjusted for sex, standardized age, and recruitment site (rank 6, 98 residual df); one sample per donor; 192 antibody-derived tag features excluded |
| **Multiple Sclerosis Primary** (GSE144744) | Treatment-naive female RRMS (MS2) vs. matched female healthy controls (HI2) *(Primary)* | 11 (11 / 0) vs. 11 (11 / 0) | 31.0 (4.5) vs. 32.0 (6.5) | 62,526 vs. 60,280 | Adjusted for standardized age and experimental processing batch (rank 8, 14 residual df); strictly **treatment-naive female RRMS**; sex omitted; 26 sequencing lanes summed across 22 donors |
| **Multiple Sclerosis Secondary** (GSE144744) | Combined RRMS (MS1 + MS2) vs. healthy controls (HI1 + HI2) *(Sensitivity S2)* | 20 (15 / 5) vs. 21 (16 / 5) | 36.0 (9.0) / 31.0 vs. 35.0 / 32.0 | 95,065 vs. 99,225 | Adjusted for sex, standardized age, and processing batch; MS1 (*n* = 9) explicitly **previously treated** (never described as treatment-naive) |
| **Excluded Arms** | Primary progressive MS, post-natalizumab MS, non-COVID illnesses, LPS-stimulated controls, asymptomatic cases, longitudinal repeats | 47 exclusively excluded (26 COVID, 21 MS); 192 unique donors total | — | Excluded from primary | Strictly excluded per Git-frozen protocol scope (10 primary COVID and 9 secondary MS1 donors also have excluded repeat draws); non-PBMC populations excluded from denominators |

**Key Design Audits:**
- **Zero-loss lane collapse and UMI conservation**: All 204 sequencing library rows in GSE144744 were collapsed to 71 biological samples prior to modeling; dual exact count conservation between single-cell UMI matrices and donor pseudobulk profiles passed with zero discrepancy for all 104 COVID-19 and 22 primary MS donors ([results/m1_pseudobulk_conservation.tsv](results/m1_pseudobulk_conservation.tsv)).
- **Biological pairing verification**: Zero donors overlap between primary MS cases and controls; metadata pairing labels link distinct, unrelated age- and sex-matched individuals co-processed in the same experimental batch rather than repeated within-donor measurements, preventing spurious paired modeling ([results/m1_model_diagnostics.tsv](results/m1_model_diagnostics.tsv), [results/m6_ms_matched_stratum_audit.tsv](results/m6_ms_matched_stratum_audit.tsv)).
- **Recruitment-site overlap and metadata provenance**: In E-MTAB-10026, two sites (Cambridge: 28 cases, 11 controls; Newcastle: 42 cases, 12 controls) span both arms, whereas the Sanger site (11 cases, 0 controls) lacks controls; its site-specific intercept absorbs the Sanger offset while estimating the disease contrast from Cambridge and Newcastle, independently verified by an excluding-Sanger sensitivity analysis. An upstream two-sample sequence-pool prefix transposition between the portal expression matrix and the ArrayExpress SDRF table was audited and confirmed to have zero impact on covariates or expression values ([results/m6_sdrf_sample_audit.tsv](results/m6_sdrf_sample_audit.tsv)).

---

## Principal Findings

### 1. Whole-PBMC and Lineage-Resolved Transcriptional Asymmetry

- **Whole-PBMC Pseudobulk Differential Expression** *(donor-aggregated single-cell UMI counts, not bulk RNA-seq)*: Acute symptomatic COVID-19 (*n* = 81 versus 23) broadly remodels peripheral blood transcription, with **5,736 of 15,218** tested genes reaching Benjamini–Hochberg FDR < 0.05 (2,782 upregulated and 2,954 downregulated; top signals include *GRIP1*, *IGLV3-12*, *MCM10*, *MKI67*, *HJURP*, and *CCNA2*). In contrast, treatment-naive female RRMS (*n* = 11 versus 11) shows minimal whole-PBMC differential expression, with **1 of 13,930** tested genes reaching FDR < 0.05 (*ARHGEF25*, log₂ fold change = −11.42, FDR = 0.0195). A targeted influence audit ([results/m6_arhgef25_influence.tsv](results/m6_arhgef25_influence.tsv)) established that *ARHGEF25* is a **fragile two-donor-associated finding** rather than a robust MS-associated marker (zero counts in all 11 MS cases, 9 of 11 HI2 controls, and 19 of 19 MS1/HI1 donors; 100% of counts originate from two HI2 controls in batch `HE-MK-003`; removing either control causes the gene to fail expression filtering, and `limma-voom` yields FDR = 0.445).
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
- **Pathway-Level Divergence and Complementary Correlation-Aware Sensitivity**: Under rank-based gene set enrichment (fgsea), **17 pathways display bidirectionally supported opposite-direction enrichment**, with positive enrichment in COVID-19 and negative enrichment in primary MS across interferon-α response (NES = +2.84 versus −1.63), interferon-γ response (+2.58 versus −1.94), antigen processing and cross-presentation (+2.61 versus −2.17), oxidative phosphorylation (+2.61 versus −1.84), IL-6/JAK/STAT3 signaling (+1.48 versus −1.91), MYC targets, mTORC1 signaling, and B cell receptor signaling. Only **2 cell-cycle-linked pathways display concordantly supported shared enrichment**: E2F targets (NES = +3.29 versus +1.32) and a curated spermatogenesis gene set (+1.82 versus +1.69, sharing proliferation/DNA-repair genes rather than PBMC reproductive biology), alongside 32 single-cohort candidates and 19 unresolved sets. Crucially, a **complementary correlation-aware sensitivity analysis** (CAMERA on limma-voom; [results/m6_camera_prioritized_summary.tsv](results/m6_camera_prioritized_summary.tsv)) preserves directional agreement across 66 of 70 pathways in both cohorts while showing that **pathway significance is sensitive to statistical formulation and inter-gene correlation assumptions**: empirical inter-gene correlation estimation (*r* = 0.03–0.45 across prioritized sets) yields 0 of 70 sets at empirical FDR < 0.05, whereas fixed low-correlation CAMERA (*r* = 0.01) retains 25 of 70 COVID-19 and 20 of 70 MS pathways. Robust COVID-19 interferon-associated transcriptional findings are therefore clearly distinguished from method-dependent cross-disease pathway findings.
- **Targeted Leave-One-Donor-Out Stability**: Across all 104 COVID-19 and 22 primary MS leave-one-donor-out folds, strong donor-level signatures and 9 of 10 prioritized pathways showed zero directional reversals in either cohort; sign reversals occurred solely on near-zero signals.

| Sensitivity | Comparison | Cases / Controls | Significant Genes (FDR < 0.05) | Spearman *ρ* vs. Primary | Jaccard vs. Primary | Scientific Interpretation |
|---|---|---:|---:|---:|---:|---|
| **S1** | COVID-19 unadjusted vs. covariate-adjusted | 81 / 23 | 4,856 | 0.914 | 0.643 | Core transcriptional axis is robust to sex, age, and site adjustment |
| **S1** | Primary MS unadjusted vs. covariate-adjusted | 11 / 11 | 0 | 0.971 | 0.000 | Global effect-size rank ordering is tightly preserved |
| **S2** | Combined RRMS (previously treated MS1 + naive MS2) vs. controls | 20 / 21 | 0 | 0.683 | 0.000 | Moderate concordance reflecting prior treatment and sex heterogeneity in MS1 |
| **S3** | Female-only COVID-19 vs. female controls | 38 / 12 | 2,488 | 0.867 | 0.369 | Consistent in female-only COVID-19 (does not exclude all sex-related factors) |
| **S4** | COVID-19 mild or moderate vs. controls | 53 / 23 | 5,025 | 0.979 | 0.763 | Broad transcriptional remodeling is already established in non-severe COVID-19 |
| **S4** | COVID-19 severe or critical vs. controls | 28 / 23 | 4,945 | 0.907 | 0.619 | Conserved core response persists across severe and critical presentations |
| **S4** | COVID-19 severe or critical vs. mild or moderate | 28 / 53 | 268 | 0.107 | 0.016 | Within-case cross-sectional severity contrast identifies 268 severity-associated genes |
| **S5** | Primary MS matched processing-stratum models (with / without age) | 11 / 11 | 1 | 0.932 / 0.958 | 0.000 / 1.000 | Rank concordance preserved when blocking on co-processed donor pairs |
| **S6** | COVID-19 excluding single-arm Sanger site | 70 / 23 | 5,612 | 0.998 | 0.892 | Near-identical effect sizes when restricted strictly to sites with both cases and controls |

<p align="center">
  <img src="figures/main/fig3_pathways_sensitivity.png" alt="Figure 3: Cross-disease pathway concordance, correlation-aware CAMERA sensitivity, and cohort/model sensitivities" width="100%" />
</p>

> **Figure 3 | Cross-disease pathway concordance, expanded sensitivity analyses, and correlation-aware competitive testing.** Four-way pathway enrichment concordance across 70 curated pathways on the 12,005-gene common universe (**a**); whole-PBMC log₂ fold change Spearman *ρ* concordance across all six cohort and model sensitivity suites (**b**); and side-by-side comparison of rank-based enrichment (fgsea) versus fixed-correlation and empirical-correlation CAMERA tests (**c**). Vector exports: [PDF](figures/main/fig3_pathways_sensitivity.pdf) · [SVG](figures/main/fig3_pathways_sensitivity.svg) · Source tables: [results/m4_cross_disease_pathways.tsv](results/m4_cross_disease_pathways.tsv), [results/m6_camera_prioritized_summary.tsv](results/m6_camera_prioritized_summary.tsv), [results/m4_sensitivity_summary.tsv](results/m4_sensitivity_summary.tsv), [results/m6_additional_sensitivity_summary.tsv](results/m6_additional_sensitivity_summary.tsv).

---

### 3. Cross-Cohort Cell-Type Replicability, Reference Mapping, and Single-Cell Signature Heterogeneity

| Validation Axis | Analytical Design | Verified Quantitative Result | Interpretive Boundary |
|---|---|---|---|
| **Bidirectional Reference Mapping** *(Seurat v5)* | Donor-balanced unstratified query projection across 14,604 shared genes with author labels strictly withheld until post-mapping evaluation | COVID-19 controls → primary MS: **93.5%** accepted agreement across matched lineages (donor 95% bootstrap CI [92.6%, 94.3%]; **91.4%** all qualifying [90.5%, 92.4%]; 6-class balanced accuracy 0.929; 6-class macro-F1 0.930 matched / 0.886 all qualifying) and **94.1%** across combined RRMS. Reverse MS controls → COVID-19: **94.7%** matched agreement (donor 95% CI [94.0%, 95.3%]; **86.1%** all qualifying [84.9%, 87.0%]; 6-class balanced accuracy 0.929; 6-class macro-F1 0.933 matched / 0.890 all qualifying). Balanced accuracy and macro-F1 both average across the six supported reference classes (rejected cells count as FN in recall; accepted `Other_PBMC` cells count as FP in precision, lowering all-qualifying macro-F1 while leaving balanced accuracy unchanged). Held-out within-cohort benchmarks: 97.8% and 94.6%. Matched-lineage confidence and agreement show no disease-versus-control drop (all FDR > 0.36), while all-qualifying coverage in reverse transfer is modestly lower in COVID-19 (0.993 vs. 1.000, FDR = 9.14 × 10⁻⁵) due to expanded unsupported PBMC compartments. | Over 93% of unmatched PBMC cells outside the six reference lineages (98.5% MS, 93.7% COVID-19) still receive scores ≥ 0.50, showing that raw transfer scores are uncalibrated similarity metrics rather than probabilities or markers of novel cell states. |
| **Lineage Replicability** *(MetaNeighbor)* | Symmetric cross-cohort replicability across 2,838 recurrent highly variable genes comparing healthy control references (24,123 COVID-19 versus 14,785 MS cells) | Uniformly high matched-lineage diagonal AUROCs: B cells (1.000), NK cells (0.990), nonclassical monocytes (0.975), classical monocytes (0.973), CD4⁺ T cells (0.937), and CD8⁺ T cells (0.907). | Quantifies reference cell-type replicability only; no joint batch-corrected integration is ever used for differential expression. |
| **Single-Cell Immune Signature Scoring** *(UCell)* | Rank-based individual-cell scoring across six shared immune axes on the compatible gene universe, aggregated strictly to donor-level medians (plus mean and covariate-adjusted OLS models) | Unadjusted COVID-19 donor tests confirm multi-lineage type I interferon (FDR < 0.0015 across all major populations) and type II interferon elevation (FDR < 0.0015 except B cells, nominal only: *p* = 0.032, FDR = 0.064), peaking in classical (+0.068, FDR = 1.48 × 10⁻⁴) and nonclassical monocytes (+0.066, FDR = 5.14 × 10⁻⁴), alongside elevated NK cytotoxicity (+0.031, FDR = 0.0066). After covariate adjustment matching primary designs, COVID-19 retains FDR < 0.05 for Type I IFN in All PBMC, CD8⁺ T, NK, and both monocyte subsets (attenuated in CD4⁺ T and B cells, FDR = 0.129) and for Type II IFN in CD4⁺ T, NK, and both monocyte subsets (borderline in All PBMC, *p* = 0.018, FDR = 0.0508; attenuated in B cells, FDR = 0.419). Primary MS yields zero FDR-significant shifts unadjusted or adjusted. | Donors (never individual cells) serve as biological replicates; zero-heavy Immune Regulatory donor medians (99.0% zero in COVID All PBMC, 100% in MS All PBMC and most compartments) reflect sparsity on an 11-gene checkpoint panel rather than absent regulatory biology; transcriptional ranks do not directly measure effector function. |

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

All figures are rendered programmatically from tracked `results/*.tsv` tables in [`R/m5_figures.R`](R/m5_figures.R) and exported in vector (`.pdf`, `.svg`) and publication raster (`300 DPI .png`) formats, with zero flat image files directly under `figures/` or `figures/supplementary/`.

### Main Figures (`figures/main/`)

| Figure | Title and Analytical Content | Exports | Primary Source Tables |
|---|---|---|---|
| **Fig. 1** | Study design schematic, verified cohort arms, primary donor age distributions, and mean 7-compartment PBMC composition | [PDF](figures/main/fig1_study_design_cohorts.pdf) · [SVG](figures/main/fig1_study_design_cohorts.svg) · [PNG](figures/main/fig1_study_design_cohorts.png) | [`m0_cohort_summary.tsv`](results/m0_cohort_summary.tsv), [`m2_composition_donor.tsv`](results/m2_composition_donor.tsv) |
| **Fig. 2** | Whole-PBMC differential expression volcanoes (including *ARHGEF25* audit), harmonized UMAPs, relative CLR composition, and cell-type pseudobulk DE counts | [PDF](figures/main/fig2_global_celltype_responses.pdf) · [SVG](figures/main/fig2_global_celltype_responses.svg) · [PNG](figures/main/fig2_global_celltype_responses.png) | [`m1_de_covid.tsv`](results/m1_de_covid.tsv), [`m2_composition_clr_tests.tsv`](results/m2_composition_clr_tests.tsv), [`m2_celltype_de_covid.tsv`](results/m2_celltype_de_covid.tsv) |
| **Fig. 3** | Common-universe 4-way pathway concordance (70 pathways), correlation-aware CAMERA comparison, and sensitivities S1–S6 | [PDF](figures/main/fig3_pathways_sensitivity.pdf) · [SVG](figures/main/fig3_pathways_sensitivity.svg) · [PNG](figures/main/fig3_pathways_sensitivity.png) | [`m4_cross_disease_pathways.tsv`](results/m4_cross_disease_pathways.tsv), [`m6_camera_prioritized_summary.tsv`](results/m6_camera_prioritized_summary.tsv), [`m4_sensitivity_summary.tsv`](results/m4_sensitivity_summary.tsv), [`m6_additional_sensitivity_summary.tsv`](results/m6_additional_sensitivity_summary.tsv) |
| **Fig. 4** | Bidirectional Seurat v5 reference projections (M3B), MetaNeighbor AUROC replicability (M3D), confusion matrices with unsupported PBMC routing, and donor bootstrap CIs | [PDF](figures/main/fig4_reference_mapping_replicability.pdf) · [SVG](figures/main/fig4_reference_mapping_replicability.svg) · [PNG](figures/main/fig4_reference_mapping_replicability.png) | [`m3b_mapping_metrics.tsv`](results/m3b_mapping_metrics.tsv), [`m6_m3b_donor_uncertainty.tsv`](results/m6_m3b_donor_uncertainty.tsv), [`m3d_metaneighbor_auroc.tsv`](results/m3d_metaneighbor_auroc.tsv) |
| **Fig. 5** | Single-cell UCell spatial heterogeneity (M3C), donor-level lineage shifts, covariate-adjusted donor signature OLS models, and multi-level UCell vs. pseudobulk concordance | [PDF](figures/main/fig5_cellular_signature_heterogeneity.pdf) · [SVG](figures/main/fig5_cellular_signature_heterogeneity.svg) · [PNG](figures/main/fig5_cellular_signature_heterogeneity.png) | [`m3c_ucell_donor_tests.tsv`](results/m3c_ucell_donor_tests.tsv), [`m6_signature_adjusted_models.tsv`](results/m6_signature_adjusted_models.tsv), [`m3c_ucell_vs_pseudobulk.tsv`](results/m3c_ucell_vs_pseudobulk.tsv) |

<details>
<summary><strong>Preview Figure 1:</strong> Study design, verified cohort arms, donor age distributions, and mean PBMC composition</summary>

<p align="center">
  <img src="figures/main/fig1_study_design_cohorts.png" alt="Figure 1: Study design, verified cohort arms, age distributions, and mean PBMC composition" width="100%" />
</p>

> **Figure 1 | Study design and verified cohort architecture.** Protocol-governed analytical workflow (**a**), verified biological donor and qualifying PBMC counts across primary, secondary, and excluded arms (**b**), primary donor age distributions (**c**), and mean seven-compartment PBMC proportions (**d**).

</details>

<details>
<summary><strong>Preview Figure 5:</strong> Single-cell UCell signature heterogeneity, covariate-adjusted donor models, and multi-level concordance</summary>

<p align="center">
  <img src="figures/main/fig5_cellular_signature_heterogeneity.png" alt="Figure 5: Single-cell UCell heterogeneity, donor-level shifts, adjusted OLS signature models, and pseudobulk concordance" width="100%" />
</p>

> **Figure 5 | Single-cell immune signature heterogeneity and donor-level concordance.** Spatial localization of single-cell type I interferon UCell scores (**a**), donor-level UCell shifts across all major lineages (**b**), covariate-adjusted donor signature linear models with 95% confidence intervals (**c**), and concordance between donor-aggregated UCell shifts and pseudobulk pathway enrichment (**d**).

</details>

<details>
<summary><strong>Supplementary Figure Suites (8 Figures across 7 Topics):</strong> <code>figures/supplementary/&lt;topic&gt;/</code></summary>

| Topic | Diagnostic Scope | Exports |
|---|---|---|
| `qc/` | Dual exact pseudobulk UMI conservation across all primary donors | [PDF](figures/supplementary/qc/supp_qc_pseudobulk_conservation.pdf) · [PNG](figures/supplementary/qc/supp_qc_pseudobulk_conservation.png) |
| `qc/` | *ARHGEF25* donor-level counts, batch localization, and leave-out influence audit | [PDF](figures/supplementary/qc/supp_qc_arhgef25_audit.pdf) · [PNG](figures/supplementary/qc/supp_qc_arhgef25_audit.png) |
| `whole_pbmc/` | Donor-level singscore distributions across 10 prespecified immune signatures | [PDF](figures/supplementary/whole_pbmc/supp_whole_pbmc_singscore_distributions.pdf) · [PNG](figures/supplementary/whole_pbmc/supp_whole_pbmc_singscore_distributions.png) |
| `single_cell/` | Cell-type pseudobulk eligibility coverage and canonical marker verification | [PDF](figures/supplementary/single_cell/supp_sc_celltype_eligibility_markers.pdf) · [PNG](figures/supplementary/single_cell/supp_sc_celltype_eligibility_markers.png) |
| `reference_mapping/` | Bidirectional M3B metrics, threshold sensitivity (0.50 / 0.60), and confusion matrices | [PDF](figures/supplementary/reference_mapping/supp_m3b_bidirectional_metrics_confusion.pdf) · [PNG](figures/supplementary/reference_mapping/supp_m3b_bidirectional_metrics_confusion.png) |
| `ucell/` | Donor-level M3C UCell Wilcoxon tests across all populations and signatures | [PDF](figures/supplementary/ucell/supp_m3c_ucell_donor_celltype_tests.pdf) · [PNG](figures/supplementary/ucell/supp_m3c_ucell_donor_celltype_tests.png) |
| `cross_disease/` | Cell-type-resolved cross-disease fgsea concordance across all 6 canonical lineages | [PDF](figures/supplementary/cross_disease/supp_m4_cross_disease_celltype_fgsea.pdf) · [PNG](figures/supplementary/cross_disease/supp_m4_cross_disease_celltype_fgsea.png) |
| `robustness/` | Targeted LODO stability intervals (104 COVID / 22 MS folds) and sensitivities S1–S6 | [PDF](figures/supplementary/robustness/supp_m4_lodo_and_sensitivities.pdf) · [PNG](figures/supplementary/robustness/supp_m4_lodo_and_sensitivities.png) |

</details>

**Compiled Scientific Deliverables (V2.1 & Preserved V1.0):**
- **V2.1 Executive Brief (3–4 pages):** [`report/v2_executive_brief.pdf`](report/v2_executive_brief.pdf) · [`report/v2_executive_brief.html`](report/v2_executive_brief.html) · source [`report/v2_executive_brief.qmd`](report/v2_executive_brief.qmd)
- **V2.1 Full Comparative Manuscript:** [`report/v2_report.pdf`](report/v2_report.pdf) · [`report/v2_report.html`](report/v2_report.html) · source [`report/v2_report.qmd`](report/v2_report.qmd) & [`report/v2_references.bib`](report/v2_references.bib)
- **Preserved V1.0 Brief & Manuscript:** [`report/executive_brief.pdf`](report/executive_brief.pdf) · [`report/report.pdf`](report/report.pdf) · Archived v1 figures preserved in [`figures/archive_v1/`](figures/archive_v1/README.md).

---

## V2.0 Three-Cohort Human Comparative Synthesis

Under [`V2_PROTOCOL.md`](V2_PROTOCOL.md), **V2.0** preserves every V1.0 baseline result (`M0–M6`, [`PROTOCOL.md`](PROTOCOL.md)) untouched while expanding the study across **eight modular analytical layers (`V2-M0`–`V2-M8`)**:

1. **Independent Sorted Bulk MS Validation (`GSE137143`, strictly human):** `144` unique UCSF RRMS and healthy control donors (`89` primary donors contributing `247` eligible profiles: `CD4+` T `63` vs `18`, `CD8+` T `62` vs `20`, `CD14+` monocytes `64` vs `20`) after excluding `55` non-RRMS donors, `9` marker-discordant GSMs (~1,000-fold lineage mismatch), and `8` samples absent from unified NCBI counts; high pipeline agreement (`edgeR` vs `limma-voom` $\rho = 0.94\text{--}0.96$; NCBI vs RSEM $\rho = 0.81\text{--}0.85$); `NAE1` elevated in sorted `CD8+` T cells (`logFC = +0.118, FDR = 0.039`, nominal in `CD4+` T cells `FDR = 0.123`).
2. **Fine-Grained MS PBMC Subclusters (`GSE144744`, `K=24`):** `19` DE-eligible subclusters resolve `0–5` DEGs each and `0/24` compositional shifts (`FDR < 0.05`) under both whole-PBMC and within-parent-lineage CLR tests and donor-level `UCell` scoring.
3. **Control-Pool `CellANOVA` Batch Integration (`E-MTAB-10026`, `GSE144744`):** Sanger (`11 COVID / 0 CTRL`) excluded from COVID control pools (`Cambridge + Ncl` `70` vs `23`); benchmarked strictly separately from DE against Uncorrected and `Harmony` (`PCA-only`, gene recovery `NA`). `CellANOVA` preserves batch mixing and cell identity with moderate continuous-expression concordance (median $\rho = 0.450$ vs Uncorrected $0.753$), reduces apparent raw IFN-$\alpha$ amplitude (`beta = +0.020` vs Uncorrected `+0.142`, reconciled by V2.1 scale-matched analysis below), and does not rescue MS corroboration against `GSE137143` ($\rho = 0.024$).
4. **Donor-Level `GSVA` (`2.0.0`), `PROGENy`, `CollecTRI` & Two-Dimensional Synthesis:** `GSVA` (`71` pathways) and `PROGENy`/`CollecTRI` reinforce pan-lineage Type I/II IFN, JAK-STAT, STAT1/STAT2/IRF9, and E2F activation in acute COVID-19 and highlight `22` `GSVA` pathways (including TLR1/2, TLR9, TNF/NF-$\kappa$B, IL-6/JAK/STAT3) in sorted `CD14+` MS monocytes alongside secondary MS scRNA–bulk monocyte concordance (`GSVA` $\rho = 0.429$, `74.6%` directional agreement). `ARHGEF25` shows no evidence of replication in tested bulk `CD4+` (`FDR = 0.739`) and `CD8+` (`FDR = 0.977`) T cells and is filtered/not formally tested in `CD14+` monocytes, and all `12` principal findings are classified with explicit within-cohort support and cross-cohort corroboration (`results/v2_m6_five_tier_evidence_synthesis.tsv`) with zero disease-specific overclaiming.
5. **Redesigned Nature-Family Figure Suite (`figures/v2_main/fig1..7`, `figures/v2_supplementary/`):** Seven 188 mm (`7.40 in`) main figures (`PDF`, `SVG`, `400 DPI PNG`) plus 13 diagnostic supplementary figures organized across 7 topic subdirectories (`gse137143_qc/`, `ms_fine/`, `cellanova/`, `gsva_multimethod/`, `decoupler/`, `replication/`, `v1_preserved/`).

### V2.1 Remediation, Verification & Collaborator Release (`2026-12-03`)

Following human oversight review of V2.0 (`476296a01db0b3048e2271b606361984011a235b`), a bounded **V2.1 remediation** was completed on `research/immunogenomics-v2` (leaving `main` untouched at `8a068679fdcfd44d6210b7605d8db744a25d74c5`—a V1 editorial commit modifying only 8 V1 editorial/log files 45 minutes after `v1.0-release` `a2b4f3182d58f6cddba71ae96c135de4da42e57e`, with zero V2 analytical changes):

- **Reconciled Unique Donor Accounting (`results/v2_donor_accounting_reconciled.tsv`):** `336` unique donors audited (`215` primary unique participants): `130` COVID-19 (`104` primary + `26` purely excluded, `10` primary donors with excluded repeats, `143` samples), `62` MS scRNA-seq (`22` primary + `19` secondary-only + `21` purely excluded, `9` secondary donors with post-natalizumab repeats, `71` samples, `204` lanes), and `144` MS sorted bulk (`89` primary + `55` purely excluded, `247` eligible compartment profiles across `76`/`6`/`7` donors contributing `3`/`2`/`1` compartments, `427` libraries). Institutional/geographic cohort separation supports independence without cryptographic identity linkage.
- **Cross-Modality Replication & Exploratory Highlights (`results/v2_m6_exploratory_candidate_highlights.tsv`):** Primary `11v11` correlations ($\rho = 0.026, -0.025, 0.018$) and secondary `20v21` correlations ($\rho = 0.099, 0.136, 0.153$) are both displayed in Figure 3a; exploratory top-50 directional candidates (`BRD4` in primary `CD4+`/`CD8+`; `TNFRSF9`, `RNF26`, `FBXO7` in secondary `CD8+`; `DAG1` in secondary monocytes) carry `n=50` BH scope and overlapping-donor caveats.
- **CellANOVA Equivalence & Scale-Matched Audit (`results/v2_m3_cellanova_equivalence_check.tsv`, `results/v2_m3_cellanova_scale_matched_ifn.tsv`):** Fast QR-SVD `_fast_calc_ME` is numerically equivalent to official `ca.model.calc_ME` on both `15,000`-cell subsets (`denoised` Pearson `>= 0.9999999`, subspace $\max\sin\theta \le 1.99 \times 10^{-4}$). Scale matching proves the `7.1x` raw IFN-$\alpha$ difference combines `~1.6x` gene z-score scaling and `~2.2x` standardized denoising attenuation (`+0.274` vs `+0.612` standardized effect; `86.5%` gene direction concordance). Held-out controls test out-of-control-pool batch-basis generalization (transductive HVG/scaling/ME/TE).
- **Collaborator-Ready Narrative & V2.1 Release Bundle:** Rewrote `report/v2_executive_brief.{qmd,pdf,html}` (`3–4` pages) and `report/v2_report.{qmd,pdf,html}` around the 7 scientific questions with full methodological citations and zero coding jargon, rebuilt via `python/v2_1_build_release.py` into `$SCRATCH_ROOT/releases/v2.1-collaborator-release/` (and compact persistent mirror in `~/archives/comparative-immunogenomics-v2.1/`), preserving V1 and V2.0 archives untouched.

---

## Workflow Architecture & Reproducibility

```mermaid
flowchart LR
    M0["M0 · Provenance & Count Integrity<br/>1.15M raw cells · diff = 0 · 192 ADT excised"]
    M1["M1 · Whole-PBMC Pseudobulk<br/>edgeR QL · common fgsea · 10 singscores"]
    M2["M2 · Cell-Type Resolution<br/>6 pops + Other_PBMC · CLR · lineage DE"]
    M3B["M3B · Seurat v5 Mapping<br/>Bidirectional · labels withheld"]
    M3C["M3C · Single-Cell UCell<br/>6 axes · donor-aggregated tests"]
    M3D["M3D · MetaNeighbor<br/>2,838 HVGs · AUROC replicability"]
    M4["M4 · Cross-Disease & Robustness<br/>4-way taxonomy · LODO · S1–S4"]
    M6["M6 · Remediation & Sensitivity<br/>CAMERA · S5–S6 · ARHGEF25 & SDRF audits"]
    M5["M5 · Figures, Report & Audit<br/>Figs 1–5 + 8 Supp · Quarto HTML/PDF"]

    M0 --> M1
    M0 --> M2
    M2 --> M3B
    M2 --> M3C
    M2 --> M3D
    M1 --> M4
    M2 --> M4
    M3C --> M4
    M4 --> M6
    M3B --> M5
    M3D --> M5
    M6 --> M5

    classDef data fill:#f4f6f9,stroke:#1f2937,stroke-width:1.4px,color:#111827
    classDef infer fill:#eef3f9,stroke:#2b4c7e,stroke-width:1.4px,color:#111827
    classDef xcohort fill:#f3eff8,stroke:#6b3fa0,stroke-width:1.4px,color:#111827
    classDef robust fill:#f9eff0,stroke:#9b2c2c,stroke-width:1.4px,color:#111827
    classDef report fill:#edf5f0,stroke:#2f6f4e,stroke-width:1.4px,color:#111827

    class M0 data
    class M1,M2 infer
    class M3B,M3C,M3D xcohort
    class M4,M6 robust
    class M5 report
```

### Infrastructure & Separation of Concerns

| Layer | Architecture & Discipline |
|---|---|
| **Lean Git Repository** | Tracks source code (`python/`, `R/`, `slurm/`), frozen [`PROTOCOL.md`](PROTOCOL.md), lockfiles (`pyproject.toml`, `uv.lock`, `envs/environment.yml`, `envs/environment.explicit.txt`, `envs/renv.lock`), compact `results/*.tsv`, vector/raster figures (`figures/`), Quarto report (`report/`), [`logs/execution_summary.tsv`](logs/execution_summary.tsv), [`AUDIT.md`](AUDIT.md), and `tests/`. **Zero** raw matrices, `.h5ad`, `.rds`, `.mtx`, `.gz`, or files `>25 MB` tracked. |
| **External Data & Environment Storage** | Raw SHA-256–verified archives, sparse milestone intermediates, isolated `uv` Python and Conda R/Bioconductor/Seurat/Quarto environments, and package caches remain outside version control (`SCRATCH_ROOT`) so the repository stays lightweight and portable. |
| **Slurm HPC Compute** | Substantial pipeline stages execute as reproducible Slurm batch jobs (`partition = standard`, `8` CPUs, `64 GB` RAM, `6h` walltime, zero GPU) sourcing [`slurm/submit_common.sh`](slurm/submit_common.sh), with automated resource accounting appended to [`logs/execution_summary.tsv`](logs/execution_summary.tsv). |

### Pinned Computational Stack

| Environment | Manager & Lockfiles | Pinned Core Packages |
|---|---|---|
| **Python** | `uv` ([`pyproject.toml`](pyproject.toml), [`uv.lock`](uv.lock)) | `Python 3.12.16`, `anndata`, `scanpy`, `h5py`, `scipy`, `pandas`, `pyarrow`, `pytest` |
| **R / Bioconductor / Quarto** | `Conda` + `renv` ([`envs/environment.yml`](envs/environment.yml), [`envs/environment.explicit.txt`](envs/environment.explicit.txt), [`envs/renv.lock`](envs/renv.lock)) | `R 4.4.3`, `edgeR 4.4.0`, `limma 3.62.1`, `fgsea 1.32.2`, `singscore 1.26.0`, `Seurat 5.5.1`, `UCell 2.10.1`, `MetaNeighbor 1.26.0`, `msigdbr 26.1.1`, `testthat 3.3.2`, `Quarto 1.11.9` |

<details>
<summary><strong>Slurm Execution Footprint &amp; Repository Layout</strong> (<code>27</code> jobs · <code>3.53</code> wall-hrs · peak <code>14.43 GB</code> RSS)</summary>

- **Compute Provenance ([`logs/execution_summary.tsv`](logs/execution_summary.tsv))**: All `27` substantial compute jobs ran on a Slurm HPC cluster (`partition = standard`, `8` CPUs, `32–64 GB` RAM, zero GPU), completing with exit code `0` across `M0–M6` in **`3.53` cumulative wall-hours** (`12,697 s`) with a peak memory footprint of **`14.43 GB` RSS**.
- **Automated Verification (`COMP_IMMUNO_STRICT=1 make test`)**: **33 independent test cases** (`15` `pytest` functions + `18` `testthat` `test_that()` blocks) executing >200,000 individual row-level schema, numeric, conservation, and language-hygiene assertions.

```text
comparative-immunogenomics/
├── PROTOCOL.md & V2_PROTOCOL.md # Pre-specified V1 & V2 protocols frozen before DE
├── AUDIT.md                     # Step-by-step independent reviewer audit guide (V1 + V2)
├── PRESERVATION.md              # Input checksums, scratch intermediate inventory & archive manifest
├── Makefile                     # Portable local + Slurm HPC orchestration & strict V1/V2 test targets
├── pyproject.toml & uv.lock     # Locked Python environment specification
├── envs/                        # Conda environment.yml, explicit spec, renv.lock & V2 env specs
├── python/                      # V1 M0–M6 + V2 CellANOVA & collaborator release packager
├── R/                           # V1 M1–M6 + V2 M1–M7 (edgeR, voom, CAMERA, fgsea, GSVA, decoupleR, MetaNeighbor, figures)
├── slurm/                       # Standardized Slurm HPC sbatch scripts (V1 + V2)
├── results/                     # Compact auditable TSV summaries (m0..m6 & v2_m1..v2_m6)
├── figures/
│   ├── main/ & supplementary/   # Preserved V1 figures (Figs 1–5 + 8 Supp across 7 topics)
│   ├── v2_main/                 # V2 Nature-family Main Figures 1–7 (.pdf, .svg, 400 DPI .png)
│   ├── v2_supplementary/        # V2 supplementary figures across 7 topic directories (zero flat files)
│   └── archive_v1/              # Archived v1 main figures for traceability
├── report/                      # V1 & V2 Quarto executive briefs, full reports, LaTeX headers & BibTeX
├── logs/                        # Slurm execution_summary.tsv (V1) & v2_execution_summary.tsv (V2)
└── tests/                       # V1 (pytest + testthat) & V2 (tests/v2_pytest + tests/v2_testthat) strict suites
```

</details>

---

## Methodological Rigor & Non-Overclaiming Guardrails

| Common Comparative Single-Cell Pitfall | Enforced Safeguard and Independent Audit Trail |
|---|---|
| **Post-hoc analytical drift** | The core analysis protocol and additive amendments were frozen in [PROTOCOL.md](PROTOCOL.md) strictly prior to any differential expression commit, verified chronologically by automated repository history tests ([tests/pytest/test_outputs_schema.py](tests/pytest/test_outputs_schema.py)). |
| **Count distortion and non-RNA modality leakage** | Chunked sparse validation confirms nonnegative finite integer UMI counts, excises all 192 antibody-derived tag features in E-MTAB-10026, and enforces exact zero-discrepancy pseudobulk sum conservation across all 126 primary donors ([results/m0_count_integrity.tsv](results/m0_count_integrity.tsv), [results/m1_pseudobulk_conservation.tsv](results/m1_pseudobulk_conservation.tsv)). |
| **Cell or lane pseudoreplication and false pairing** | Biological donors (never individual cells or technical sequencing lanes) serve as the unit of statistical inference, collapsing 204 multiple sclerosis libraries to 71 biological samples. Paired-label verification confirmed zero donor overlap between MS cases and controls, preventing spurious paired models, while sex was omitted in the all-female primary MS arm ([results/m1_model_diagnostics.tsv](results/m1_model_diagnostics.tsv), [results/m6_ms_matched_stratum_audit.tsv](results/m6_ms_matched_stratum_audit.tsv)). |
| **Imputed differential expression and invalid standard errors** | All quasi-likelihood negative binomial models operate strictly on untouched raw UMI pseudobulk counts (never batch-integrated or imputed matrices, and never misrepresented as bulk RNA-seq) with zero approximate standard errors derived from quasi-likelihood *F* statistics ([R/common/edgeR_utils.R](R/common/edgeR_utils.R)). |
| **Single-cohort fragile signals and inter-gene correlation inflation** | Targeted leave-out auditing exposed that *ARHGEF25* in primary MS is a fragile two-donor-associated finding confined to two healthy controls in one batch ([results/m6_arhgef25_influence.tsv](results/m6_arhgef25_influence.tsv)); a complementary correlation-aware CAMERA sensitivity analysis preserved directional concordance while showing that pathway significance is sensitive to statistical formulation and inter-gene correlation assumptions ([results/m6_camera_prioritized_summary.tsv](results/m6_camera_prioritized_summary.tsv)). |
| **Power-asymmetry fallacies and uncalibrated transfer scores** | Cross-disease classification is restricted strictly to the 12,005 common tested genes and 70 pathways, ensuring single-cohort candidates never imply disease specificity under asymmetric power (*n* = 104 versus 22) and unresolved signals never imply a demonstrated null ([results/m4_cross_disease_pathways.tsv](results/m4_cross_disease_pathways.tsv)). Blind reference mapping confirmed that >93% of unsupported PBMC subsets still score ≥ 0.50, establishing raw scores as uncalibrated similarity metrics rather than probabilities or novel cell states ([results/m3b_mapping_metrics.tsv](results/m3b_mapping_metrics.tsv)). |
| **Clinical, causal, or compositional overclaiming** | Centered log-ratio tests across seven compartments reflect strictly **relative composition** (never absolute blood cell counts); UCell and singscore capture transcriptional enrichment rather than direct effector function; secondary MS1 donors are always identified as **previously treated**; all findings remain observational and hypothesis-generating, with no external validation, causal mechanism, validated biomarker, or clinical utility claimed. |

For step-by-step independent verification commands covering every safeguard above, consult [AUDIT.md](AUDIT.md) or run `COMP_IMMUNO_STRICT=1 make test`.

---

## Data and Software Licensing and Redistribution

- **Public Primary Datasets (Not Redistributed in Git):** Raw single-cell expression archives remain subject to the terms of their originating repositories, **ArrayExpress / BioStudies `E-MTAB-10026`** (Stephenson *et al.*, 2021) and **NCBI GEO `GSE144744`** (Kaufmann *et al.*, 2021). Raw matrices and `.h5ad`/`.rds` intermediates are never committed to version control; they are retrieved reproducibly with SHA-256 verification via [`python/m0_download.py`](python/m0_download.py) into external `SCRATCH_ROOT` storage.
- **Curated Pathway Gene Sets:** Hallmark and Reactome gene-set definitions are retrieved programmatically via `msigdbr 26.1.1` from the **Molecular Signatures Database (MSigDB)** under **CC-BY 4.0** terms, retaining exact version provenance in `results/`.
- **Third-Party Software Stack:** All analysis dependencies are open-source scientific packages (`R`/Bioconductor packages `edgeR`, `limma`, `fgsea`, `singscore`, `UCell`, `MetaNeighbor` under GPL/Artistic/MIT licenses; `Seurat` under MIT; Python `anndata`/`scanpy`/`scipy`/`pandas`/`pytest` under BSD/MIT licenses) pinned in [`pyproject.toml`](pyproject.toml), [`uv.lock`](uv.lock), [`envs/environment.yml`](envs/environment.yml), and [`envs/renv.lock`](envs/renv.lock).
- **Repository Access:** This repository is maintained as **private** for collaborator review and internal reproducibility.

---

## References

1. Stephenson, E. *et al.* Single-cell multi-omics analysis of the immune response in COVID-19. *Nature Medicine* **27**, 904–916 (2021). [doi:10.1038/s41591-021-01329-2](https://doi.org/10.1038/s41591-021-01329-2) · ArrayExpress `E-MTAB-10026`.
2. Kaufmann, M. *et al.* Identifying CNS-colonizing T cells as potential therapeutic targets to prevent progression of multiple sclerosis. *Med* **2**, 296–312 (2021). [doi:10.1016/j.medj.2021.01.006](https://doi.org/10.1016/j.medj.2021.01.006) · GEO `GSE144744`.
3. Robinson, M. D., McCarthy, D. J. & Smyth, G. K. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics* **26**, 139–140 (2010).
4. Chen, Y., Lun, A. T. L. & Smyth, G. K. From reads to genes to pathways: differential expression analysis of RNA-Seq experiments using Rsubread and the edgeR quasi-likelihood pipeline. *F1000Research* **5**, 1438 (2016).
5. Ritchie, M. E. *et al.* limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research* **43**, e47 (2015). [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007).
6. Law, C. W., Chen, Y., Shi, W. & Smyth, G. K. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biology* **15**, R29 (2014). [doi:10.1186/gb-2014-15-2-r29](https://doi.org/10.1186/gb-2014-15-2-r29).
7. Wu, D. & Smyth, G. K. Camera: a competitive gene set test accounting for inter-gene correlation. *Nucleic Acids Research* **40**, e133 (2012). [doi:10.1093/nar/gks461](https://doi.org/10.1093/nar/gks461).
8. Korotkevich, G. *et al.* Fast gene set enrichment analysis. *bioRxiv* 060012 (2021).
9. Foroutan, M. *et al.* Single sample scoring of molecular phenotypes. *BMC Bioinformatics* **19**, 404 (2018).
10. Hao, Y. *et al.* Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nature Biotechnology* **42**, 293–304 (2024).
11. Andreatta, M. & Carmona, S. J. UCell: robust and scalable single-cell gene signature scoring. *Computational and Structural Biotechnology Journal* **19**, 3796–3798 (2021).
12. Crow, M., Paul, A., Ballouz, S., Huang, Z. J. & Gillis, J. Characterizing the replicability of cell types defined by single cell RNA-sequencing data using MetaNeighbor. *Nature Communications* **9**, 884 (2018).
13. Aitchison, J. *The Statistical Analysis of Compositional Data* (Chapman and Hall, 1986).

---

## Citation

If you build upon this comparative workflow, audit structure, or reproducible analysis code, please cite this repository alongside the original COVID-19 (Stephenson *et al.*, 2021) and multiple sclerosis (Kaufmann *et al.*, 2021) PBMC studies:

```bibtex
@misc{comparative_immunogenomics_2026,
  title        = {Comparative Immunogenomics of Acute COVID-19 and Treatment-Naive Multiple Sclerosis Peripheral Blood Mononuclear Cells},
  author       = {{DataCenter-NMC}},
  year         = {2026},
  howpublished = {\url{https://github.com/DataCenter-NMC/comparative-immunogenomics}},
  note         = {Protocol-governed donor-level PBMC scRNA-seq comparative analysis across E-MTAB-10026 and GSE144744}
}
```
