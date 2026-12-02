# Comparative Immunogenomics Analysis Protocol

**Protocol Status:** Frozen Pre-DE Core Protocol + Timestamped Additive Amendment (M3B, M3C, M3D)  
**Core Protocol Frozen:** 2026-12-02T04:16:00Z (Commit `M0a`, prior to any data download verification refinement or disease-associated differential expression)  
**Repository:** `/dartfs-hpc/rc/home/c/f008hzc/projects/comparative-immunogenomics` (`git@github.com:DataCenter-NMC/comparative-immunogenomics.git`)  
**Scratch Root:** `/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics`

---

## Part I. Core Frozen Protocol (R1–R7)

### 1. Study Scope & Non-Negotiable Exclusions (R1)
1. **Approved Datasets Only**:
   - **COVID-19 PBMC scRNA-seq**: Stephenson et al., *Nature Medicine* 2021 (`doi:10.1038/s41591-021-01329-2`), ArrayExpress / BioStudies `E-MTAB-10026` (`covid_portal_210320_with_raw.h5ad`, `E-MTAB-10026.sdrf.txt`, `E-MTAB-10026.idf.txt`), with CELLxGENE collection `ddfad306-714d-4cc0-9985-d9072820c530` (`fe2e847c-1602-4f1b-86a4-112e4dc7a8e3`) strictly as download fallback if BioStudies is unreachable.
   - **Multiple Sclerosis (MS) PBMC scRNA-seq**: Kaufmann et al., *Med* 2021 (`PMC7966680`), GEO `GSE144744` (`GSE144744_RNA_counts.tar.gz`, `GSE144744_metadata_per_cell.csv.gz`, `GSE144744_metadata_per_sample.csv.gz`).
2. **Strict Exclusions**:
   - Human PBMC **RNA** expression only. No cross-species analyses, no additional disease cohorts, no non-RNA modalities (specifically exclude `Antibody Capture` ADT features in `E-MTAB-10026`), no FASTQ reprocessing, no novel ML/DL methods, no mandatory joint batch-corrected integration (`Harmony`, `scVI`, `RPCA` joint integration), and no external validation cohorts.
3. **Cohort Selection Rules**:
   - **COVID-19 Primary**: Symptomatic acute COVID-19 cases versus unstimulated healthy controls. Strictly **one qualifying biological sample per donor** (deterministic selection rule to be verified against observed metadata columns in M0b prior to M1). Exclude asymptomatic cases, non-COVID respiratory/systemic illnesses (e.g., non-COVID sepsis, intravenous/flu/LPS-challenged controls), and experimental stimulation arms.
   - **MS Primary (`RRMS_HI`)**: Strictly treatment-naive, female-only `RRMS_HI` cohort (`MS2` vs. `HI2`, target 11 RRMS vs. 11 healthy controls). **Sex MUST NOT be included as a covariate** in the primary MS model.
   - **MS Secondary Sensitivity**: Combined `MS1 + MS2` vs. `HI1 + HI2` (target 20 vs. 21 donors), adjusting for identifiable demographic and technical covariates. `MS1` patients were previously treated and MUST NEVER be described as treatment-naive.
   - **MS Exclusions**: `PPMS` (`PPMS_HI` / `HI3`) and post-natalizumab (`MS1_nat`) are excluded from all mandatory deliverables.

### 2. Data Acquisition, Provenance, Storage & Count Integrity (R2)
1. **Storage & Slurm Execution**: All raw downloads, extracted files, intermediates, Conda/R environments, and package caches reside under `/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/`. Login nodes (`polaris8`) run only lightweight edits, git, metadata checks, `sbatch`, and fast unit tests. Heavy installs, downloads, matrix checks, DE, mapping, scoring, and figure/report rendering run on Slurm (`discovery8`, account `free`, partition `standard`).
2. **Provenance**: `results/provenance_manifest.tsv` records `dataset`, `filename`, `source_url`, `fallback_used`, `version_or_release`, `download_date_utc`, `bytes`, `sha256`, `published_checksum_or_etag`, `role`, and `local_scratch_path`.
3. **Count Integrity & Sparse Processing**:
   - Verify raw expression layers contain nonnegative finite integer UMI counts (`counts >= 0` and `counts == floor(counts)`) via chunked `h5py` CSR reading (avoiding `anndata` backed `adata.raw.X` slicing and never densifying full cell-by-gene matrices).
   - Filter `E-MTAB-10026` strictly to `feature_types == "Gene Expression"` (zero `Antibody Capture` ADT features retained).
   - Verify RNA feature alignment across layers/libraries and exact barcode-to-metadata correspondence.
   - Aggregate technical sequencing lanes (`sample_10X` rows sharing `sample`/`donor` in `GSE144744`) by summing raw UMI counts so technical lanes are never treated as independent biological replicates.
   - Verify dual exact pseudobulk sum conservation (`diff == 0`) at both the native RNA feature ID level and the deduplicated HGNC gene symbol level (after discarding blank/unmapped symbols and summing raw integer UMI counts across duplicate native IDs mapping to the same HGNC symbol).

### 3. Whole-PBMC Statistical Modeling & Immune Pathway Profiling (R3)
1. **Whole-PBMC Pseudobulk DE**:
   - Aggregate raw UMI counts per donor (1 column per donor; never misrepresent whole-PBMC pseudobulk as bulk RNA-seq).
   - Analyze each disease independently against its own healthy control group using `edgeR`: `DGEList` -> `filterByExpr(y, design)` -> `calcNormFactors(y, method = "TMM")` -> `estimateDisp(y, design, robust = TRUE)` -> `glmQLFit(y, design, robust = TRUE)` -> `glmQLFTest` -> Benjamini-Hochberg FDR (`FDR < 0.05`).
   - **Prohibition on Invalid SEs**: NEVER compute `logFC` standard errors via `abs(logFC) / sqrt(F)`. Cross-disease comparisons use descriptive effect-size concordance, directional agreement, shared significant responses, and pathway-level comparisons (or `limma::voom` only if formal CIs are needed).
   - **Model Diagnostics**: Before fitting, verify full design-matrix rank (`rank == ncol(design)`), covariate overlap, positive residual degrees of freedom (`N - rank > 0`), disease-status contrast estimability, and true biological pairing status (`true_biological_pairing`; never treat sequencing batch/lane/hash/pool identifiers as matched biological pairs).
2. **Common-Universe Ranked GSEA (`fgsea`)**:
   - Post-DE barrier (`R/m1_pathway.R`): Intersect `filterByExpr`-passing HGNC symbols from COVID-19 and MS primary DE results (`common_universe`). Annotate `in_common_universe` on both DE tables and run `fgsea::fgseaMultilevel` (fixed `set.seed(20261202)`, `minSize = 15`, `maxSize = 500`) ranked by `sign(logFC) * sqrt(F)` restricted strictly to `common_universe`, using versioned `msigdbr` Hallmark (`H`) and prespecified Reactome (`C2:CP:REACTOME`) immune gene sets.
3. **Donor-Level `singscore` (10 Prespecified Signatures)**:
   - Score donor-level `edgeR::cpm(y, log = TRUE, prior.count = 1)` using `singscore::simpleScore` across:
     1. `IFN_alpha`: `HALLMARK_INTERFERON_ALPHA_RESPONSE`
     2. `IFN_gamma`: `HALLMARK_INTERFERON_GAMMA_RESPONSE`
     3. `Inflammatory`: `HALLMARK_INFLAMMATORY_RESPONSE`
     4. `TNF_NFkB`: `HALLMARK_TNFA_SIGNALING_VIA_NFKB`
     5. `IL6_JAK_STAT3`: `HALLMARK_IL6_JAK_STAT3_SIGNALING`
     6. `Antigen_Presentation`: `REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION` $\cup$ `REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION` (shared prespecified union, identical to M3C `Antigen_Presentation`)
     7. `Complement`: `HALLMARK_COMPLEMENT`
     8. `T_Cell_Activation`: `REACTOME_TCR_SIGNALING`
     9. `B_Cell_Signaling`: `REACTOME_SIGNALING_BY_THE_B_CELL_RECEPTOR_BCR`
     10. `Cytotoxicity`: `{PRF1, GZMA, GZMB, GZMH, GZMK, GNLY, NKG7, FASLG, CTSW}` (shared canonical set, identical to M3C `Cytotoxicity`)
   - Test case vs. control differences across donors via two-sided Wilcoxon rank-sum test + BH FDR (`wilcox_fdr`). Do not interpret transcriptional scores as direct measures of immune function or clinical health.

### 4. Single-Cell Annotation, Composition & Cell-Type Pseudobulk (R4)
1. **Six Major Populations + `Other_PBMC`**:
   - Harmonize author annotations deterministically in both datasets to `CD4_T`, `CD8_T`, `B`, `NK`, `Classical_Mono`, `Nonclassical_Mono`, and `Other_PBMC` (qualifying PBMC populations retained in composition denominators; non-PBMC contaminants/platelets/RBCs/doublets excluded if flagged by author QC).
   - Verify annotations against canonical marker genes (`results/m2_marker_verification.tsv`) and downsampled UMAP visualizations (`<= 40,000` cells/dataset; visualization-only Scanpy UMAP fallback on the downsampled subset if author UMAP coordinates are absent).
2. **Relative Composition & CLR**:
   - Compute donor-level proportions over $K = 7$ populations (`N_d` includes `Other_PBMC`).
   - Prespecified zero-count replacement: $p'_{d,k} = (n_{d,k} + 0.5) / (N_d + 7 \times 0.5)$; $\text{CLR}_{d,k} = \log(p'_{d,k}) - \frac{1}{7}\sum_{j=1}^7 \log(p'_{d,j})$.
   - Interpret strictly as **relative composition**, never absolute cell abundance.
3. **Cell-Type Pseudobulk DE & Pathway Barrier**:
   - Aggregate raw UMI counts per `(donor, cell_type)` for the 6 major populations.
   - Preliminary eligibility thresholds: `>= 30` qualifying cells per donor-cell-type AND `>= 5` eligible donors in BOTH comparison groups (`results/m2_celltype_eligibility.tsv`). Any post-M0 adjustment requires a dated amendment in `PROTOCOL.md`.
   - Individual cells are NEVER treated as independent biological replicates.
   - Post-DE barrier (`R/m2_pathway.R`): For cell types eligible in both cohorts, run `fgseaMultilevel` on the intersected `filterByExpr` universe (`universe_scope = "common_celltype_universe"`); if eligible in only one cohort, use `universe_scope = "single_cohort_only"`.

### 5. Cross-Disease Comparison, Targeted LODO & Mandatory Sensitivity Analyses (R6)
1. **Cross-Disease 4-Way Classification**:
   - Evaluated strictly on common tested genes (`results/m4_cross_disease_genes.tsv`) and common tested pathways (`results/m4_cross_disease_pathways.tsv`):
     - `supported_shared`: significant (`FDR < 0.05` / `padj < 0.05`) in BOTH diseases with same direction.
     - `supported_divergent`: significant in BOTH diseases with opposite direction.
     - `condition_enriched_candidate`: significant in one disease (`FDR < 0.05`) and nonsignificant in the other (reported strictly as a candidate without claiming disease specificity or null effect in the nonsignificant disease).
     - `unresolved`: nonsignificant in both diseases (never classified as demonstrated null).
   - Never treat correlated genes as independent observations.
2. **Targeted Leave-One-Donor-Out (LODO)**: Restricted to prioritized immune signatures/pathways (`singscore_diff` and `fgsea_nes`), reporting `full_diff`, `lodo_min_diff`, `lodo_median_diff`, `lodo_max_diff`, `n_donors_tested`, and `n_sign_flips`.
3. **Four Mandatory Sensitivity Analyses**:
   1. Adjusted vs. unadjusted models (`~ group`).
   2. Combined RRMS (`MS1+MS2` vs. `HI1+HI2`, adjusted for identifiable covariates, explicitly noting `MS1` prior treatment) vs. primary (`MS2` vs. `HI2`).
   3. Female-only COVID-19 comparison (if feasible with sufficient donors and identifiable covariates).
   4. COVID-19 severity stratification (if feasible).

---

## Part II. Additive Protocol Amendment — 2026-12-02T04:08:01Z (R7–R10: M3B, M3C, Optional M3D)

*This additive amendment incorporates the user-approved M3B, M3C, and optional M3D supplementary modules and Figure 5/reporting deliverables without altering the primary raw-count inferential pipeline in Part I.*

### A1. M3B — Cross-Cohort Reference Mapping and Automated Label Transfer (R7)
1. **Framework & Scope**:
   - Implemented with **Seurat v5** unified single-layer `Assay5` (`RNA` layer joined via `JoinLayers()`), `uwot` (`RunUMAP(..., return.model = TRUE)`), `FindTransferAnchors`, `TransferData`, and `MapQuery` using ONLY `E-MTAB-10026` and `GSE144744`.
   - **Primary Direction (`covid_ref_to_ms`)**: COVID-19 unstimulated healthy controls (`reference`) $\rightarrow$ eligible MS cases & controls (`query`, cleanly stratified by `cohort_subset`: `MS2_vs_HI2` primary vs. `MS1_vs_HI1` / combined).
   - **Reverse Direction (`ms_ref_to_covid`)**: MS healthy controls (`HI2` / `HI1+HI2`) $\rightarrow$ COVID-19 eligible cases & controls, executed if computationally and scientifically feasible.
2. **Strict Query Label Isolation & Sampling**:
   - Harmonize unique shared human HGNC gene symbols (`intersect(genes_covid, genes_ms)`).
   - **Reference Subset**: Donor- and cell-type-balanced representative subset (~20,000–35,000 cells) across the 6 major populations, with fixed reference PCA (`dims = 1:30`) and UMAP (`return.model = TRUE`).
   - **Query Subset**: **Donor-balanced unstratified random sampling** (equal cap per donor with ZERO access to query author cell-type labels). Query author annotations are stored solely in `$SCRATCH_ROOT/intermediates/m3b/query_eval_labels.tsv` and merged ONLY post-mapping for evaluation.
   - Unmatched query populations (`Other_PBMC`) are tracked explicitly across `query_subset` strata (`matched_6pop`, `unmatched_other_pbmc`, `all_qualifying`).
3. **Evaluation & Non-Overclaiming Guardrails**:
   - Apply prespecified rejection threshold `prediction.score.max < 0.50` (`rejected_unassigned`), plus `0.60` sensitivity check.
   - Perform held-out reference-donor mapping (~20% of reference healthy donors held out and mapped onto remaining reference donors) to benchmark within-cohort confidence/rejection (`results/m3b_heldout_ref_eval.tsv`).
   - Report overall agreement (`raw` and `accepted`), balanced accuracy, macro-F1, per-cell-type precision/recall/F1, row-normalized confusion matrices, donor-level summaries, coverage/rejection rates, reference-projected UMAPs, and disease-vs-control mapping-confidence comparisons stratified by `cohort_subset`.
   - **Scientific Boundaries**: Transferred labels are supplementary evaluation only; original raw counts and author annotations remain unchanged for all primary inferential DE/composition analyses. Raw prediction scores MUST NOT be interpreted as calibrated probabilities or accuracy, and lower mapping confidence MUST NOT be automatically interpreted as evidence of novel or disease-specific cell states.

### A2. M3C — Individual-Cell Immune Signature Scoring via `UCell` (R8)
1. **Exact Prespecified Gene Sets (Compatible HGNC Universe)**:
   - Execute `UCell::ScoreSignatures_UCell(..., maxRank = 1500, BPPARAM = BiocParallel::SerialParam())` chunked by donor or 10,000–20,000 cell batches on the shared compatible HGNC gene universe across both cohorts:
     1. `Type_I_IFN`: `HALLMARK_INTERFERON_ALPHA_RESPONSE`
     2. `Type_II_IFN`: `HALLMARK_INTERFERON_GAMMA_RESPONSE`
     3. `Inflammatory`: `HALLMARK_INFLAMMATORY_RESPONSE`
     4. `Antigen_Presentation`: `REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION` $\cup$ `REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION` (identical to M1 `singscore`)
     5. `Cytotoxicity`: `{PRF1, GZMA, GZMB, GZMH, GZMK, GNLY, NKG7, FASLG, CTSW}` (identical to M1 `singscore`)
     6. `Immune_Regulatory`: `{CTLA4, PDCD1, LAG3, TIGIT, HAVCR2, BTLA, FOXP3, IL10, TGFB1, CD274, IDO1}`
   - Document signature provenance, gene counts, shared coverage, and missing genes per dataset (`results/m3c_ucell_geneset_provenance.tsv`).
2. **Donor-Level Inference & Pseudobulk Comparison**:
   - Aggregate scores per `(donor, cell_type)` (6 major pops + `Other_PBMC`) AND `(donor, All_PBMC)` (`results/m3c_ucell_donor_celltype.tsv`).
   - Disease-vs-control comparisons (`results/m3c_ucell_donor_tests.tsv`) MUST treat **donors** (not individual cells) as independent biological replicates (Wilcoxon rank-sum + BH FDR). Compare against M1/M2 pseudobulk `fgsea` NES & `singscore` (`results/m3c_ucell_vs_pseudobulk.tsv`).

### A3. M3D — Optional Cell-Type Replicability via `MetaNeighbor` (R9)
- Optional and nonblocking. If `MetaNeighbor` installs cleanly, run `MetaNeighborUS(..., fast_version = TRUE)` on balanced representative subsets across the 6 major populations (`study_id` = dataset) to produce an AUROC cross-cohort similarity matrix (`results/m3d_metaneighbor_auroc.tsv`). Do NOT add Harmony, RPCA joint integration, or scVI. If infeasible or blocked, record `status = "deferred"` explicitly without blocking M3B/M3C/M4/M5.

### A4. Updated Figures & Scientific Reporting (R10)
- Generate **Figure 5: Cross-Cohort Immune Cell Annotation Transfer and Cellular Signature Heterogeneity** alongside Figures 1–4 in PDF, SVG, and 300-DPI PNG, update `report/report.qmd` (HTML + PDF), `README.md`, `AUDIT.md`, and environment lockfiles.

---

## Part III. M0b Pre-DE Verification Refinement (Pending M0 Execution)
*To be populated after `m0_verify_covid.py` and `m0_verify_ms.py` complete on Slurm and committed in `M0b` prior to any M1 differential expression work:*
- Exact verified COVID-19 (`E-MTAB-10026`) and MS (`GSE144744`) metadata column names and cohort filters.
- Exact deterministic 1-sample-per-donor tie-break rule for `E-MTAB-10026`.
- Exact biological pairing verification findings for `match` / `batch_pair` / `exp_name` / `HASH` in `GSE144744`.
- Exact native-to-HGNC feature mapping counts, duplicate-symbol summation totals, and unmapped UMI fractions.
