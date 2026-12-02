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
- Generate **Figure 5: Cross-Cohort Immune Cell Annotation Transfer and Cellular Signature Heterogeneity** alongside Figures 1–4 in PDF, SVG, and 300-DPI PNG (`figures/main/fig1_*..fig5_*`, with supplementary diagnostics under `figures/supplementary/<topic>/`), update `report/report.qmd` (HTML + PDF), `README.md`, `AUDIT.md`, and environment lockfiles (`pyproject.toml`, `uv.lock`, `envs/environment.yml`, `envs/environment.explicit.txt`, `envs/renv.lock`).

---

## Part III. M0b Pre-DE Verification Refinement (Frozen 2026-12-02T06:43:00Z, Prior to M1 DE)

### 1. Verified COVID-19 (`E-MTAB-10026`) Schema, Raw Layer & Selection Rule
- **Raw Expression Layer & RNA-Only Filter**: Raw nonnegative finite integer UMI counts (`min = 1`, `max = 47,487`, `nnz = 856,243,643` across `647,366` cells) reside in **`/layers/raw`** (whereas `/X` holds log-normalized floats). `var` (`24,929` features) and `feature_types` split cleanly into `24,737` `Gene Expression` RNA features and `192` `Antibody Capture` ADT features; all `192` ADT features are strictly excluded.
- **Verified `obs` Metadata Columns**:
  - Sample ID: `sample_id` (`143` unique; `141/143` matched directly to `E-MTAB-10026.sdrf.txt` `Source Name` / `Assay Name`).
  - Donor ID: `patient_id` (`130` unique donors).
  - Disease & Severity Status: `Status` (`Covid`, `Healthy`, `Non_covid`, `LPS`) and `Status_on_day_collection_summary` (`Mild`, `Moderate`, `Severe`, `Critical`, `Asymptomatic`, `Healthy`, `Non_covid`, `LPS_90mins`, `LPS_10hours`).
  - Longitudinal & Covariate Columns: `Collection_Day` (`D0`, `D7`, `D9`, `D12`, `D13`, `D28`), `Resample` (`Initial`, `Resample`), `Sex` (`Female`, `Male`), `Age_interval` (`(20, 29]`..`(90, 99]`), `Site` (`Cambridge`, `Ncl`, `Sanger`), `Smoker`, `Swab_result`, `time_after_LPS`.
  - Author Cell Annotations: `full_clustering` (51 fine clusters, mapped deterministically in `python/common/cell_types.py`; `Platelets`, `RBC`, `HSC_erythroid`, and `B_malignant` mapped to `Excluded_NonPBMC`).
- **Deterministic 1-Sample-Per-Donor Tie-Break Rule**:
  - Qualifying cases (`COVID`): `Status == "Covid"` or `Status_on_day_collection_summary %in% {"Mild", "Moderate", "Severe", "Critical"}`, excluding `Asymptomatic`, `Non_covid`, and `LPS*`.
  - Qualifying controls (`CTRL`): `Status_on_day_collection_summary == "Healthy"` and not `LPS`.
  - Across `114` qualifying samples from `104` unique donors (`10` donors with longitudinal resamples), select **1 biological sample per donor** by: (1) earliest numeric `Collection_Day` (`D0` < `D7` < ...), (2) largest `n_cells_qualifying`, (3) lexicographically smallest `sample_id`.
  - **Final Verified COVID-19 Primary Cohort**: **`81` acute symptomatic `COVID` donors** (`81` samples; `476,008` raw cells; `459,799` qualifying PBMC cells; `38F / 43M`; `Mild=23, Moderate=30, Severe=13, Critical=15`; median age midpoint `54.5`, IQR `30.0`) vs. **`23` unstimulated `CTRL` donors** (`23` samples; `95,754` raw cells; `94,008` qualifying PBMC cells; `12F / 11M`; median age midpoint `44.5`, IQR `20.0`).
  - **Covariate Overlap Finding (`Site`)**: `Cambridge` (`28 COVID / 11 CTRL`) and `Ncl` (`42 COVID / 12 CTRL`) include both cases and controls, whereas **`Sanger` (`11 COVID / 0 CTRL`) has zero controls**. Including `Site` in `~ 0 + group + Site + Sex + Age_interval` remains full-rank (`Sanger` absorbed by `SiteSanger`; contrast estimated from `Cambridge` + `Ncl`) and will be explicitly audited alongside unadjusted/sensitivity models.

### 2. Verified MS (`GSE144744`) Schema, Lane Structure & Biological Pairing Finding
- **Raw Archive & Integrity**: `GSE144744_RNA_counts.tar.gz` extracts a single unified sparse 10x matrix (`RNA_counts/{matrix.mtx, barcodes.tsv, genes.tsv}`) with `497,705` cells x `15,354` RNA features (`nnz = 529,680,471`; exact nonnegative integers `min = 1`, `max = 4,455`, `max_frac = 0.0`). All `497,705` `cell_names` (`{sample_10X}-{barcode}`) match `barcodes.tsv` `1:1` with `max(|nCount_RNA - rowSum|) == 0`.
- **Verified Metadata Columns**:
  - Sample/lane table (`GSE144744_metadata_per_sample.csv.gz`, `204` rows): `donor`, `sample`, `sample_10X`, `HASH`, `match`, `batch_pair`, `group`, `cohort`, `V_10X`, `exp_name`, `age_sampling`, `sex`, `EDSS`, `prev_treatments`, `natalizumab_treatment`, `molecule`. (`sample_date` and `birth_year` are stripped from clean intermediates and never committed.)
  - Cell table (`GSE144744_metadata_per_cell.csv.gz`, `497,705` cells): `basictype` (`t_cells`, `monocytes`, `nk_cells`, `b_cells`, `cdc`, `pdc`, `plasma_cells`, `platelets`) and `cluster_names` (`T01..T11`, `M01..M07`, `NK01..NK02`, `B01`, `CDC01`, `PDC01`, `PLC01`, `PT01`), mapped deterministically via data-verified canonical marker profiles (`CD4` vs `CD8A/CD8B` for `T01..T11`; `CD14/LYZ` vs `FCGR3A` for `M01..M07`; `PT01` excluded).
- **Technical Lane Aggregation**: Multiple `sample_10X` lanes sharing identical `(donor, sample, group)` (e.g., `HH-OX-15_1`/`_2`, `HH-OX-16_1`/`_2`, `HH-OX-19_1`/`_2`, `HH-OX-20_1`/`_2` across V2+hashed vs. V3+unhashed runs; `204` rows collapsing to `71` unique biological samples across the full archive) are summed per donor before any modeling.
- **Exact Biological Pairing Verification (`match` / `batch_pair` / `exp_name` / `HASH`)**:
  - In `MS2` vs. `HI2`, `0` donors appear in both groups (`ms2_hi2_within_donor_overlap = []`). `match` and `batch_pair` link **two distinct, unrelated individuals** (one `MS2` case paired with one age- and sex-matched `HI2` control co-processed within the same `exp_name` batch, e.g., `HH-OX-19` & `HH-OX-20` in `HE-MK-007`), whereas true within-donor longitudinal pairing exists only between excluded `MS1` and `MS1_nat` (`9` shared donors).
  - **Protocol Decision**: `true_biological_pairing = FALSE` for `MS2` vs. `HI2` (and `MS1+MS2` vs. `HI1+HI2`). Do NOT fit a within-donor paired model treating `batch_pair` as repeated biological measurements; instead adjust primary `MS2` vs. `HI2` for identifiable demographic/technical covariates (`age_sampling` and `exp_name` or `V_10X` verified for full rank and positive residual df, strictly **excluding `sex`** in female-only `MS2` vs. `HI2`).
- **Final Verified MS Cohort Counts**:
  - **Primary (`RRMS_HI`: `MS2` vs. `HI2`)**: `11` treatment-naive female `MS2` donors (`13` lanes; `62,571` raw / `62,526` qualifying cells; median age `31.0`, IQR `4.5`) vs. `11` female `HI2` controls (`13` lanes; `60,304` raw / `60,280` qualifying cells; median age `32.0`, IQR `6.5`).
  - **Secondary Sensitivity (`MS1+MS2` vs. `HI1+HI2`)**: `20` RRMS donors (`9` previously treated `MS1` [`4F/5M`, `32,539` qualifying cells] + `11` naive `MS2`) vs. `21` healthy controls (`10` `HI1` [`5F/5M`, `38,945` qualifying cells] + `11` `HI2`).
  - **Excluded**: `PPMS` (`10` donors), `HI3` (`10` donors), and `MS1_nat` (`10` donors).

### 3. Verified Feature Mapping, HGNC Aggregation & Prespecified Shared Gene Sets
- **COVID-19 Feature Mapping**: `24,737` `Gene Expression` RNA features map `1:1` to `24,737` unique canonical HGNC symbols (`dup_feats = 0`, `unmapped_umi_frac = 0.0`, exact `int64` sum conservation `diff = 0`).
- **MS Feature Mapping**: `15,354` RNA features in `genes.tsv` map `1:1` to `15,354` unique canonical HGNC symbols (`dup_feats = 0`, `unmapped_umi_frac = 0.0`, `max_cell_diff = 0`).
- **Locked Gene-Set Version (`msigdbr_26.1.1`)**:
  - Shared `Antigen_Presentation` (`n = 221` unique symbols; `REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION` $\cup$ `REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION`) and `Cytotoxicity` (`n = 9`: `PRF1, GZMA, GZMB, GZMH, GZMK, GNLY, NKG7, FASLG, CTSW`) are identical across `singscore` (M1) and `UCell` (M3C).
  - Remaining M3C sets: `Type_I_IFN` (`n = 97`), `Type_II_IFN` (`n = 200`), `Inflammatory` (`n = 200`), `Immune_Regulatory` (`n = 11`: `CTLA4, PDCD1, LAG3, TIGIT, HAVCR2, BTLA, FOXP3, IL10, TGFB1, CD274, IDO1`).

---

## Part IV. Post-Primary-Analysis Scientific Remediation & Presentation Amendment — 2026-12-02T15:10:00Z (M6)

*This bounded post-primary-analysis amendment documents targeted sensitivity verifications, metadata audit resolution, donor-level mapping uncertainty quantification, and collaborator-ready figure/PDF presentation remediation applied after completion of M0–M5 (`59cbe60`). All primary pre-registered `edgeR` QL, `fgsea`, donor `singscore`, `CLR`, `M3B`, `M3C`, `M3D`, and `M4` outputs remain unmodified and preserved.*

### R11. Scientific Remediation Modules (`R/m6_remediation.R`, `python/m6_sdrf_audit.py`)
1. **A. Correlation-Aware Pathway Sensitivity (`limma-voom` + `CAMERA`)**:
   - Evaluate whole-PBMC donor pseudobulk counts on the exact `12,005` common tested HGNC genes and `70` prespecified pathways (`msigdbr_26.1.1`) using primary cohort design matrices (`COVID`: `~ 0 + group + sex + age_z + site`; `MS primary`: `~ 0 + group + age_z + exp_name`).
   - Run `limma::voom` -> `limma::camera(..., inter.gene.cor = NA)` to explicitly estimate empirical inter-gene correlation $\hat{\rho}$ per pathway (with `inter.gene.cor = 0.01` recorded as secondary reference). Record results in `results/m6_camera_whole_pbmc.tsv` and `results/m6_camera_prioritized_summary.tsv` without replacing primary `edgeR`/`fgsea` results.
2. **B. Metadata Integrity Discrepancy (`obs_vs_sdrf_sample_correspondence`)**:
   - Audit the two unmatched sample IDs (`BGCV06_CV0201`, `BGCV13_CV0326`) against `E-MTAB-10026.sdrf.txt` (`BGCV13_CV0201`, `BGCV06_CV0326`) in `results/m6_sdrf_sample_audit.tsv`. Revise `python/m0_verify_covid.py` and `results/m0_count_integrity.tsv` so `obs_vs_sdrf_sample_correspondence` reports `WARN` (never unconditional `PASS` when `observed != expected`) with explicit reconciliation details.
3. **C. MS Matched-Stratum (`batch_pair`) Verification & Sensitivity**:
   - Distinguish within-donor repeated-measures pairing (`true_biological_pairing = FALSE`) from genuine matched case-control strata across distinct individuals (`11` reciprocal `MS2`-`HI2` `batch_pair` strata nested within `exp_name`; `results/m6_ms_matched_stratum_audit.tsv`).
   - Fit full-rank matched-stratum sensitivity models (`~ 0 + group + batch_pair` [`residual_df = 10`] and `~ 0 + group + batch_pair + age_z` [`residual_df = 9`], omitting constant `sex`) with `edgeR` QL, common-universe `fgsea`, and `CAMERA`, comparing against primary `~ 0 + group + age_z + exp_name`.
4. **D. COVID-19 Excluding `Sanger` Sensitivity**:
   - Exclude `Sanger` (`11 COVID / 0 CTRL`), yielding `70 COVID vs 23 CTRL` (`Cambridge + Ncl`; `~ 0 + group + sex + age_z + site`, `residual_df = 88`), and evaluate `edgeR` QL, `fgsea`, and `CAMERA` concordance against the primary adjusted model (`results/m6_additional_sensitivity_{models,summary,pathways}.tsv`).
5. **E. `ARHGEF25` Donor-Level Sanity Check & Influence Audit**:
   - Quantify donor-level raw counts, CPM, cell-type counts, batch (`HE-MK-003`) clustering, and leave-one-/leave-two-donor and leave-batch-out refits (`results/m6_arhgef25_donor_profile.tsv`, `results/m6_arhgef25_influence.tsv`) without altering primary DE tables.
6. **F. Covariate-Adjusted Donor-Level Immune Signature Sensitivity & Zero-Heavy Score Audit**:
   - Fit covariate-adjusted OLS donor-level models matching primary cohort designs (`COVID`: `~ group + sex + age_z + site`; `MS`: `~ group + age_z + exp_name` and `~ group + batch_pair`) across prioritized IFN/inflammatory `singscore` and `UCell` signatures (`results/m6_signature_adjusted_models.tsv`), explicitly documenting zero-heavy/invariant `Immune_Regulatory` donor medians as a summary limitation rather than proof of absent regulatory biology.
7. **M3B Donor-Level Uncertainty & `Other_PBMC` Open-Set Routing**:
   - Quantify donor-level median, IQR, mean, SD, and 95% bootstrap CIs (`B = 2,000` donor resamples) for BOTH `matched_6pop` and `all_qualifying` strata (`results/m6_m3b_donor_uncertainty.tsv`) and `Other_PBMC` predicted-class routing (`results/m6_m3b_other_pbmc_routing.tsv`) directly from saved M3B projection intermediates without rerunning Seurat.

### R12. Presentation, Figure Redesign & Collaborator-Ready Release
- Archive original `59cbe60` figures under `figures/archive_v1/main/` and redesign Figures 1–5 (`9.4 × 6.2–6.4 in` landscape print geometry, unified colorblind-safe Nature-family palette, conceptual workflow schematic in Figure 1) plus organized supplementary figures under `figures/supplementary/<topic>/`.
- Produce a 3-level collaborator documentation hierarchy: (1) concise 2–3 page `report/executive_brief.{pdf,html}`, (2) revised scientific manuscript `report/report.{qmd,html,pdf}` with landscape vector PDF figures and zero clipping/duplicate captions/overflow, and (3) portable `README.md`, `Makefile`, `AUDIT.md`, and licensing documentation, verified by full-page PDF visual inspection, automated tests, and independent scientific and presentation audits.
