# Frozen Comparative Immunogenomics V2 Study Protocol (`V2_PROTOCOL.md`)

**Status:** FROZEN PRE-ANALYSIS PROTOCOL AMENDMENT (V2-M0)  
**Date Frozen:** 2026-12-02  
**Branch:** `research/immunogenomics-v2`  
**Amends:** `PROTOCOL.md` (V1 frozen baseline at `main` commit `a2b4f3182d58f6cddba71ae96c135de4da42e57e`, tag `v1.0-release`)  
**Rule of Precedence:** No V2 differential expression, CellANOVA, GSVA, decoupleR, or cross-cohort replication analysis (V2-M1 through V2-M8) may deviate from the rules frozen in this document without an explicit, dated protocol amendment recorded prior to unblinding.

---

## 1. Study Scope & Approved Human Datasets

All V2 analyses are **strictly human-only** (no murine EAE or animal models). V1 frozen files (`main`, `v1.0-release`, `PROTOCOL.md`, `results/m0..m6_*.tsv`, `logs/execution_summary.tsv`, `$SCRATCH_ROOT/intermediates/m0..m6/`) are read-only and never modified.

1. **`E-MTAB-10026` (Stephenson et al., *Nat Med* 2021) — Acute COVID-19 PBMC scRNA-seq:**
   - Primary included arms: `81` acute symptomatic COVID-19 donors (`459,799` eligible cells) vs `23` unstimulated healthy controls (`94,008` eligible cells).
   - Hard-excluded: `36` donors / `39` samples / `75,604` cells (non-COVID illness, LPS stimulation, asymptomatic COVID-19, or repeat longitudinal draws).
2. **`GSE144744` (Kaufmann et al., Oxford/Muenster European cohorts) — MS PBMC scRNA-seq:**
   - Primary contrast (`MS2 vs HI2`): `11` treatment-naive female RRMS (`62,526` eligible cells, `13` libraries) vs `11` matched female healthy controls (`60,280` eligible cells, `13` libraries).
   - Secondary sensitivity only (`MS1+MS2 vs HI1+HI2`): `20` RRMS (adding `9` previously treated `MS1`) vs `21` controls (adding `10` `HI1`).
   - Hard-excluded: `PPMS` (`n=10`), `HI3` (`n=10`), and post-natalizumab `MS1_nat` (`n=10`).
3. **`GSE137143` (Kim et al., *Brain* 2021, `PMID:33374005`, `PMC8491073`, UCSF EPIC/ORIGINS) — Sorted Bulk RNA-seq:**
   - Independent cohort of sorted `CD4+ T cells`, `CD8+ T cells`, and `CD14+ monocytes` (`427` GSM samples across `144` unique donors: `122` treatment-naive MS + `22` healthy controls; all sequenced uniformly on `Illumina NovaSeq 6000`).
   - **Participant Independence Verified:** Zero donor ID overlap (`exact_donor_id_overlap = []`) and non-overlapping geographic recruitment (`UCSF / San Francisco, USA` vs `Kaufmann et al. Oxford/Muenster HH-OX-*/HH-MU-*`).

---

## 2. `GSE137143` Pre-DE Audit Findings & Frozen Rules (V2-M2)

Pre-DE audit (`$SCRATCH_ROOT/intermediates/v2/m0/gse137143_pre_de_audit.json`) established all sample-level inclusions, replicate rules, marker-purity exclusions, and covariate specifications prior to any DE execution:

1. **Primary Disease Eligibility (`RR` Naive vs `Healthy control`):**
   - Within each sorted compartment (`CD4+ T cells`, `CD8+ T cells`, `CD14+ monocytes`), primary contrast is strictly **treatment-naive RRMS** (`disease_subtypes == "RR"`, `treatment_naive == "Yes"`) vs **Healthy control** (`disease_state == "Healthy control"`).
   - Hard-exclude all non-RRMS subtypes (`CIS = 39/cell type`, `PP = 12/cell type`, `RIS = 2/cell type`, `SP = 1/cell type`, `Unknown = 1/cell type`).
2. **Primary Count Matrix & Missing NCBI Sample Handling:**
   - Primary input: `GSE137143_raw_counts_GRCh38.p13_NCBI.tsv.gz` (`39,376` Entrez GeneIDs mapped via `Human.GRCh38.p13.annot.tsv.gz` to `39,376` valid HGNC symbols / `39,374` unique symbols; nonnegative integers `0..12,107,515`, median library size `50,683,619`), covering `419` of `427` GSMs.
   - The `8` GSMs present in `series_matrix` and `GSE137143_RAW.tar` RSEM files but omitted from NCBI's unified pipeline (`GSM4071602`, `GSM4071684`, `GSM4071714`, `GSM4071803`, `GSM4071859`, `GSM4071866`, `GSM4071918`, `GSM4071922`) are excluded from primary NCBI DE.
   - Secondary pipeline sensitivity: `GSE137143_RAW.tar` RSEM `round(expected_count)` (`427` GSMs) will be compared against primary NCBI DE to confirm concordance of top genes and pathways.
3. **`*rep` Technical Replicate Resolution Rule:**
   - Three GSMs carry `*rep` suffix (`GSM4071577` `52214a-CD14rep`, `GSM4071578` `52214a-CD4rep`, `GSM4071589` `55914a-CD14rep`). Audit verified **0** paired non-rep GSMs exist in GEO for those `(donor, cell_type)` pairs (the original failed libraries were withheld by the authors prior to GEO deposit).
   - **Rule:** Retain each `*rep` GSM directly as the sole profile for its `(donor, cell_type)` (guaranteeing 1 library per donor per compartment without averaging or duplication).
4. **Pre-DE Canonical Marker-Purity Exclusion Rule (Kim et al. Mislabeled / Contaminated Samples):**
   - Kim et al. (*Brain* 2021) reported correcting 5 mislabeled cell types and removing 4 outliers in their analysis, whereas GEO metadata retained the original labels. Quantitative screening of `CD3E`, `CD4`, `CD8A`, `CD8B`, `CD14`, and `LYZ` across all `419` NCBI count profiles identified exactly **`9` marker-discordant or monocyte-contaminated samples** (~1,000x marker separation from the `410` clean profiles). All `9` are **hard-excluded from primary DE**:
     - `57714a` (`RR`): `GSM4071616` (`57714a-CD14`, actual `CD8+ T`), `GSM4071618` (`57714a-CD8`, actual `CD14+ Mono`)
     - `69016a` (`RR`): `GSM4071713` (`69016a-CD8-`, actual `CD4+ T` / CD8-negative)
     - `75216a` (`RR`): `GSM4071769` (`75216a-CD14`, actual `CD4+ T`), `GSM4071770` (`75216a-CD4`, contaminated `CD14=25,901 / LYZ=344,428 / CD14/CD3E=2.82`)
     - `84917a` (`HC`): `GSM4071888` (`84917a-CD14`, actual `CD4+ T`), `GSM4071889` (`84917a-CD4`, actual `CD14+ Mono`)
     - `87317a` (`HC`): `GSM4071933` (`87317a-CD14`, actual `CD8+ T`), `GSM4071935` (`87317a-CD8`, actual `CD14+ Mono`)
5. **Final Frozen `GSE137143` Primary Sample Sizes:**
   - `CD4+ T cells`: **`63` RR** (`36F / 27M`, `62` non-missing age) vs **`18` HC** (`7F / 11M`, `17` non-missing age).
   - `CD8+ T cells`: **`62` RR** (`37F / 25M`, `61` non-missing age) vs **`20` HC** (`10F / 10M`, `19` non-missing age).
   - `CD14+ monocytes`: **`64` RR** (`36F / 28M`, `63` non-missing age) vs **`20` HC** (`9F / 11M`, `18` non-missing age).
6. **Covariate Design & Statistical Models:**
   - `instrument_model` is invariant (`Illumina NovaSeq 6000` in `427/427` GSMs); `gender` is 100% complete (`0` NA). `age_at_exam` is missing only in 2 HC donors (`13311d`, `22012b`) and 1 RR donor (`78617a`).
   - **Primary model:** `~ 0 + group + gender` (retains 100% of eligible controls and RR donors).
   - **Complete-case age-adjusted sensitivity model:** `~ 0 + group + gender + age_z` (mirrors Kim et al. 2021 age adjustment on non-missing donors).
   - **DE & Pathway Inference:** Run `edgeR::glmQLFit`/`glmQLFTest` (TMM + `filterByExpr(group=group)`) alongside `limma::voom` + `eBayes(robust=TRUE)`, `limma::camera` (inter-gene correlation-aware competitive gene-set test on the exact V1 `70`-pathway panel: `50` MSigDB Hallmark + `20` immune Reactome pathways from `get_fgsea_immune_pathways()` in `R/common/genesets.R`, plus `REACTOME_NEDDYLATION` for Kim et al. neddylation evaluation), and seeded `fgseaMultilevel` (`nPermSimple=10000`, `eps=0`). Significance threshold: `BH FDR < 0.05`.

---

## 3. `GSE144744` Fine-Grained Cluster & Lineage-Normalized Composition Rules (V2-M1)

1. **Cluster DE Eligibility:** For each author fine cluster (`cell_type` in `GSE144744_metadata_per_cell.csv.gz`), sum raw UMIs per `(donor, cluster)` and require **`>= 30` raw cells** per `(donor, cluster)` pseudobulk AND **`>= 5` eligible donors per group** (`MS2` and `HI2`). Clusters below threshold are labeled `EXCLUDED_UNDERPOWERED` and omitted from cluster DE.
2. **Safe Covariate Design (`build_safe_design`):** In `MS2 vs HI2` (all female), drop singleton/invariant covariates (`sex` omitted automatically); adjust for estimable non-collinear library/chemistry covariates where multi-level across both groups. Run `MS1+MS2 vs HI1+HI2` as secondary sensitivity.
3. **Whole-PBMC & Parent-Lineage CLR Composition:**
   - Whole-PBMC CLR across all `K=24` fine clusters with Wilcoxon rank-sum and covariate-adjusted donor OLS.
   - **Within-parent-lineage CLR** (e.g., `CD4 T`, `CD8 T`, `B/Plasma`, `Myeloid`, `NK/ILC`, `Other`) computed **only** for parent lineages containing **`K_parent >= 2` fine clusters**, preventing single-cluster degenerate zero-variance proportions. Apply BH FDR across tested clusters/lineages.

---

## 4. CellANOVA Control-Pool Batch Integration Protocol (V2-M3)

1. **Pinned Software:** `cellanova==0.1.0` and `harmonypy==2.1.0` in `$SCRATCH_ROOT/envs/py-cellanova`.
2. **Matched Gene Space:** All cross-method comparisons (`raw`, `Harmony`, `CellANOVA`) operate on the identical `2,000–3,000` HVG + canonical PBMC/immune marker set (`preprocess_data(..., n_hvgs=3000)` or union with markers).
3. **`E-MTAB-10026` (`batch_key = site`) & Pre-Registered `Sanger` Contingency:**
   - `Sanger` has **`0` `CTRL` donors** (`COVID`-only). Because CellANOVA estimates batch effects `BE` via `control_dict` control-pool donors spanning batches (`calc_BE`), `Sanger` cannot participate cleanly in full-cohort control-pool estimation without confounding disease with batch.
   - **Frozen Rule:** Run **Primary Restricted CellANOVA** on `Cambridge + Ncl` (`70 COVID vs 23 CTRL`, both sites contain CTRL + COVID) paired with matched `raw` and `Harmony` baselines on `Cambridge + Ncl`, AND explicitly document full-cohort `raw` vs `Harmony` (`81 COVID vs 23 CTRL`, including `Sanger`) plus a diagnostic note explaining `Sanger`'s `0 CTRL` exclusion. Never tune CellANOVA hyperparameters on `GSE137143`.
4. **`GSE144744` Batch Audit & Feasibility Guard:** Audit `exp_name` / `batch` / `V_10X` (`10x v2` vs `v3` and pools) for `MS2 vs HI2` and `MS1+MS2 vs HI1+HI2` control-pool representation before running `calc_ME` -> `calc_BE` -> `calc_TE` -> `calc_BT_coef` -> `fit_M` -> `calc_oobNN`; verify API/memory on a small stratified subsample before full Slurm execution.
5. **Non-Distortion Separation:** Never pass CellANOVA-reconstructed or negative values into `edgeR` DE or GSVA count normalization. All inferential DE/GSVA/decoupleR statistics come from raw counts; CellANOVA evaluates batch mixing (`ASW_batch`, `iLISI`), biological preservation (`ASW_celltype`, `cLISI`, `calc_oobNN`), UMAP structure, and latent expression concordance.

---

## 5. Donor-Level GSVA Protocol (V2-M4)

1. **Per-Matrix Normalization:** Independently per `(dataset, compartment / cluster)` raw count matrix (with `>= 30` cells/pseudobulk for scRNA-seq), apply `edgeR::DGEList` -> `filterByExpr(group=group)` -> `calcNormFactors(method="TMM")` -> `edgeR::cpm(y, log=TRUE, prior.count=1)`.
2. **Pinned GSVA Call (`GSVA 2.0.0`):** `GSVA::gsva(GSVA::gsvaParam(exprData=logcpm_mat, geneSets=v1_70_panel_plus_neddylation, minSize=10, maxSize=500, kcdf="Gaussian", maxDiff=TRUE))`, using the exact V1 `70`-pathway panel (`50` MSigDB Hallmark + `20` immune Reactome pathways from `get_fgsea_immune_pathways()` in `R/common/genesets.R`) plus `REACTOME_NEDDYLATION` (`msigdbr 26.1.1`) for neddylation evaluation. Sets with `< 10` expressed genes in a sparse compartment are flagged `NOT_TESTED_BELOW_MINSIZE`.
3. **Inference & Cross-Platform Rule:** Test donor-level scores via `fit_standardized_donor_lm()` (`scale(score) ~ group + covariates`, reporting standardized `beta`, `SE`, `95% CI`, `p_value`, `fdr`). Never pool or compare raw GSVA scores across scRNA-seq and bulk RNA-seq; compare only standardized within-cohort effect sizes and directional concordance.

---

## 6. PROGENy & CollecTRI Activity Protocol (V2-M5)

1. **Offline Snapshots (`$SCRATCH_ROOT/intermediates/v2/m0/resources/`):**
   - **`PROGENy_human_top500`** (`progeny_human_top500.rds`, SHA-256 `5362246cd44078f0ee157216ef86b3fb303ecf9882090e393eed595fdc98540e`): `7,000` rows, `14` pathways, `5,699` targets (`decoupleR 2.12.0` / `OmnipathR 3.14.0`, `2026-12-02T23:28:19Z`). Run via `decoupleR::run_mlm(..., .mor = "weight", .likelihood = "likelihood", minsize = 5)` on donor log-CPM matrices, followed by `fit_standardized_donor_lm()`.
   - **`CollecTRI_human_raw`** (`collectri_human_raw.rds`, SHA-256 `b037308839f4cb5a2ec4f3f48fee0471bb9942a04d298b49c466fc6b5aa22b9d`): `43,159` rows, `1,186` TFs, `6,686` targets (`2026-12-02T23:28:19Z`). Run via `decoupleR::run_ulm(..., .mor = "mor", .likelihood = "likelihood", minsize = 5)` on donor log-CPM matrices + `fit_standardized_donor_lm()`, **plus** complementary gene-level DE statistic ULM (`sign(logFC) * -log10(pmax(PValue, 1e-300))`, explicitly tagged `de_stat_ulm_complementary`).
   - Apply BH FDR within each `(dataset, compartment, resource)` family.

---

## 7. Prespecified Hierarchical Candidate Replication & Meta-Synthesis (V2-M6)

1. **Bidirectional Cross-Cohort MS Replication (`GSE144744 MS2 vs HI2` <-> `GSE137143 RR vs HC`):**
   - Paired compartments: `CD4+ T cells` <-> `GSE144744 CD4 T` (+ eligible CD4 fine clusters), `CD8+ T cells` <-> `GSE144744 CD8 T` (+ eligible CD8 fine clusters), `CD14+ monocytes` <-> `GSE144744 CD14/Mono` (+ eligible monocyte clusters). Execute bidirectional candidate replication in both directions (`GSE144744 -> GSE137143` and `GSE137143 -> GSE144744`), including explicit targeted evaluation of `ARHGEF25` across cohorts and methods.
   - **Primary Candidate Tier (`PRIMARY_FDR05`):** Extract all genes reaching `BH FDR < 0.05` in the discovery cohort compartment and apply BH FDR across that candidate set in the matched target cohort compartment.
   - **Prespecified Exploratory Fallback (`EXPLORATORY_TOP50`):** Triggered **only** when `< 10` candidates achieve `FDR < 0.05` in the discovery compartment. Select up to `N = 50` top discovery genes with `PValue < 0.05` **symmetrically across positive and negative `logFC`** (up to `25` up-regulated and up to `25` down-regulated ranked by `PValue`), and apply BH FDR across the `<= 50` tested candidates in the target compartment. Results must carry explicit `candidate_tier` (`PRIMARY_FDR05` vs `EXPLORATORY_TOP50`) in all tables, figures, and reports.
2. **Cross-Disease Synthesis (`E-MTAB-10026` + `GSE144744` + `GSE137143`):**
   - Classify genes/pathways/regulons strictly using the R8 5-tier evidence hierarchy (`Tier_1_Independently_Corroborated`, `Tier_2_Donor_Level_Complementary`, `Tier_3_Method_Dependent`, `Tier_4_Preliminary`, `Tier_5_Unsupported_Inconclusive`), signed Stouffer/Fisher meta-statistics on within-cohort `logFC` / standardized betas, and Leave-One-Dataset-Out (`LODO`) robustness without cross-platform count pooling. Single-cohort signals must **never** be labeled `COVID_Specific` or `MS_Specific` (a signal observed in only one disease cohort without cross-disease statistical non-replication/interaction remains preliminary/single-cohort unless corroborated).

---

## 8. Visualization, Display Typography & Integrity Standards

- All V2 publication figures use `R/common/v2_plot_theme.R` (`theme_pub_v2()`, `save_pub_figure_v2()`): `1:1` display typography calibrated at `7.40 in` (`188 mm`) width (`9.5 pt` axis titles, `8.5 pt` ticks, `10.5 pt` titles/strips/legend titles, `12 pt bold` panel tags), colorblind-safe palettes (`PAL_GSE137143`, `PAL_CELLANOVA`, `PAL_5TIER`), and simultaneous `PDF`, `SVG`, and `400 DPI PNG` exports.
- Every analytical output must visibly preserve data-integrity qualifiers (`Sanger 0 CTRL` restricted CellANOVA vs full Cohort, `GSE137143` 9 excluded marker-discordant/contaminated samples, `PRIMARY_FDR05` vs `EXPLORATORY_TOP50` candidate tier).

---

## 9. V2.1 Bounded Remediation Amendment (2026-12-03)

**Status:** BOUNDED REMEDIATION ADDENDUM (V2.1 — Post-Human Review)  
**Date Recorded:** 2026-12-03  
**Branch:** `research/immunogenomics-v2` (continuing from V2.0 baseline `476296a01db0b3048e2271b606361984011a235b`; `main` untouched at `8a068679fdcfd44d6210b7605d8db744a25d74c5`, V1 frozen at `a2b4f3182d58f6cddba71ae96c135de4da42e57e`)  
**Scope Guard:** Strictly human-only (`E-MTAB-10026`, `GSE144744`, `GSE137143`); zero V3 expansion, zero additional external datasets, and zero new inferential methods.

1. **Reconciled Unique Donor Accounting (`results/v2_donor_accounting_reconciled.tsv`):**
   - Reconciles `140 / 71 / 141` from earlier cohort-summed displays against true non-overlapping unique donors (`130` COVID-19 [`104` primary + `26` purely excluded, `10` primary donors with excluded repeat draws, `143` biological samples]; `62` MS scRNA-seq [`22` primary + `19` secondary-only + `21` purely excluded, `9` secondary donors with excluded post-natalizumab repeats, `71` samples, `204` lanes]; `144` MS sorted bulk [`89` primary + `55` purely excluded, `247` eligible compartment profiles across `76`/`6`/`7` donors contributing `3`/`2`/`1` compartments, `427` libraries] = **`215` primary unique donors / `336` total unique donors audited**).
   - Existing `edgeR`, `limma-voom`, `GSVA`, `PROGENy`, `CollecTRI`, and `CellANOVA` donor models already operated on exact unique donor-level profiles and remain unchanged. Cross-study cohort independence is supported by institutional/geographic separation and identifier structure rather than cryptographic identity linkage.
2. **Cross-Modality Replication & Exploratory Candidate Qualification (`results/v2_m6_exploratory_candidate_highlights.tsv`):**
   - Figure 3a explicitly reports both primary (`11v11`: $\rho = 0.026, -0.025, 0.018$) and secondary (`20v21`: $\rho = 0.099, 0.136, 0.153$) comparisons with common eligible gene universes.
   - Exploratory `exploratory_top50_p05` highlights (`BRD4` primary `CD4_T`/`CD8_T`; `TNFRSF9`, `RNF26`, `FBXO7` secondary `CD8_T`; `DAG1` secondary `Mono`) are documented with exact `n = 50` candidate-set `BH` multiplicity scope and overlapping primary/secondary and multi-compartment donor caveats.
3. **CellANOVA Numerical Equivalence, Scale-Matched IFN & Transductive Scope (`results/v2_m3_cellanova_equivalence_check.tsv`, `results/v2_m3_cellanova_scale_matched_ifn.tsv`):**
   - Slurm-executed equivalence verification (`_fast_calc_ME` vs official `ca.model.calc_ME`) confirmed `PASS_EQUIVALENT` across both `15,000`-cell feasibility subsets (`main_effect_pearson >= 0.9999999999`, `denoised_pearson >= 0.9999999999`, subspace `max_sin_theta <= 1.99e-4`). Existing full-cohort CellANOVA results are retained without rerunning.
   - Scale-matched evaluation separates `log1p(CP100K)` vs `scale`-space z-score transformation (`~1.6x`) from standardized `denoised` attenuation (`~2.2x`; `75.0%–86.5%` gene direction concordance). Held-out healthy control donors were excluded from `calc_BE` `control_dict` only while remaining in HVG selection, gene z-scoring, `calc_ME`, and `calc_TE`, establishing out-of-control-pool batch-basis generalization rather than fully external donor generalization.
4. **Two-Dimensional Evidence Framing & Reference Mapping Reconciliation:**
   - `results/v2_m6_five_tier_evidence_synthesis.tsv` separates `within_cohort_support` from `cross_cohort_corroboration`, keeping robust within-cohort `GSE137143` sorted bulk DE (`288`/`322`/`767`) and `CD14+` monocyte `GSVA` (`22/71`) distinct from `Tier_4_Preliminary` and `Tier_3_Method_Dependent` neddylation.
   - `ARHGEF25` explicitly distinguishes tested nonsignificant `CD4_T` (`FDR = 0.739`) and `CD8_T` (`FDR = 0.977`) from `CD14_Mono` filtered by `filterByExpr` (not formally tested). Signed Stouffer Z and LODO summaries are classified strictly as descriptive cross-context syntheses.
   - Reference mapping (`93.5%–94.7%` matched 6-pop vs `91.4%` / `86.1%` all-qualifying) and open-set `Other_PBMC` routing (`98.5%` MS, `93.7%` COVID-19) are restored in Figure 5 and narrative reports.
