<div align="center">

<h1>Comparative Immune Transcriptional and Regulatory Landscapes in COVID-19 and Multiple Sclerosis</h1>

<p><em>A donor-resolved, three-cohort human comparative immunogenomics synthesis spanning acute symptomatic COVID-19 PBMC scRNA-seq (<code>E-MTAB-10026</code>), relapsing-remitting multiple sclerosis PBMC scRNA-seq (<code>GSE144744</code>), and independent sorted-cell bulk RNA-seq (<code>GSE137143</code>) — V2.1 promoted to <code>main</code>, with the accepted V1 baseline preserved on branch <code>v1</code> and tag <code>v1.0-release</code>.</em></p>

<p>
  <img src="https://img.shields.io/badge/Datasets-E--MTAB--10026%20%C2%B7%20GSE144744%20%C2%B7%20GSE137143-2b4c7e?style=flat-square" alt="Datasets: E-MTAB-10026, GSE144744, and GSE137143" />
  <img src="https://img.shields.io/badge/Release-V2.1%20on%20main%20%C2%B7%20V1%20on%20v1-1b7f6e?style=flat-square" alt="Release: V2.1 on main, V1 on v1 branch" />
  <img src="https://img.shields.io/badge/Protocol-Versioned%20V1%20%2B%20V2-1f2937?style=flat-square" alt="Protocol: Versioned V1 and V2" />
  <img src="https://img.shields.io/badge/Stack-Python%20%C2%B7%20R%204.4%20%C2%B7%20Seurat%20v5%20%C2%B7%20GSVA%20%C2%B7%20decoupleR%20%C2%B7%20CellANOVA-6b3fa0?style=flat-square" alt="Stack: Python, R 4.4, Seurat v5, GSVA, decoupleR, CellANOVA" />
  <img src="https://img.shields.io/badge/Verification-V1%20%2B%20V2.1%20Strict%20Tests-9b2c2c?style=flat-square" alt="Verification: V1 and V2.1 Strict Tests" />
</p>

<p>
  <a href="#summary-tldr">Summary</a> &middot;
  <a href="#study-design-and-reconciled-donor-accounting">Study Design</a> &middot;
  <a href="#principal-findings">Principal Findings</a> &middot;
  <a href="#main-figures-atlas-figuresv2_main">Main Figures</a> &middot;
  <a href="#setup-quick-start-guide--script-reference">Quick Start &amp; Scripts</a> &middot;
  <a href="#supplementary-results-figures--preserved-v1-atlas">Supplementary Results &amp; Figures</a> &middot;
  <a href="report/v2_executive_brief.pdf">V2.1 Brief (PDF)</a> &middot;
  <a href="report/v2_report.pdf">V2.1 Report (PDF)</a> &middot;
  <a href="V2_PROTOCOL.md">V2 Protocol</a> &middot;
  <a href="AUDIT.md">Audit Guide</a>
</p>

</div>

---

## Summary (TL;DR)

> Across **336 unique audited human donors** (**215 primary biological participants**; 748,097 qualifying PBMCs across single-cell cohorts plus 247 eligible sorted-cell bulk RNA-seq profiles), we integrate acute symptomatic COVID-19 PBMC scRNA-seq (`E-MTAB-10026`: 81 COVID-19 vs. 23 controls; 553,807 cells), European relapsing-remitting multiple sclerosis (RRMS) PBMC scRNA-seq (`GSE144744`: 11 vs. 11 treatment-naive female primary cohort, plus 20 vs. 21 combined baseline secondary cohort; 194,290 cells), and an independent UCSF treatment-naive RRMS sorted-cell bulk RNA-seq cohort (`GSE137143`: 89 primary donors contributing 63 vs. 18 CD4+ T, 62 vs. 20 CD8+ T, and 64 vs. 20 CD14+ monocyte profiles) under a versioned exploratory protocol ([V2_PROTOCOL.md](V2_PROTOCOL.md)) extending the Git-frozen V1 baseline ([PROTOCOL.md](PROTOCOL.md)).
>
> **Core scientific findings:**
> 1. **Acute COVID-19** exhibits broad pan-lineage interferon, JAK–STAT, metabolic, and proliferation remodeling across every analytical modality (**5,736 of 15,218** whole-PBMC DEGs, **40/71** donor-level GSVA pathways, **11/14** PROGENy pathways, and **274/619** CollecTRI transcription factors at FDR < 0.05).
> 2. **Multiple sclerosis** remains quiet in the underpowered 11 vs. 11 PBMC scRNA-seq arm even across **24 fine-grained author subclusters** (0–5 DEGs per subcluster; 0/24 compositional shifts at FDR < 0.05), whereas the larger independent **sorted-cell bulk cohort (`GSE137143`)** resolves robust within-cohort transcriptional remodeling (**288** CD4+ T, **322** CD8+ T, and **767** CD14+ monocyte DEGs; **22/71** donor-level GSVA pathways in CD14+ monocytes including TLR1/TLR2, TLR9, interleukin, TNF/NF-κB, IL-6/JAK/STAT3, and hypoxia signaling).
> 3. **Cross-modality MS replication** shows zero global primary gene-level replication (primary 11v11 Spearman *ρ* = 0.026, −0.025, 0.018; zero bulk-to-scRNA gene replications) and no evidence of replication for V1's batch-localized fragile finding *ARHGEF25* (tested nonsignificant in bulk CD4+ FDR = 0.739 and CD8+ FDR = 0.977; filtered and not formally tested in CD14+), while demonstrating **modest pathway-level correspondence in monocytes** (secondary GSVA *ρ* = 0.429, 74.6% directional agreement; PROGENy *ρ* = 0.402; CAMERA *ρ* = 0.363).
> 4. **Cross-cohort cell-type architecture** is highly transferable across independent laboratories (93.5–94.7% blind bidirectional Seurat v5 agreement on six matched lineages; MetaNeighbor diagonal AUROCs 0.907–1.000, with explicit open-set recognition limits on unsupported PBMCs), while independent **CellANOVA** evaluation (verified numerically equivalent to pinned `cellanova==0.1.0`) reduces batch variance but attenuates standardized COVID-19 IFN-α effects (~2.1×–2.2× after scale matching) and does not rescue MS cross-modality concordance, confirming raw integer UMI counts as primary for differential expression.

### Collaborator Deliverables & Version Preservation

- **V2.1 Executive Brief (4 pages):** [report/v2_executive_brief.pdf](report/v2_executive_brief.pdf) · [report/v2_executive_brief.html](report/v2_executive_brief.html) · source [report/v2_executive_brief.qmd](report/v2_executive_brief.qmd)
- **V2.1 Full Scientific Report (25 pages, with Discussion, Conclusion, Technical Appendix & 20 references):** [report/v2_report.pdf](report/v2_report.pdf) · [report/v2_report.html](report/v2_report.html) · source [report/v2_report.qmd](report/v2_report.qmd) & [report/v2_references.bib](report/v2_references.bib)
- **Versioned Branches & Tags:**
  - `main` — Current V2.1 collaborator-ready release (tagged at [`v2.1-release`](https://github.com/DataCenter-NMC/comparative-immunogenomics/tree/v2.1-release))
  - [`v1`](https://github.com/DataCenter-NMC/comparative-immunogenomics/tree/v1) — Preserved V1 final editorial baseline (`8a068679`; V1 scientific archival tag [`v1.0-release`](https://github.com/DataCenter-NMC/comparative-immunogenomics/tree/v1.0-release) at `a2b4f318`, V1 reports preserved at [report/executive_brief.pdf](report/executive_brief.pdf) and [report/report.pdf](report/report.pdf))

### At a Glance

| Dimension | Verified V2.1 Scale and Key Result |
|---|---|
| **Three-Cohort Donor Scale** | **336 unique human donors** audited (**215 primary**, 19 secondary-only, 102 purely excluded; 19 repeat draws; 641 biological samples; 774 libraries/lanes): 130 COVID-19 scRNA (`E-MTAB-10026`), 62 MS scRNA (`GSE144744`), and 144 MS sorted-cell bulk (`GSE137143`, 247 eligible compartment profiles) |
| **Acute COVID-19 Systemic Remodeling** | **5,736 / 15,218** whole-PBMC DEGs (1,632–4,143 per lineage), relative nonclassical monocyte depletion (CLR = −1.11, FDR = 0.0018), **40/71** donor GSVA pathways, **11/14** PROGENy pathways (JAK–STAT), and **274/619** CollecTRI donor-ULM TFs (STAT1, STAT2, IRF9, E2F) |
| **Independent MS Bulk & Fine scRNA** | Sorted-cell bulk (`GSE137143`): **288** CD4+ T, **322** CD8+ T, **767** CD14+ monocyte DEGs (`edgeR` vs. `limma-voom` *ρ* = 0.94–0.96; NCBI vs. RSEM *ρ* = 0.81–0.85) and **22/71** CD14+ GSVA pathways; fine MS scRNA (`GSE144744`, *K* = 24, 19 DE-eligible): 0–5 DEGs and 0/24 CLR shifts at FDR < 0.05 |
| **Cross-Modality Replication & 2D Synthesis** | Zero global primary MS gene replication (11v11 *ρ* = 0.026, −0.025, 0.018; 0 bulk-to-scRNA gene replications); modest secondary monocyte pathway concordance (GSVA *ρ* = 0.429, 74.6% directional agreement); 2D evidence synthesis separates within-cohort statistical support from cross-cohort corroboration; *ARHGEF25* shows no evidence of replication (tested NS in CD4/CD8; filtered in CD14+) |
| **Reference Mapping & CellANOVA** | Blind bidirectional Seurat v5 mapping: **93.5% / 94.7%** matched 6-lineage pooled accepted agreement (91.43% / 86.12% all-qualifying; MetaNeighbor AUROCs 0.907–1.000; open-set `Other PBMC` caveat). CellANOVA (`_fast_calc_ME` verified `PASS_EQUIVALENT`, Pearson ≥ 0.9999999) mixes batches but attenuates standardized COVID IFN-α (~2.1×–2.2×) without rescuing MS bulk agreement |
| **Reproducibility & Strict Verification** | Versioned protocols ([PROTOCOL.md](PROTOCOL.md), [V2_PROTOCOL.md](V2_PROTOCOL.md)), dual-locked V1/V2 R & Python/CellANOVA environments, tracked Slurm runs (27 V1 + 29 V2/V2.1 jobs), and strict contract suites (`COMP_IMMUNO_STRICT=1 make test && COMP_IMMUNO_STRICT=1 make v2_test`: 46 pytest + 316,013 testthat assertions; 0 fail/warn/skip) |

---

## Study Design and Reconciled Donor Accounting

All three approved human datasets were audited strictly from donor-level metadata with non-overlapping donor categories ([results/v2_donor_accounting_reconciled.tsv](results/v2_donor_accounting_reconciled.tsv)) so repeated longitudinal visits, technical sequencing lanes, and multi-compartment sorted profiles are never double-counted as independent participants. Raw integer counts remain untouched for all primary `edgeR` quasi-likelihood models, supplemented by `limma-voom` and correlation-aware `CAMERA` sensitivity checks.

| Dataset (Accession) | Modality & Comparison Arm | Audited Unique Donors | Primary Unique | Secondary-Only | Purely Excluded | Repeat Bio Samples | Total Bio Samples | Libraries / Lanes | Eligible Bulk Profiles (3/2/1-comp) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| **COVID-19 PBMC scRNA-seq** (`E-MTAB-10026`) | Acute symptomatic COVID-19 (81) vs. unstimulated controls (23); 553,807 qualifying PBMCs; adjusted for sex, age, site | **130** | **104** | 0 | 26 | 10 *(by primary donors)* | 143 | 143 | N/A |
| **MS PBMC scRNA-seq** (`GSE144744`) | Primary treatment-naive female RRMS (11 vs. 11; 122,806 cells; age + batch); secondary combined baseline RRMS (20 vs. 21; 194,290 cells; includes 9 previously treated MS1 + 10 HI1) | **62** | **22** | **19** | 21 *(10 PPMS, 10 HI3, 1 nat-only)* | 9 *(post-natalizumab)* | 71 | 204 | N/A |
| **MS Sorted-Cell Bulk RNA-seq** (`GSE137143`) | Treatment-naive RRMS (67) vs. healthy controls (22) independently in purified CD4+ T (63 vs. 18), CD8+ T (62 vs. 20), and CD14+ monocytes (64 vs. 20); NCBI GRCh38.p13 counts (9 marker-discordant GSMs & 8 missing-count GSMs excluded) | **144** | **89** | 0 | 55 *(39 CIS, 12 PP, 2 RIS, 1 SP, 1 Unk)* | 0 *(3 sole `*rep` kept)* | 427 | 427 | **247** (`81` CD4, `82` CD8, `84` CD14; `76` / `6` / `7` donors) |
| **Total Across 3 Datasets** | **Human-only, strictly non-overlapping donor accounting** | **336** | **215** | **19** | **102** | **19** | **641** | **774** | **247** |

> **Cohort independence vs. identity proof:** Zero exact donor ID overlap exists across the three cohorts, and geographic/institutional provenance (`E-MTAB-10026` UK multi-center Cambridge/Newcastle/Sanger; `GSE144744` Oxford/Muenster European cohorts; `GSE137143` UCSF EPIC/ORIGINS, San Francisco) provides strong support for cohort independence; however, public de-identified repository IDs are not globally linked cryptographic identity keys.

<p align="center">
  <img src="figures/v2_main/fig1_v2_study_design_three_cohorts.png" alt="Figure 1: Three-cohort comparative immunogenomics workflow, reconciled unique donor accounting, primary age distributions, and PBMC composition" width="100%" />
</p>

> **Figure 1 | Three-cohort study design and reconciled unique donor accounting.** Conceptual multi-modal workflow across the three approved human datasets (**a**); non-overlapping unique donor accounting separating primary, secondary-only, and purely excluded participants alongside sample, lane, and sorted-compartment totals (**b**); primary donor age distributions (**c**); and mean seven-compartment PBMC composition in the single-cell cohorts alongside eligible sorted-cell bulk sample sizes (**d**). Vector exports: [PDF](figures/v2_main/fig1_v2_study_design_three_cohorts.pdf) · [SVG](figures/v2_main/fig1_v2_study_design_three_cohorts.svg) · Source tables: [results/v2_donor_accounting_reconciled.tsv](results/v2_donor_accounting_reconciled.tsv), [results/v2_cohort_summary.tsv](results/v2_cohort_summary.tsv), [results/m2_composition_donor.tsv](results/m2_composition_donor.tsv).

---

## Principal Findings

### 1. Broad Systemic Interferon-Associated Remodeling in Acute COVID-19

- **Differential Expression & Relative Composition:** Acute symptomatic COVID-19 (*n* = 81 vs. 23) broadly alters peripheral blood transcription across whole PBMC (**5,736 / 15,218** genes at FDR < 0.05: 2,782 up, 2,954 down) and every canonical lineage (classical monocytes 4,143; nonclassical monocytes 3,903; NK cells 2,650; CD4+ T 2,444; B cells 1,789; CD8+ T 1,632), accompanied by a significant **relative** depletion of nonclassical monocytes (adjusted CLR = −1.11, FDR = 0.0018).
- **Multi-Method Convergence:** Type I and II interferon, JAK–STAT, antigen cross-presentation, oxidative phosphorylation, and E2F cell-cycle programs converge across donor-level **GSVA** (**40/71** pathways FDR < 0.05), **PROGENy** (**11/14** pathways, led by JAK–STAT), **CollecTRI** (**274/619** donor-ULM TFs, led by STAT1, STAT2, IRF9, IRF1, and E2F family members), **singscore**, and single-cell **UCell** scoring aggregated to donor medians. Correlation-aware **CAMERA** sensitivity analysis ([results/m6_camera_prioritized_summary.tsv](results/m6_camera_prioritized_summary.tsv)) preserves directional agreement across 66/70 pathways while demonstrating how empirical inter-gene correlation estimation (*r* = 0.03–0.45) attenuates competitive pathway *p*-values relative to rank-based `fgsea` (highlighting the distinction between robust COVID-19 interferon remodeling and method-dependent cross-disease pathway opposition).

### 2. Cell-Population-Associated MS Alterations (Fine-Grained scRNA-seq & Independent Sorted-Cell Bulk)

- **Fine-Grained MS Subclusters (`GSE144744`, *K* = 24):** Disaggregating broad PBMC lineages into the 24 original author subclusters (19 meeting ≥30 cells/donor and ≥5 donors/group) exposes intra-lineage heterogeneity (`M01`/`M02`/`M06` vs. `M04`; `NK01` vs. `NK02`) while confirming that peripheral differential expression in the 11 vs. 11 treatment-naive female cohort remains sparse (0–5 DEGs per eligible subcluster; 0/24 whole-PBMC or parent-lineage CLR compositional shifts at FDR < 0.05; 0/19 subcluster GSVA or UCell shifts at FDR < 0.05).
- **Independent Sorted-Cell Bulk MS Discovery (`GSE137143`, Kim *et al.*):** Independently analyzing treatment-naive RRMS versus healthy controls in purified sorted compartments resolves **288** (CD4+ T, 63 vs. 18), **322** (CD8+ T, 62 vs. 20), and **767** (CD14+ monocytes, 64 vs. 20) `edgeR` QL DEGs at FDR < 0.05, with strong robustness across `limma-voom` (*ρ* = 0.939–0.956), age-adjusted models (*ρ* = 0.915–0.954), and author RSEM quantification (*ρ* = 0.813–0.847). Consistent with Kim *et al.*, bulk DEGs exhibit a strong non-coding RNA downregulation skew (92.6%–95.8% of DEGs downregulated) and modest upward `NAE1` expression (CD8+ T log₂FC = +0.118, FDR = 0.039; CD4+ T FDR = 0.123), whereas `REACTOME_NEDDYLATION` enrichment is method-dependent (`fgsea` NES = +2.25 to +2.31, attenuating to FDR = 0.054–0.278 under donor-level GSVA and FDR = 0.33–0.65 under empirical CAMERA). Crucially, donor-level **GSVA** identifies **22 of 71** significant pathways (FDR < 0.05) specifically in sorted **CD14+ monocytes** (including TLR1/TLR2, TLR9, interleukin signaling, TNF/NF-κB, IL-6/JAK/STAT3, and hypoxia).

<p align="center">
  <img src="figures/v2_main/fig2_v2_cellular_responses_ms_fine.png" alt="Figure 2: Fine-grained MS subclusters, broad-vs-fine logFC concordance, CLR composition, and compartment DEGs across cohorts" width="100%" />
</p>

> **Figure 2 | Fine-grained MS cellular architecture and compartment-resolved transcriptional responses.** Primary MS scRNA-seq *K* = 24 author subcluster UMAP (**a**); broad-versus-fine log₂ fold-change concordance and DE eligibility across all 24 subclusters (**b**); adjusted relative CLR compositional shifts across fine MS subclusters alongside the COVID-19 nonclassical monocyte benchmark (**c**); and significant DEG counts (FDR < 0.05) across matched immune compartments in all three cohorts (**d**). Vector exports: [PDF](figures/v2_main/fig2_v2_cellular_responses_ms_fine.pdf) · [SVG](figures/v2_main/fig2_v2_cellular_responses_ms_fine.svg) · Source tables: [results/v2_m2_ms_broad_vs_fine_comparison.tsv](results/v2_m2_ms_broad_vs_fine_comparison.tsv), [results/v2_m2_ms_subcluster_composition_tests.tsv](results/v2_m2_ms_subcluster_composition_tests.tsv), [results/v2_m1_gse137143_de_summary.tsv](results/v2_m1_gse137143_de_summary.tsv).

<p align="center">
  <img src="figures/v2_main/fig3_v2_ms_cross_modality_replication.png" alt="Figure 3: MS cross-modality scRNA vs bulk logFC scatterplots, sorted-cell bulk volcano plots, exploratory candidate highlights, and ARHGEF25 compartment audit" width="100%" />
</p>

> **Figure 3 | Independent sorted-cell bulk MS differential expression and cross-modality replication.** Genome-wide log₂ fold-change concordance between `GSE144744` PBMC scRNA-seq and `GSE137143` sorted-cell bulk RNA-seq shown explicitly for both primary treatment-naive (11v11) and secondary combined baseline (20v21, embedding primary donors) scopes with exact gene universes (**a**); sorted-cell bulk MS volcano plots for CD4+ T, CD8+ T, and CD14+ monocytes highlighting top FDR hits and curated/exploratory markers (**b**); exploratory single-cell-to-bulk candidate highlights (`n` = 50 BH scope; **c**); and compartment-resolved *ARHGEF25* replication audit distinguishing formally tested nonsignificant CD4+/CD8+ T compartments from filtered/untested CD14+ monocytes (**d**). Vector exports: [PDF](figures/v2_main/fig3_v2_ms_cross_modality_replication.pdf) · [SVG](figures/v2_main/fig3_v2_ms_cross_modality_replication.svg) · Source tables: [results/v2_m1_gse137143_de_cd4.tsv](results/v2_m1_gse137143_de_cd4.tsv), [results/v2_m1_gse137143_de_cd8.tsv](results/v2_m1_gse137143_de_cd8.tsv), [results/v2_m1_gse137143_de_cd14.tsv](results/v2_m1_gse137143_de_cd14.tsv), [results/v2_m6_exploratory_candidate_highlights.tsv](results/v2_m6_exploratory_candidate_highlights.tsv), [results/v2_m6_arhgef25_replication_check.tsv](results/v2_m6_arhgef25_replication_check.tsv).

### 3. Cross-Modality MS Replication, Exploratory Candidates, *ARHGEF25* Audit & Two-Dimensional Synthesis

- **Genome-Wide Concordance:** Comparing `GSE144744` pseudobulk against `GSE137143` sorted bulk yields near-zero global correlation in the primary treatment-naive comparison (11v11: CD4+ T *ρ* = 0.026, *n* = 11,338; CD8+ T *ρ* = −0.025, *n* = 10,389; classical vs. CD14+ monocytes *ρ* = 0.018, *n* = 10,670) and zero bulk-to-scRNA (`Bulk FDR < 0.05 -> scRNA`) gene replications. In the secondary combined baseline comparison (20v21, which embeds the 11v11 primary donors and is not independent of primary), correlations rise modestly (*ρ* = 0.099, 0.136, 0.153 across *n* = 10,063, 9,237, and 9,261 genes), and monocyte pathway profiles show positive cross-modality correspondence (GSVA *ρ* = 0.429, 74.6% directional agreement; PROGENy *ρ* = 0.402; CAMERA *ρ* = 0.363; CollecTRI *ρ* = 0.243).
- **Exploratory `scRNA -> Bulk` Candidate Highlights ([results/v2_m6_exploratory_candidate_highlights.tsv](results/v2_m6_exploratory_candidate_highlights.tsv)):** Under the documented fallback protocol (`exploratory_top50_p05`, BH adjustment applied across `n = 50` nominal *P* < 0.05 candidates only, not genome-wide; overlapping primary/secondary donors and `76/89` multi-compartment bulk donors mean hits across arms/compartments are not independent biological replications):

| Gene | Matched Compartment | Discovery Scope (`GSE144744`) | Discovery log₂FC (*P* / FDR) | Target Bulk log₂FC (*P*) | Target BH FDR (`n` = 50) |
|---|---|---|---:|---:|---:|
| `BRD4` | CD4+ T | Primary (11v11) | +1.186 (0.00528 / 0.9995) | +0.102 (0.000471) | **0.02355** |
| `BRD4` | CD8+ T | Primary (11v11) | +1.216 (0.00355 / 0.7588) | +0.075 (0.000960) | **0.02401** |
| `TNFRSF9` | CD8+ T | Secondary (20v21) | +0.695 (0.01479 / 0.9998) | +0.869 (0.000199) | **0.00951** |
| `RNF26` | CD8+ T | Secondary (20v21) | +0.460 (0.01483 / 0.9998) | +0.161 (0.000380) | **0.00951** |
| `FBXO7` | CD8+ T | Secondary (20v21) | +0.242 (0.00295 / 0.9998) | +0.109 (0.002317) | **0.03863** |
| `DAG1` | Classical → CD14+ Mono | Secondary (20v21) | +0.400 (0.00533 / 0.9998) | +0.143 (0.000237) | **0.01187** |

- ***ARHGEF25* Compartment Audit & Two-Dimensional Evidence Synthesis:** *ARHGEF25* (the sole V1 whole-PBMC MS hit, confined to 2/11 healthy controls in batch `HE-MK-003`) shows no evidence of replication in formally tested bulk CD4+ T (log₂FC = −0.132, *P* = 0.433, genome-wide FDR = 0.739) or CD8+ T cells (log₂FC = −0.011, *P* = 0.941, FDR = 0.977) and failed low-expression filtering (`filterByExpr`: 20/64 RR, 6/20 HC nonzero) in CD14+ monocytes (not formally tested). Across all 12 principal study findings ([results/v2_m6_five_tier_evidence_synthesis.tsv](results/v2_m6_five_tier_evidence_synthesis.tsv)), **within-cohort statistical support** is explicitly separated from **cross-cohort corroboration**, distinguishing robust within-cohort bulk DE (`288`/`322`/`767`) and CD14+ GSVA (`22/71`) from method-dependent neddylation enrichment and unsupported primary single-cell hits. Signed Stouffer summaries are reported strictly as descriptive cross-context syntheses rather than pooled estimates of a common disease effect.

<p align="center">
  <img src="figures/v2_main/fig4_v2_pathway_landscapes_gsva_progeny.png" alt="Figure 4: Cross-cohort GSVA and PROGENy pathway landscapes, CD14+ MS monocyte GSVA highlights, and two-dimensional evidence synthesis" width="100%" />
</p>

> **Figure 4 | Multi-cohort pathway landscapes (GSVA and PROGENy) and two-dimensional evidence synthesis.** Donor-level GSVA standardized pathway differences across acute COVID-19 scRNA-seq, primary and secondary MS scRNA-seq, and sorted-cell MS bulk RNA-seq (**a**); PROGENy signaling pathway footprint estimates across matching cellular contexts (**b**); strongest CD14+ monocyte GSVA pathway alterations in treatment-naive RRMS without implying disease specificity (**c**); and 12-finding evidence synthesis separating within-cohort statistical support from independent cross-cohort corroboration (**d**). Vector exports: [PDF](figures/v2_main/fig4_v2_pathway_landscapes_gsva_progeny.pdf) · [SVG](figures/v2_main/fig4_v2_pathway_landscapes_gsva_progeny.svg) · Source tables: [results/v2_m4_gsva_disease_effects.tsv](results/v2_m4_gsva_disease_effects.tsv), [results/v2_m5_progeny_disease_effects.tsv](results/v2_m5_progeny_disease_effects.tsv), [results/v2_m6_five_tier_evidence_synthesis.tsv](results/v2_m6_five_tier_evidence_synthesis.tsv).

### 4. Transferable Immune-Cell Annotation Across Independent Studies

- **Bidirectional Reference Mapping (`Seurat v5`) & `MetaNeighbor`:** With query labels strictly withheld until post-mapping evaluation across 14,604 shared genes, pooled accepted agreement across the six matched canonical lineages reaches **93.5%** (`COVID Ref -> MS`; donor-weighted **93.49%**, 95% bootstrap CI 92.64%–94.31%) and **94.7%** (`MS Ref -> COVID`; donor-weighted **94.65%**, 95% CI 94.00%–95.26%), matching symmetric **MetaNeighbor** diagonal AUROCs of **0.907–1.000** across 2,838 recurrent highly variable genes.
- **Open-Set Recognition Boundary:** Across all qualifying PBMCs (including unsupported `Other PBMC` populations), accepted coverage is 99.69% / 98.94% and agreement is **91.43%** (`COVID Ref -> MS`) and **86.12%** (`MS Ref -> COVID`), because **98.54%** of 343 MS and **93.74%** of 2,955 COVID-19 unsupported `Other PBMC` cells still score ≥ 0.50 and map into the nearest reference lineage — confirming that raw transfer scores are uncalibrated similarity metrics rather than open-set rejection probabilities.

<p align="center">
  <img src="figures/v2_main/fig5_v2_cross_cohort_replicability_ucell.png" alt="Figure 5: Bidirectional Seurat v5 reference projections, confusion matrices with Other PBMC and Rejected cells, donor bootstrap CIs, and MetaNeighbor AUROCs" width="100%" />
</p>

> **Figure 5 | Transferable immune-cell annotation across independent studies.** Blind bidirectional Seurat v5 query projections onto fixed healthy-control references (**a**); row-normalized confusion matrices displaying both supported lineages and open-set routing of `Other PBMC` and rejected (`< 0.50`) cells (**b**); donor-weighted bootstrap 95% CIs reconciling matched six-lineage agreement (93.5% / 94.7%) with all-qualifying agreement (91.4% / 86.1%; **c**); and symmetric MetaNeighbor cross-cohort cell-type replicability AUROCs (**d**). Vector exports: [PDF](figures/v2_main/fig5_v2_cross_cohort_replicability_ucell.pdf) · [SVG](figures/v2_main/fig5_v2_cross_cohort_replicability_ucell.svg) · Source tables: [results/m3b_mapping_metrics.tsv](results/m3b_mapping_metrics.tsv), [results/m6_m3b_donor_uncertainty.tsv](results/m6_m3b_donor_uncertainty.tsv), [results/m3d_metaneighbor_auroc.tsv](results/m3d_metaneighbor_auroc.tsv).

### 5. Control-Pool Batch Integration Evaluation (`CellANOVA`)

- **Numerical Equivalence Verified (`PASS_EQUIVALENT`):** Independent `CellANOVA` models (no joint COVID/MS fitting; Sanger excluded from COVID-19 control pools due to 0 controls, leaving `Cambridge + Newcastle` 70 vs. 23; MS evaluated across primary 11v11 and secondary 20v21 pools) were audited by comparing our memory-efficient QR-SVD `_fast_calc_ME` directly against pinned `cellanova==0.1.0` `calc_ME` on representative 15,000-cell subsets of both cohorts ([results/v2_m3_cellanova_equivalence_check.tsv](results/v2_m3_cellanova_equivalence_check.tsv)): `denoised` Pearson ≥ **0.99999999**, subspace `max sin θ` ≤ **1.99 × 10⁻⁴**, and downstream donor OLS logFC Spearman ≥ **0.99999998**.
- **Batch Mixing vs. Biological Signal Preservation:** `CellANOVA` reduces technical batch variance (`batch_var_r2_top10pcs`: `0.032 -> 0.012` in COVID-19; `0.083–0.104 -> 0.017–0.024` in MS) and preserves cell-type kNN identity (~0.93–0.94). Scale-matched donor-standardized analysis ([results/v2_m3_cellanova_scale_matched_ifn.tsv](results/v2_m3_cellanova_scale_matched_ifn.tsv)) demonstrates that the raw 7.1× COVID-19 IFN-α difference (`+0.1416 -> +0.0200`) combines **~1.6× expression-space z-score scaling** (`+0.1416 -> +0.0872`) and **~2.1×–2.2× standardized signal attenuation** (`std_ols_beta`: `+0.612 -> +0.274` in whole PBMC; `86.5%` gene direction concordance, Spearman = 0.747). In MS, `CellANOVA` does not improve cross-modality concordance with `GSE137143` (*ρ* = −0.055 to 0.092), reinforcing untouched raw UMI counts as primary for differential expression. Held-out healthy donor evaluations explicitly test **out-of-control-pool batch-basis generalization** (excluded from `calc_BE` only, while remaining transductively present in HVG selection, gene scaling, `calc_ME`, and `calc_TE`), not fully external donor generalization.

<p align="center">
  <img src="figures/v2_main/fig6_v2_cellanova_recovery_evaluation.png" alt="Figure 6: Uncorrected, Harmony, and CellANOVA UMAP embeddings for COVID-19 and MS, batch-mixing and cell-identity metrics, scale-matched IFN preservation, and MS-bulk concordance" width="100%" />
</p>

> **Figure 6 | Independent CellANOVA evaluation across COVID-19 and MS single-cell cohorts.** Consistent-subset UMAP embeddings comparing Uncorrected, Harmony, and CellANOVA representations colored by canonical cell identity in COVID-19 (`Cambridge + Newcastle`) and primary MS (**a**); quantitative batch-variance reduction and cell-identity preservation metrics (**b**); scale-matched donor-standardized COVID-19 IFN-α effect sizes distinguishing gene scaling from standardized denoising attenuation (**c**); and lack of improved MS–`GSE137143` cross-modality gene concordance after CellANOVA denoising (**d**). Vector exports: [PDF](figures/v2_main/fig6_v2_cellanova_recovery_evaluation.pdf) · [SVG](figures/v2_main/fig6_v2_cellanova_recovery_evaluation.svg) · Source tables: [results/v2_m3_cellanova_equivalence_check.tsv](results/v2_m3_cellanova_equivalence_check.tsv), [results/v2_m3_cellanova_eval_batch_identity.tsv](results/v2_m3_cellanova_eval_batch_identity.tsv), [results/v2_m3_cellanova_scale_matched_ifn.tsv](results/v2_m3_cellanova_scale_matched_ifn.tsv), [results/v2_m3_cellanova_ms_gse137143_corroboration.tsv](results/v2_m3_cellanova_ms_gse137143_corroboration.tsv).

### 6. Inferred Transcriptional Regulatory Programs (`CollecTRI` & Curated Networks)

- **Prior-Knowledge TF Activity Inference:** Donor-level univariate linear modeling (`decoupleR` `donor_ulm` on CollecTRI regulons) identifies **274 / 619** significant TFs in acute COVID-19 (led by STAT1, STAT2, IRF9, IRF1, and E2F cell-cycle regulators), **0** in `GSE144744` scRNA-seq, and **5** significant donor-level TFs in sorted MS bulk (`IRX1` in CD8+ T; `ZIC2`, `SALL4`, `TFAM`, `LYL1` in CD14+ monocytes), complemented by **162** TFs under DE-statistic `de_stat_ulm`.
- **Interpretive Boundary:** All regulatory networks reflect curated literature-derived TF–target prior knowledge (CollecTRI/OmniPath) paired with observational transcript abundance; they do not establish experimental chromatin binding or de novo causal regulatory discovery.

<p align="center">
  <img src="figures/v2_main/fig7_v2_tf_activity_regulatory_networks.png" alt="Figure 7: CollecTRI TF activity landscape, TF activity vs mRNA logFC, and crossing-minimized curated TF-target regulatory networks" width="100%" />
</p>

> **Figure 7 | Inferred transcriptional regulatory activity and curated TF–target networks.** Cross-cohort CollecTRI donor-level TF activity heatmap (**a**); inferred TF activity versus TF mRNA fold-change concordance (**b**); and crossing-minimized bipartite curated regulatory networks for COVID-19 interferon/JAK–STAT and MS CD14+ monocyte regulatory modules explicitly distinguishing TF ULM activity, target mRNA fold change, and prior-knowledge mode of regulation (**c**). Vector exports: [PDF](figures/v2_main/fig7_v2_tf_activity_regulatory_networks.pdf) · [SVG](figures/v2_main/fig7_v2_tf_activity_regulatory_networks.svg) · Source tables: [results/v2_m5_collectri_tf_activities.tsv](results/v2_m5_collectri_tf_activities.tsv), [results/v2_m5_regulatory_network_nodes.tsv](results/v2_m5_regulatory_network_nodes.tsv), [results/v2_m5_regulatory_network_edges.tsv](results/v2_m5_regulatory_network_edges.tsv).

### Main Figures Atlas (`figures/v2_main/`)

All seven redesigned Nature-family main figures (`188 mm` / `7.40 in` width) are generated programmatically from tracked tables in [R/v2_m7_figures.R](R/v2_m7_figures.R) and exported in vector (`.pdf`, `.svg` ≤ 13 MB) and `400 DPI .png` formats:

| Figure | Analytical Scope | Exports | Primary Source Tables |
|---|---|---|---|
| **Fig. 1** | Three-cohort workflow, reconciled non-overlapping donor accounting (`130`/`62`/`144`), donor ages, and PBMC composition | [PDF](figures/v2_main/fig1_v2_study_design_three_cohorts.pdf) · [SVG](figures/v2_main/fig1_v2_study_design_three_cohorts.svg) · [PNG](figures/v2_main/fig1_v2_study_design_three_cohorts.png) | [`v2_donor_accounting_reconciled.tsv`](results/v2_donor_accounting_reconciled.tsv), [`v2_cohort_summary.tsv`](results/v2_cohort_summary.tsv), [`m2_composition_donor.tsv`](results/m2_composition_donor.tsv) |
| **Fig. 2** | Fine-grained MS subclusters (*K* = 24), broad-vs-fine logFC concordance, relative CLR shifts, and compartment DEGs | [PDF](figures/v2_main/fig2_v2_cellular_responses_ms_fine.pdf) · [SVG](figures/v2_main/fig2_v2_cellular_responses_ms_fine.svg) · [PNG](figures/v2_main/fig2_v2_cellular_responses_ms_fine.png) | [`v2_m2_ms_broad_vs_fine_comparison.tsv`](results/v2_m2_ms_broad_vs_fine_comparison.tsv), [`v2_m2_ms_subcluster_composition_tests.tsv`](results/v2_m2_ms_subcluster_composition_tests.tsv), [`v2_m1_gse137143_de_summary.tsv`](results/v2_m1_gse137143_de_summary.tsv) |
| **Fig. 3** | Primary & secondary MS cross-modality scatters, sorted-cell bulk volcano plots, exploratory candidates, and *ARHGEF25* audit | [PDF](figures/v2_main/fig3_v2_ms_cross_modality_replication.pdf) · [SVG](figures/v2_main/fig3_v2_ms_cross_modality_replication.svg) · [PNG](figures/v2_main/fig3_v2_ms_cross_modality_replication.png) | [`v2_m1_gse137143_de_cd4.tsv`](results/v2_m1_gse137143_de_cd4.tsv), [`v2_m1_gse137143_de_cd8.tsv`](results/v2_m1_gse137143_de_cd8.tsv), [`v2_m1_gse137143_de_cd14.tsv`](results/v2_m1_gse137143_de_cd14.tsv), [`v2_m6_exploratory_candidate_highlights.tsv`](results/v2_m6_exploratory_candidate_highlights.tsv), [`v2_m6_arhgef25_replication_check.tsv`](results/v2_m6_arhgef25_replication_check.tsv) |
| **Fig. 4** | Cross-cohort GSVA and PROGENy pathway landscapes, CD14+ monocyte GSVA highlights, and 2D 12-finding synthesis | [PDF](figures/v2_main/fig4_v2_pathway_landscapes_gsva_progeny.pdf) · [SVG](figures/v2_main/fig4_v2_pathway_landscapes_gsva_progeny.svg) · [PNG](figures/v2_main/fig4_v2_pathway_landscapes_gsva_progeny.png) | [`v2_m4_gsva_disease_effects.tsv`](results/v2_m4_gsva_disease_effects.tsv), [`v2_m5_progeny_disease_effects.tsv`](results/v2_m5_progeny_disease_effects.tsv), [`v2_m6_five_tier_evidence_synthesis.tsv`](results/v2_m6_five_tier_evidence_synthesis.tsv) |
| **Fig. 5** | Restored bidirectional Seurat v5 UMAPs, confusion matrices (`Other PBMC` & rejected cells), donor bootstrap CIs, and MetaNeighbor AUROC | [PDF](figures/v2_main/fig5_v2_cross_cohort_replicability_ucell.pdf) · [SVG](figures/v2_main/fig5_v2_cross_cohort_replicability_ucell.svg) · [PNG](figures/v2_main/fig5_v2_cross_cohort_replicability_ucell.png) | [`m3b_mapping_metrics.tsv`](results/m3b_mapping_metrics.tsv), [`m6_m3b_donor_uncertainty.tsv`](results/m6_m3b_donor_uncertainty.tsv), [`m3d_metaneighbor_auroc.tsv`](results/m3d_metaneighbor_auroc.tsv) |
| **Fig. 6** | Uncorrected / Harmony / CellANOVA UMAPs, batch-mixing and cell-identity metrics, scale-matched IFN, and MS bulk concordance | [PDF](figures/v2_main/fig6_v2_cellanova_recovery_evaluation.pdf) · [SVG](figures/v2_main/fig6_v2_cellanova_recovery_evaluation.svg) · [PNG](figures/v2_main/fig6_v2_cellanova_recovery_evaluation.png) | [`v2_m3_cellanova_equivalence_check.tsv`](results/v2_m3_cellanova_equivalence_check.tsv), [`v2_m3_cellanova_eval_batch_identity.tsv`](results/v2_m3_cellanova_eval_batch_identity.tsv), [`v2_m3_cellanova_scale_matched_ifn.tsv`](results/v2_m3_cellanova_scale_matched_ifn.tsv), [`v2_m3_cellanova_ms_gse137143_corroboration.tsv`](results/v2_m3_cellanova_ms_gse137143_corroboration.tsv) |
| **Fig. 7** | CollecTRI donor-ULM TF activity heatmap, TF activity vs. mRNA scatter, and crossing-minimized curated regulatory networks | [PDF](figures/v2_main/fig7_v2_tf_activity_regulatory_networks.pdf) · [SVG](figures/v2_main/fig7_v2_tf_activity_regulatory_networks.svg) · [PNG](figures/v2_main/fig7_v2_tf_activity_regulatory_networks.png) | [`v2_m5_collectri_tf_activities.tsv`](results/v2_m5_collectri_tf_activities.tsv), [`v2_m5_regulatory_network_nodes.tsv`](results/v2_m5_regulatory_network_nodes.tsv), [`v2_m5_regulatory_network_edges.tsv`](results/v2_m5_regulatory_network_edges.tsv) |

---

## Setup, Quick Start Guide & Script Reference

### Prerequisites

- **Core tools:** `git`, GNU `make`, and `bash`
- **Python manager:** [`uv`](https://docs.astral.sh/uv/) ([pyproject.toml](pyproject.toml), [uv.lock](uv.lock))
- **R / Bioconductor / Quarto / CellANOVA manager:** `conda` or `mamba` ([envs/](envs/))
- **Optional HPC scheduler:** Slurm (`sbatch`) for full raw-data processing and CellANOVA; local auditing, verification tests, figure regeneration, and Quarto report rendering require no Slurm cluster

### Step 1: Clone, Configure Portable Paths & Build Locked Environments

All scripts and [Makefile](Makefile) targets resolve paths through `REPO_ROOT` (defaults to current directory) and `SCRATCH_ROOT` (defaults to `$(REPO_ROOT)/work`, or auto-detects external scratch storage).

```bash
git clone https://github.com/DataCenter-NMC/comparative-immunogenomics.git
cd comparative-immunogenomics

# Optional: point raw data, intermediates, environments, and caches to fast external storage
export REPO_ROOT="$(pwd)"
export SCRATCH_ROOT="/path/to/fast-storage/comparative-immunogenomics"

# Inspect available local and Slurm HPC targets
make help
```

Build the isolated locked environments locally (outside version control under `$SCRATCH_ROOT/envs/`):

```bash
# 1. Primary Python environment (uv; Python 3.12)
UV_PROJECT_ENVIRONMENT="$SCRATCH_ROOT/envs/py-uv" uv sync --frozen

# 2. V2 R / Bioconductor / Seurat v5 / GSVA / decoupleR / Quarto environment (Conda/Mamba)
mamba env create -p "$SCRATCH_ROOT/envs/comp-immuno-v2" -f envs/v2_environment.yml

# 3. Isolated CellANOVA / Harmony Python environment (Python 3.11)
mamba env create -p "$SCRATCH_ROOT/envs/py-cellanova" -f envs/v2_cellanova_environment.yml

# 4. Optional: preserved V1 R / Quarto environment (for V1 testthat / V1 figure reproduction)
mamba env create -p "$SCRATCH_ROOT/envs/comp-immuno" -f envs/environment.yml
```

### Step 2: Quick Start (Local Audit, Figures & Reports Without Raw Downloads)

Because all compact result tables (`results/*.tsv`), Slurm logs (`logs/*.tsv`), and automated test suites (`tests/`) are tracked in Git, you can audit every V1 and V2.1 claim and rebuild publication reports locally without downloading raw expression archives:

```bash
# 1. Run strict automated verification for BOTH V1 and V2.1 (46 pytest + 316,013 testthat assertions)
COMP_IMMUNO_STRICT=1 make test && COMP_IMMUNO_STRICT=1 make v2_test

# 2. Recompile V2.1 Executive Brief and Full Scientific Report (HTML + PDF)
make v2_local_reports

# 3. Regenerate V2.1 main (Figs 1–7) and supplementary (13 suites) figures (requires scratch intermediates for UMAP/marker panels)
make v2_local_figures

# 4. Optional: regenerate preserved V1 figures and reports
make local_figures && make local_reports
```

### Step 3: Full End-to-End Slurm HPC Execution

To reproduce the complete study from raw public archives (`E-MTAB-10026`, `GSE144744`, `GSE137143`) on a Slurm HPC cluster:

```bash
# --- V1 Baseline (M0–M6): E-MTAB-10026 & GSE144744 ---
make m0_uv_sync              # Lock & sync isolated Python uv environment
make m0_env_download         # Build V1 R/Quarto Conda env & download E-MTAB-10026 + GSE144744
make m0_verify               # Verify raw UMI counts, RNA-only filter, lane collapse, and cohorts
make m1                      # Whole-PBMC edgeR QL DE, singscore & common-universe fgsea
make m2                      # 7-compartment CLR composition & lineage pseudobulk DE/fgsea
make m3                      # Blind bidirectional Seurat v5 mapping, UCell & MetaNeighbor
make m4                      # 4-way taxonomy, LODO stability (104/22 folds) & sensitivities S1–S4
make m6                      # CAMERA sensitivity, SDRF audit, S5–S6 models, ARHGEF25 & donor CIs
make m5                      # V1 main/supplementary figures & V1 reports

# --- V2 / V2.1 Extension (V2-M0–V2-M8): GSE137143, Fine MS, CellANOVA, GSVA, decoupleR ---
make v2_m0                   # Build V2 R + CellANOVA envs, download & audit GSE137143, snapshot PROGENy/CollecTRI
make v2_m1                   # Independent MS sorted-cell bulk DE (edgeR + limma-voom), fgsea, CAMERA & Kim 2021 check
make v2_m2                   # Fine-grained GSE144744 K=24 subcluster markers, CLR, DE, pathways & UCell
sbatch slurm/v2_m3_prepare.sbatch && sbatch slurm/v2_m3_feasibility.sbatch
sbatch slurm/v2_m3_covid.sbatch && sbatch slurm/v2_m3_ms.sbatch
sbatch slurm/v2_m3_eval.sbatch && sbatch slurm/v2_m3_corroborate.sbatch
sbatch slurm/v2_m3_verify_equivalence.sbatch  # Verify _fast_calc_ME vs official cellanova==0.1.0 & scale-matched IFN
make v2_m4                   # Donor-level GSVA across all three cohorts & multi-method comparison
make v2_m5                   # decoupleR PROGENy, CollecTRI donor/DE-stat ULM & curated regulatory networks
sbatch slurm/v2_m6_synthesis.sbatch           # Cross-modality replication, exploratory highlights & 2D synthesis
make v2_m7                   # Generate V2.1 Figs 1–7, 13 supplementary suites & Quarto HTML/PDF reports

# --- Final Strict Verification ---
COMP_IMMUNO_STRICT=1 make test && COMP_IMMUNO_STRICT=1 make v2_test
```

### Script & Module Reference

#### V2 / V2.1 Python Data Engineering, CellANOVA & Release Scripts (`python/`)

| Script | Stage | Responsibility |
|---|---|---|
| [`python/v2_m0_init_and_download.py`](python/v2_m0_init_and_download.py) | V2-M0 | Downloads `GSE137143` NCBI raw counts, series matrix, and author supplements with SHA-256 verification and pre-DE marker-purity auditing (`results/v2_provenance_manifest.tsv`). |
| [`python/v2_m1_prepare_gse137143.py`](python/v2_m1_prepare_gse137143.py) | V2-M1 | Aligns `GSE137143` donor metadata, enforces eligibility and marker-purity exclusions (9 discordant GSMs, 8 missing-count GSMs), and builds compartment-specific CD4+ T, CD8+ T, and CD14+ count matrices. |
| [`python/v2_m2_prepare_ms_fine.py`](python/v2_m2_prepare_ms_fine.py) | V2-M2 | Extracts `GSE144744` *K* = 24 original author subclusters, verifies canonical markers, computes whole-PBMC/parent-lineage composition inputs, and aggregates donor subcluster raw UMI pseudobulks. |
| [`python/v2_m3_prepare_cellanova.py`](python/v2_m3_prepare_cellanova.py) | V2-M3 | Audits control-pool batch overlap (excluding Sanger 0-control site in COVID-19) and prepares HVG-filtered sparse single-cell inputs for independent COVID-19 and MS CellANOVA runs. |
| [`python/v2_m3_run_cellanova.py`](python/v2_m3_run_cellanova.py) | V2-M3 | Executes independent Uncorrected, Harmony, and control-pool CellANOVA runs (`_fast_calc_ME`), hyperparameter sweeps, and held-out control-pool evaluations. |
| [`python/v2_m3_eval_cellanova.py`](python/v2_m3_eval_cellanova.py) | V2-M3 | Evaluates batch mixing, cell-type kNN identity preservation, donor-level expression/signature concordance, and UMAP visualization exports across Uncorrected, Harmony, and CellANOVA. |
| [`python/v2_m3_verify_equivalence.py`](python/v2_m3_verify_equivalence.py) | V2.1 | Verifies numerical equivalence of `_fast_calc_ME` against official `cellanova.model.calc_ME` on 15,000-cell COVID/MS subsets and computes scale-matched (`lognorm`, `scale`, `denoised`) IFN effects. |
| [`python/v2_1_reconcile_accounting.py`](python/v2_1_reconcile_accounting.py) | V2.1 | Reconciles non-overlapping unique donor accounting across all three cohorts directly from raw donor/cell/sample metadata (`results/v2_donor_accounting_reconciled.tsv`). |
| [`python/v2_m8_build_release.py`](python/v2_m8_build_release.py) & [`python/v2_1_build_release.py`](python/v2_1_build_release.py) | V2-M8 / V2.1 | Builds checksummed V2.0 and V2.1 collaborator release ZIPs, complete figure bundles, `RELEASE_GUIDE.md`, and `SHA256SUMS.txt`. |

#### V2 / V2.1 R Statistical Inference, GSVA, Regulatory Networks & Figures (`R/`)

| Script | Stage | Responsibility |
|---|---|---|
| [`R/v2_m1_gse137143_de_pathway.R`](R/v2_m1_gse137143_de_pathway.R) | V2-M1 | Runs `edgeR` QL (primary), `limma-voom`, age-adjusted, and RSEM concordance models for CD4+ T, CD8+ T, and CD14+ monocytes, plus `fgsea`, `CAMERA`, and Kim *et al.* neddylation comparisons. |
| [`R/v2_m2_ms_fine_de_pathway.R`](R/v2_m2_ms_fine_de_pathway.R) | V2-M2 | Performs whole-PBMC and parent-lineage CLR composition tests, primary/secondary subcluster `edgeR` QL DE, `fgsea`/`CAMERA`, donor `UCell` signature tests, and broad-vs-fine concordance. |
| [`R/v2_m3_corroborate_gse137143.R`](R/v2_m3_corroborate_gse137143.R) | V2-M3 | Independently tests whether CellANOVA denoising improves `GSE144744` MS gene/pathway concordance against `GSE137143` sorted bulk profiles (never used for tuning). |
| [`R/v2_m4_gsva.R`](R/v2_m4_gsva.R) | V2-M4 | Computes donor-level `GSVA` (`2.0.0`) across 71 harmonized pathways (70 V1 panel + `REACTOME_NEDDYLATION`) across all three cohorts and compares against `fgsea`, `CAMERA`, `singscore`, and `UCell`. |
| [`R/v2_m5_decoupler_networks.R`](R/v2_m5_decoupler_networks.R) | V2-M5 | Infers `PROGENy` signaling footprints, `CollecTRI` `donor_ulm` and `de_stat_ulm` TF activities, and builds signed TF–target regulatory network node/edge tables. |
| [`R/v2_m6_replication_synthesis.R`](R/v2_m6_replication_synthesis.R) | V2-M6 / V2.1 | Executes bidirectional MS cross-modality gene/pathway replication, exploratory top-50 candidate highlights, *ARHGEF25* compartment audit, descriptive Stouffer/LODO synthesis, and 2D evidence table. |
| [`R/v2_m7_figures.R`](R/v2_m7_figures.R) | V2-M7 / V2.1 | Generates all 7 V2.1 Nature-family main figures (`figures/v2_main/`) and 13 hierarchical supplementary suites (`figures/v2_supplementary/`) in PDF, SVG, and 400 DPI PNG. |
| [`R/common/v2_utils.R`](R/common/v2_utils.R) & [`R/common/v2_plot_theme.R`](R/common/v2_plot_theme.R) | Shared | Portable V2 path/I/O/schema helpers and unified Nature-family 188 mm display typography and colorblind-safe palettes. |

#### V2 / V2.1 Slurm Batch Scripts (`slurm/`)

- `slurm/v2_m0_envs.sbatch`, `slurm/v2_m0_download_audit.sbatch`, `slurm/v2_m1_gse137143.sbatch`, `slurm/v2_m2_ms_fine.sbatch`, `slurm/v2_m3_prepare.sbatch`, `slurm/v2_m3_feasibility.sbatch`, `slurm/v2_m3_covid.sbatch`, `slurm/v2_m3_ms.sbatch`, `slurm/v2_m3_eval.sbatch`, `slurm/v2_m3_corroborate.sbatch`, `slurm/v2_m3_verify_equivalence.sbatch`, `slurm/v2_m4_gsva.sbatch`, `slurm/v2_m5_decoupler.sbatch`, `slurm/v2_m6_synthesis.sbatch`, `slurm/v2_m7_figures_report.sbatch` — standardized Slurm HPC wrappers sourcing [`slurm/submit_common.sh`](slurm/submit_common.sh) and recording walltime/RSS to [`logs/v2_execution_summary.tsv`](logs/v2_execution_summary.tsv).

<details>
<summary><strong>Preserved V1 (<code>M0–M6</code>) Python, R, and Slurm Script Reference</strong></summary>

#### V1 Python Data Engineering (`python/`)
| Script | Stage | Responsibility |
|---|---|---|
| [`python/m0_download.py`](python/m0_download.py) | M0 | Resumable SHA-256 downloader for `E-MTAB-10026` and `GSE144744` (`results/provenance_manifest.tsv`). |
| [`python/m0_verify_covid.py`](python/m0_verify_covid.py) | M0 | Chunked `h5py` raw integer UMI validation, 192 ADT excision, SDRF alignment, and deterministic 1-sample-per-donor selection. |
| [`python/m0_verify_ms.py`](python/m0_verify_ms.py) | M0 | Audits `GSE144744` counts, collapses 204 `sample_10X` libraries to 71 biological samples, and confirms `true_biological_pairing = FALSE`. |
| [`python/m1_pseudobulk.py`](python/m1_pseudobulk.py) | M1 | Donor whole-PBMC raw UMI pseudobulk aggregation with exact zero-discrepancy sum conservation. |
| [`python/m2_prepare_sc.py`](python/m2_prepare_sc.py) | M2 | Harmonizes 6 canonical lineages + `Other_PBMC`, verifies markers, exports UMAPs, and builds composition and lineage pseudobulks. |
| [`python/m3b_export_subsets.py`](python/m3b_export_subsets.py) | M3B/M3D | Blind donor-balanced query/reference export isolating author labels for post-mapping evaluation only. |
| [`python/m3c_prepare_ucell.py`](python/m3c_prepare_ucell.py) | M3C | Prepares `<=20k`-cell sparse `dgCMatrix` chunks across the shared HGNC universe for `UCell`. |
| [`python/m6_sdrf_audit.py`](python/m6_sdrf_audit.py) | M6 | Audits upstream `BGCV06`/`BGCV13` SDRF sample-ID prefix transpositions (`results/m6_sdrf_sample_audit.tsv`). |
| [`python/common/io.py`](python/common/io.py), [`cell_types.py`](python/common/cell_types.py), [`record_slurm.py`](python/common/record_slurm.py) | Shared | Portable path/TSV/HDF5 utilities, canonical cell-type harmonizer, and Slurm resource logger. |

#### V1 R Statistical Inference & Figures (`R/`)
| Script | Stage | Responsibility |
|---|---|---|
| [`R/m1_de.R`](R/m1_de.R) & [`R/m1_pathway.R`](R/m1_pathway.R) | M1 | Whole-PBMC design diagnostics, `edgeR` QL DE, donor `singscore`, and common-universe `fgseaMultilevel` (12,005 genes / 70 pathways). |
| [`R/m2_composition_de.R`](R/m2_composition_de.R) & [`R/m2_pathway.R`](R/m2_pathway.R) | M2 | 7-compartment CLR composition, lineage eligibility gating, lineage `edgeR` QL DE, and cell-type `fgsea`. |
| [`R/m3b_seurat_mapping.R`](R/m3b_seurat_mapping.R) | M3B | Blind bidirectional Seurat v5 reference projection (`0.50`/`0.60` thresholds) and held-out benchmarks. |
| [`R/m3c_ucell_scoring.R`](R/m3c_ucell_scoring.R) | M3C | Chunked `UCell` scoring across 6 immune axes, donor-level aggregation/tests, and pseudobulk concordance. |
| [`R/m3d_metaneighbor.R`](R/m3d_metaneighbor.R) | M3D | Symmetric `MetaNeighborUS` cross-cohort cell-type replicability AUROCs across 2,838 HVGs. |
| [`R/m4_cross_disease.R`](R/m4_cross_disease.R) | M4 | 4-way gene/pathway taxonomy, full-cohort LODO (104/22 folds), and sensitivities S1–S4. |
| [`R/m6_remediation.R`](R/m6_remediation.R) | M6 | Correlation-aware `limma-voom`/`CAMERA`, MS matched-stratum (S5), COVID excl.-Sanger (S6), *ARHGEF25* influence, adjusted signatures, and M3B donor CIs. |
| [`R/m5_figures.R`](R/m5_figures.R) | M5 | Generates preserved V1 main figures (`figures/main/`) and 8 V1 supplementary figures (`figures/supplementary/`). |
| [`R/common/edgeR_utils.R`](R/common/edgeR_utils.R), [`genesets.R`](R/common/genesets.R), [`io_schemas.R`](R/common/io_schemas.R), [`plot_theme.R`](R/common/plot_theme.R) | Shared | Full-rank `edgeR` QL helpers, locked `msigdbr 26.1.1` gene sets, schemas, and V1 plotting theme. |

</details>

---

## Supplementary Results, Figures & Preserved V1 Atlas

### V2.1 Supplementary Results & Tracked Summary Tables (`results/v2_*.tsv`)

All compact V2.1 numerical outputs are tracked directly in `results/` for full figure-to-table traceability:

| Analytical Domain | Key Supplementary Empirical Findings | Primary Tracked Tables |
|---|---|---|
| **Independent MS Bulk QC & Kim *et al.* Check (`V2-M1`)** | Audited all 427 GSMs across 144 donors; excluded 9 canonical-marker-discordant GSMs (~1,000-fold lineage mismatch) and 8 missing-count GSMs; confirmed `edgeR` vs. `limma-voom` (*ρ* = 0.939–0.956), age-adjusted (*ρ* = 0.915–0.954), and NCBI vs. RSEM (*ρ* = 0.813–0.847) agreement, ncRNA downregulation skew (92.6%–95.8%), and method-dependent `REACTOME_NEDDYLATION` enrichment (`fgsea` NES = +2.25 to +2.31 vs. GSVA/CAMERA nonsignificant). | [`v2_m1_gse137143_sample_audit.tsv`](results/v2_m1_gse137143_sample_audit.tsv), [`v2_m1_gse137143_eligibility_qc.tsv`](results/v2_m1_gse137143_eligibility_qc.tsv), [`v2_m1_gse137143_de_summary.tsv`](results/v2_m1_gse137143_de_summary.tsv), [`v2_m1_gse137143_pathway_fgsea_camera.tsv`](results/v2_m1_gse137143_pathway_fgsea_camera.tsv), [`v2_m1_gse137143_kim2021_comparison.tsv`](results/v2_m1_gse137143_kim2021_comparison.tsv) |
| **Fine-Grained MS Subclusters (`V2-M2`, *K* = 24)** | 19/24 subclusters met donor-depth eligibility; canonical markers verified across all 24 clusters; 0/24 CLR compositional shifts and 0/19 donor UCell signature shifts reached FDR < 0.05; primary and secondary subcluster DE tables document intra-lineage heterogeneity (`M01`/`M02`/`M06` vs. `M04`; `NK01` vs. `NK02`). | [`v2_m2_ms_subcluster_taxonomy.tsv`](results/v2_m2_ms_subcluster_taxonomy.tsv), [`v2_m2_ms_subcluster_eligibility.tsv`](results/v2_m2_ms_subcluster_eligibility.tsv), [`v2_m2_ms_subcluster_markers.tsv`](results/v2_m2_ms_subcluster_markers.tsv), [`v2_m2_ms_subcluster_de_primary.tsv`](results/v2_m2_ms_subcluster_de_primary.tsv), [`v2_m2_ms_subcluster_de_secondary.tsv`](results/v2_m2_ms_subcluster_de_secondary.tsv), [`v2_m2_ms_subcluster_signatures.tsv`](results/v2_m2_ms_subcluster_signatures.tsv) |
| **CellANOVA Diagnostics & Equivalence (`V2-M3`)** | Audited control-pool overlap across COVID-19 sites (Sanger 11 COVID / 0 CTRL excluded) and MS pools; swept `dim_me`/`dim_be`/`dim_te` hyperparameters on 15k subsets; verified `_fast_calc_ME` equivalence (`PASS_EQUIVALENT`, Pearson ≥ 0.99999999); decomposed IFN-α scaling vs. standardized attenuation across 7 signatures and all lineages; documented transductive held-out control evaluation. | [`v2_m3_cellanova_batch_audit.tsv`](results/v2_m3_cellanova_batch_audit.tsv), [`v2_m3_cellanova_equivalence_check.tsv`](results/v2_m3_cellanova_equivalence_check.tsv), [`v2_m3_cellanova_scale_matched_ifn.tsv`](results/v2_m3_cellanova_scale_matched_ifn.tsv), [`v2_m3_cellanova_hyperparam_sensitivity.tsv`](results/v2_m3_cellanova_hyperparam_sensitivity.tsv), [`v2_m3_cellanova_eval_heldout_controls.tsv`](results/v2_m3_cellanova_eval_heldout_controls.tsv), [`v2_m3_cellanova_eval_expression_signatures.tsv`](results/v2_m3_cellanova_eval_expression_signatures.tsv) |
| **Multi-Method GSVA Pathway Comparison (`V2-M4`)** | Compared donor-level `GSVA` (`2.0.0`, 71 pathways) directly against `fgsea`, `CAMERA`, `singscore`, and `UCell` across all three cohorts and fine MS subclusters, quantifying method-dependence of V1 `fgsea`-only opposite MS pathways vs. convergent COVID-19 interferon and bulk CD14+ monocyte GSVA remodeling. | [`v2_m4_gsva_disease_effects.tsv`](results/v2_m4_gsva_disease_effects.tsv), [`v2_m4_gsva_multimethod_comparison.tsv`](results/v2_m4_gsva_multimethod_comparison.tsv), [`v2_m4_gsva_cross_cohort_concordance.tsv`](results/v2_m4_gsva_cross_cohort_concordance.tsv), [`v2_m4_gsva_geneset_provenance.tsv`](results/v2_m4_gsva_geneset_provenance.tsv) |
| **PROGENy, CollecTRI & Regulatory Networks (`V2-M5`)** | Benchmarked donor-level `CollecTRI` ULM against complementary DE-statistic ULM (`de_stat_ulm`) across cohorts and published complete node and signed edge tables for all curated regulatory networks. | [`v2_m5_progeny_disease_effects.tsv`](results/v2_m5_progeny_disease_effects.tsv), [`v2_m5_collectri_summary.tsv`](results/v2_m5_collectri_summary.tsv), [`v2_m5_collectri_tf_activities.tsv`](results/v2_m5_collectri_tf_activities.tsv), [`v2_m5_pathway_tf_synthesis.tsv`](results/v2_m5_pathway_tf_synthesis.tsv), [`v2_m5_regulatory_network_nodes.tsv`](results/v2_m5_regulatory_network_nodes.tsv), [`v2_m5_regulatory_network_edges.tsv`](results/v2_m5_regulatory_network_edges.tsv) |
| **Cross-Modality Replication & 2D Synthesis (`V2-M6`)** | Full bidirectional broad and fine-subcluster gene replication (`GSE144744 <-> GSE137143`), 5-method pathway/TF replication matrix (`GSEA`, `CAMERA`, `GSVA`, `PROGENy`, `CollecTRI`), exploratory candidate highlights, *ARHGEF25* audit, descriptive 3-context Stouffer/LODO tables, and 12-finding 2D synthesis. | [`v2_m6_ms_cross_modality_gene_replication.tsv`](results/v2_m6_ms_cross_modality_gene_replication.tsv), [`v2_m6_ms_cross_modality_pathway_replication.tsv`](results/v2_m6_ms_cross_modality_pathway_replication.tsv), [`v2_m6_exploratory_candidate_highlights.tsv`](results/v2_m6_exploratory_candidate_highlights.tsv), [`v2_m6_arhgef25_replication_check.tsv`](results/v2_m6_arhgef25_replication_check.tsv), [`v2_m6_covid_vs_ms_synthesis.tsv`](results/v2_m6_covid_vs_ms_synthesis.tsv), [`v2_m6_five_tier_evidence_synthesis.tsv`](results/v2_m6_five_tier_evidence_synthesis.tsv) |
| **Preserved V1 Sensitivities (`S1–S6`)** | COVID-19 unadjusted vs. adjusted (S1, *ρ* = 0.914), combined MS 20v21 (S2, *ρ* = 0.683), female-only COVID-19 (S3, *ρ* = 0.867), COVID-19 mild/moderate & severe/critical vs. controls (S4, *ρ* = 0.979 / 0.907), MS matched processing strata (S5, *ρ* = 0.932 / 0.958), and COVID-19 excluding Sanger (S6, *ρ* = 0.998). | [`m4_sensitivity_summary.tsv`](results/m4_sensitivity_summary.tsv), [`m6_additional_sensitivity_summary.tsv`](results/m6_additional_sensitivity_summary.tsv), [`m6_camera_prioritized_summary.tsv`](results/m6_camera_prioritized_summary.tsv) |

### V2.1 Supplementary Figure Atlas (13 Figures across 7 Topics: `figures/v2_supplementary/`)

| Topic Directory | Supplementary Figure & Diagnostic Scope | Exports | Primary Source Tables |
|---|---|---|---|
| `gse137143_qc/` | **Supp. Fig. S1a:** `GSE137143` canonical marker purity (`CD3E` vs. `CD14`, `CD4` vs. `CD8A`) highlighting 9 excluded marker-discordant GSMs | [PDF](figures/v2_supplementary/gse137143_qc/supp_v2_gse137143_marker_purity_exclusions.pdf) · [SVG](figures/v2_supplementary/gse137143_qc/supp_v2_gse137143_marker_purity_exclusions.svg) · [PNG](figures/v2_supplementary/gse137143_qc/supp_v2_gse137143_marker_purity_exclusions.png) | [`v2_m1_gse137143_sample_audit.tsv`](results/v2_m1_gse137143_sample_audit.tsv) |
| `gse137143_qc/` | **Supp. Fig. S1b:** `GSE137143` pipeline concordance (`edgeR` vs. `limma-voom`, NCBI vs. RSEM) and Kim *et al.* neddylation gene effects | [PDF](figures/v2_supplementary/gse137143_qc/supp_v2_gse137143_ncbi_rsem_neddylation.pdf) · [SVG](figures/v2_supplementary/gse137143_qc/supp_v2_gse137143_ncbi_rsem_neddylation.svg) · [PNG](figures/v2_supplementary/gse137143_qc/supp_v2_gse137143_ncbi_rsem_neddylation.png) | [`v2_m1_gse137143_de_summary.tsv`](results/v2_m1_gse137143_de_summary.tsv), [`v2_m1_gse137143_kim2021_comparison.tsv`](results/v2_m1_gse137143_kim2021_comparison.tsv) |
| `ms_fine/` | **Supp. Fig. S2a:** `GSE144744` *K* = 24 fine-subcluster donor cell depth, DE eligibility gating (19/24), and canonical marker dotplot | [PDF](figures/v2_supplementary/ms_fine/supp_v2_ms_fine_eligibility_markers.pdf) · [SVG](figures/v2_supplementary/ms_fine/supp_v2_ms_fine_eligibility_markers.svg) · [PNG](figures/v2_supplementary/ms_fine/supp_v2_ms_fine_eligibility_markers.png) | [`v2_m2_ms_subcluster_eligibility.tsv`](results/v2_m2_ms_subcluster_eligibility.tsv), [`v2_m2_ms_subcluster_markers.tsv`](results/v2_m2_ms_subcluster_markers.tsv) |
| `ms_fine/` | **Supp. Fig. S2b:** Primary MS fine-subcluster covariate-adjusted donor UCell signature models (all FDR > 0.05) | [PDF](figures/v2_supplementary/ms_fine/supp_v2_ms_fine_ucell_signatures.pdf) · [SVG](figures/v2_supplementary/ms_fine/supp_v2_ms_fine_ucell_signatures.svg) · [PNG](figures/v2_supplementary/ms_fine/supp_v2_ms_fine_ucell_signatures.png) | [`v2_m2_ms_subcluster_signatures.tsv`](results/v2_m2_ms_subcluster_signatures.tsv) |
| `gsva_multimethod/` | **Supp. Fig. S3a:** Primary MS fine-subcluster GSVA standardized disease effects across 19 eligible subclusters (0/19 FDR < 0.05) | [PDF](figures/v2_supplementary/gsva_multimethod/supp_v2_gsva_fine_subclusters.pdf) · [SVG](figures/v2_supplementary/gsva_multimethod/supp_v2_gsva_fine_subclusters.svg) · [PNG](figures/v2_supplementary/gsva_multimethod/supp_v2_gsva_fine_subclusters.png) | [`v2_m4_gsva_disease_effects.tsv`](results/v2_m4_gsva_disease_effects.tsv) |
| `gsva_multimethod/` | **Supp. Fig. S3b:** Method-dependence comparison of rank-based `fgsea` NES versus donor-level `GSVA` standardized effects across all three cohorts | [PDF](figures/v2_supplementary/gsva_multimethod/supp_v2_gsva_vs_fgsea_method_dependence.pdf) · [SVG](figures/v2_supplementary/gsva_multimethod/supp_v2_gsva_vs_fgsea_method_dependence.svg) · [PNG](figures/v2_supplementary/gsva_multimethod/supp_v2_gsva_vs_fgsea_method_dependence.png) | [`v2_m4_gsva_multimethod_comparison.tsv`](results/v2_m4_gsva_multimethod_comparison.tsv) |
| `decoupler/` | **Supp. Fig. S4:** `CollecTRI` donor-level ULM versus complementary DE-statistic ULM concordance in COVID-19 whole PBMC | [PDF](figures/v2_supplementary/decoupler/supp_v2_decoupler_collectri_donor_vs_destat.pdf) · [SVG](figures/v2_supplementary/decoupler/supp_v2_decoupler_collectri_donor_vs_destat.svg) · [PNG](figures/v2_supplementary/decoupler/supp_v2_decoupler_collectri_donor_vs_destat.png) | [`v2_m5_collectri_tf_activities.tsv`](results/v2_m5_collectri_tf_activities.tsv) |
| `replication/` | **Supp. Fig. S5a:** Fine MS subcluster exploratory top-50 gene replication against `GSE137143` sorted bulk profiles | [PDF](figures/v2_supplementary/replication/supp_v2_replication_fine_subclusters.pdf) · [SVG](figures/v2_supplementary/replication/supp_v2_replication_fine_subclusters.svg) · [PNG](figures/v2_supplementary/replication/supp_v2_replication_fine_subclusters.png) | [`v2_m6_ms_cross_modality_gene_replication.tsv`](results/v2_m6_ms_cross_modality_gene_replication.tsv) |
| `replication/` | **Supp. Fig. S5b:** Bidirectional MS gene replication counts (`sc->Bulk` vs. `Bulk->sc`) and 5-method pathway/TF concordance heatmap | [PDF](figures/v2_supplementary/replication/supp_v2_replication_bidirectional_and_5method.pdf) · [SVG](figures/v2_supplementary/replication/supp_v2_replication_bidirectional_and_5method.svg) · [PNG](figures/v2_supplementary/replication/supp_v2_replication_bidirectional_and_5method.png) | [`v2_m6_ms_cross_modality_gene_replication.tsv`](results/v2_m6_ms_cross_modality_gene_replication.tsv), [`v2_m6_ms_cross_modality_pathway_replication.tsv`](results/v2_m6_ms_cross_modality_pathway_replication.tsv) |
| `replication/` | **Supp. Fig. S5c:** MS scRNA-vs-bulk GSVA concordance across broad/fine populations and descriptive 3-context Stouffer *Z* & LODO stability | [PDF](figures/v2_supplementary/replication/supp_v2_stouffer_lodo_and_gsva_concordance.pdf) · [SVG](figures/v2_supplementary/replication/supp_v2_stouffer_lodo_and_gsva_concordance.svg) · [PNG](figures/v2_supplementary/replication/supp_v2_stouffer_lodo_and_gsva_concordance.png) | [`v2_m4_gsva_cross_cohort_concordance.tsv`](results/v2_m4_gsva_cross_cohort_concordance.tsv), [`v2_m6_covid_vs_ms_synthesis.tsv`](results/v2_m6_covid_vs_ms_synthesis.tsv) |
| `v1_preserved/` | **Supp. Fig. S6:** Preserved V1 sensitivity log₂FC Spearman concordance across all six sensitivity suites (`S1–S6`) | [PDF](figures/v2_supplementary/v1_preserved/supp_v2_v1_preserved_sensitivities_s1_s6.pdf) · [SVG](figures/v2_supplementary/v1_preserved/supp_v2_v1_preserved_sensitivities_s1_s6.svg) · [PNG](figures/v2_supplementary/v1_preserved/supp_v2_v1_preserved_sensitivities_s1_s6.png) | [`m4_sensitivity_summary.tsv`](results/m4_sensitivity_summary.tsv), [`m6_additional_sensitivity_summary.tsv`](results/m6_additional_sensitivity_summary.tsv) |
| `cellanova/` | **Supp. Fig. S7a:** CellANOVA control-pool stratum audit (Sanger 0-control exclusion) and 15k-cell hyperparameter sweep | [PDF](figures/v2_supplementary/cellanova/supp_v2_cellanova_batch_audit_hyperparam.pdf) · [SVG](figures/v2_supplementary/cellanova/supp_v2_cellanova_batch_audit_hyperparam.svg) · [PNG](figures/v2_supplementary/cellanova/supp_v2_cellanova_batch_audit_hyperparam.png) | [`v2_m3_cellanova_batch_audit.tsv`](results/v2_m3_cellanova_batch_audit.tsv), [`v2_m3_cellanova_hyperparam_sensitivity.tsv`](results/v2_m3_cellanova_hyperparam_sensitivity.tsv) |
| `cellanova/` | **Supp. Fig. S7b:** Batch-colored (COVID sites, MS pools) and clinical disease-status UMAPs across Uncorrected, Harmony, and CellANOVA | [PDF](figures/v2_supplementary/cellanova/supp_v2_cellanova_batch_disease_umaps.pdf) · [SVG](figures/v2_supplementary/cellanova/supp_v2_cellanova_batch_disease_umaps.svg) · [PNG](figures/v2_supplementary/cellanova/supp_v2_cellanova_batch_disease_umaps.png) | [`v2_m3_cellanova_eval_batch_identity.tsv`](results/v2_m3_cellanova_eval_batch_identity.tsv) |

<details>
<summary><strong>Preview V2.1 Supplementary Figures (Inline Gallery)</strong></summary>

#### `GSE137143` Marker Purity, Pipeline Concordance & Neddylation (`S1a`, `S1b`)
<p align="center">
  <img src="figures/v2_supplementary/gse137143_qc/supp_v2_gse137143_marker_purity_exclusions.png" alt="Supplementary Figure S1a: GSE137143 canonical marker purity and 9 excluded discordant GSMs" width="100%" />
</p>
<p align="center">
  <img src="figures/v2_supplementary/gse137143_qc/supp_v2_gse137143_ncbi_rsem_neddylation.png" alt="Supplementary Figure S1b: GSE137143 edgeR vs limma-voom, NCBI vs RSEM, and Kim 2021 neddylation genes" width="100%" />
</p>

#### Fine-Grained MS Subcluster Eligibility, Markers & UCell Signatures (`S2a`, `S2b`)
<p align="center">
  <img src="figures/v2_supplementary/ms_fine/supp_v2_ms_fine_eligibility_markers.png" alt="Supplementary Figure S2a: GSE144744 K=24 fine subcluster eligibility and canonical markers" width="100%" />
</p>
<p align="center">
  <img src="figures/v2_supplementary/ms_fine/supp_v2_ms_fine_ucell_signatures.png" alt="Supplementary Figure S2b: Primary MS fine subcluster donor UCell signature models" width="100%" />
</p>

#### Multi-Method Pathway Sensitivity & CollecTRI Mode Concordance (`S3b`, `S4`)
<p align="center">
  <img src="figures/v2_supplementary/gsva_multimethod/supp_v2_gsva_vs_fgsea_method_dependence.png" alt="Supplementary Figure S3b: Method dependence comparing fgsea NES and donor-level GSVA beta" width="100%" />
</p>
<p align="center">
  <img src="figures/v2_supplementary/decoupler/supp_v2_decoupler_collectri_donor_vs_destat.png" alt="Supplementary Figure S4: CollecTRI donor ULM vs DE-statistic ULM concordance" width="100%" />
</p>

#### Bidirectional Replication, 5-Method Concordance & Descriptive Stouffer/LODO (`S5b`, `S5c`)
<p align="center">
  <img src="figures/v2_supplementary/replication/supp_v2_replication_bidirectional_and_5method.png" alt="Supplementary Figure S5b: Bidirectional gene replication and 5-method pathway/TF concordance" width="100%" />
</p>
<p align="center">
  <img src="figures/v2_supplementary/replication/supp_v2_stouffer_lodo_and_gsva_concordance.png" alt="Supplementary Figure S5c: MS GSVA concordance and descriptive 3-context Stouffer Z and LODO" width="100%" />
</p>

#### CellANOVA Control-Pool Audit, Hyperparameters & Batch/Disease UMAPs (`S7a`, `S7b`)
<p align="center">
  <img src="figures/v2_supplementary/cellanova/supp_v2_cellanova_batch_audit_hyperparam.png" alt="Supplementary Figure S7a: CellANOVA control-pool audit and hyperparameter sensitivity" width="100%" />
</p>
<p align="center">
  <img src="figures/v2_supplementary/cellanova/supp_v2_cellanova_batch_disease_umaps.png" alt="Supplementary Figure S7b: CellANOVA batch-colored and clinical status UMAPs" width="100%" />
</p>

#### Preserved V1 Sensitivity Concordance `S1–S6` (`S6`)
<p align="center">
  <img src="figures/v2_supplementary/v1_preserved/supp_v2_v1_preserved_sensitivities_s1_s6.png" alt="Supplementary Figure S6: Preserved V1 sensitivity log2FC Spearman concordance across S1-S6" width="100%" />
</p>

</details>

<details>
<summary><strong>Preserved V1.0 Main (5) &amp; Supplementary (8) Figure Atlas</strong> (branch <code>v1</code> · tag <code>v1.0-release</code>)</summary>

Every V1.0 analytical output (`results/m0..m6_*.tsv`), figure (`figures/main/`, `figures/supplementary/`, [`figures/archive_v1/README.md`](figures/archive_v1/README.md)), and report ([`report/executive_brief.pdf`](report/executive_brief.pdf), [`report/report.pdf`](report/report.pdf)) is preserved intact:

**V1 Main Figures (`figures/main/`):**
- **V1 Fig. 1:** Study design, cohort arms, donor ages, and mean PBMC composition — [PDF](figures/main/fig1_study_design_cohorts.pdf) · [SVG](figures/main/fig1_study_design_cohorts.svg) · [PNG](figures/main/fig1_study_design_cohorts.png)
- **V1 Fig. 2:** Whole-PBMC DE volcanoes (*ARHGEF25* audit), UMAPs, CLR composition, and lineage DE — [PDF](figures/main/fig2_global_celltype_responses.pdf) · [SVG](figures/main/fig2_global_celltype_responses.svg) · [PNG](figures/main/fig2_global_celltype_responses.png)
- **V1 Fig. 3:** Common-universe 4-way pathway concordance (70 pathways), correlation-aware CAMERA, and sensitivities S1–S6 — [PDF](figures/main/fig3_pathways_sensitivity.pdf) · [SVG](figures/main/fig3_pathways_sensitivity.svg) · [PNG](figures/main/fig3_pathways_sensitivity.png)
- **V1 Fig. 4:** Bidirectional Seurat v5 mapping, MetaNeighbor AUROCs, confusion matrices, and donor bootstrap CIs — [PDF](figures/main/fig4_reference_mapping_replicability.pdf) · [SVG](figures/main/fig4_reference_mapping_replicability.svg) · [PNG](figures/main/fig4_reference_mapping_replicability.png)
- **V1 Fig. 5:** Single-cell UCell heterogeneity, donor-level shifts, adjusted signature models, and pseudobulk concordance — [PDF](figures/main/fig5_cellular_signature_heterogeneity.pdf) · [SVG](figures/main/fig5_cellular_signature_heterogeneity.svg) · [PNG](figures/main/fig5_cellular_signature_heterogeneity.png)

**V1 Supplementary Figures (`figures/supplementary/<topic>/`):**
- `qc/`: Pseudobulk UMI conservation ([PDF](figures/supplementary/qc/supp_qc_pseudobulk_conservation.pdf) · [PNG](figures/supplementary/qc/supp_qc_pseudobulk_conservation.png)) & *ARHGEF25* influence audit ([PDF](figures/supplementary/qc/supp_qc_arhgef25_audit.pdf) · [PNG](figures/supplementary/qc/supp_qc_arhgef25_audit.png))
- `whole_pbmc/`: Donor singscore distributions ([PDF](figures/supplementary/whole_pbmc/supp_whole_pbmc_singscore_distributions.pdf) · [PNG](figures/supplementary/whole_pbmc/supp_whole_pbmc_singscore_distributions.png))
- `single_cell/`: Lineage eligibility & canonical markers ([PDF](figures/supplementary/single_cell/supp_sc_celltype_eligibility_markers.pdf) · [PNG](figures/supplementary/single_cell/supp_sc_celltype_eligibility_markers.png))
- `reference_mapping/`: Bidirectional M3B metrics & thresholds ([PDF](figures/supplementary/reference_mapping/supp_m3b_bidirectional_metrics_confusion.pdf) · [PNG](figures/supplementary/reference_mapping/supp_m3b_bidirectional_metrics_confusion.png))
- `ucell/`: Donor-level M3C UCell Wilcoxon tests ([PDF](figures/supplementary/ucell/supp_m3c_ucell_donor_celltype_tests.pdf) · [PNG](figures/supplementary/ucell/supp_m3c_ucell_donor_celltype_tests.png))
- `cross_disease/`: Cell-type cross-disease fgsea concordance ([PDF](figures/supplementary/cross_disease/supp_m4_cross_disease_celltype_fgsea.pdf) · [PNG](figures/supplementary/cross_disease/supp_m4_cross_disease_celltype_fgsea.png))
- `robustness/`: Full-cohort LODO intervals & S1–S6 sensitivities ([PDF](figures/supplementary/robustness/supp_m4_lodo_and_sensitivities.pdf) · [PNG](figures/supplementary/robustness/supp_m4_lodo_and_sensitivities.png))

</details>

---

## Workflow Architecture & Reproducibility

```mermaid
flowchart LR
    V1["V1 Baseline (M0–M6)<br/>E-MTAB-10026 + GSE144744<br/>Raw UMI DE · CLR · CAMERA · Seurat · UCell · MetaNeighbor"]
    V2M0["V2-M0 · Init & Audit<br/>V2_PROTOCOL.md · V2 Envs<br/>GSE137143 427 GSMs · 9 Marker Excl."]
    V2M1["V2-M1 · MS Sorted Bulk<br/>CD4+ / CD8+ / CD14+ edgeR + voom<br/>fgsea · CAMERA · Kim 2021 Check"]
    V2M2["V2-M2 · Fine MS scRNA<br/>K=24 Subclusters · 19 DE-Eligible<br/>CLR · Subcluster DE · UCell"]
    V2M3["V2-M3 · CellANOVA<br/>Independent COVID & MS Models<br/>_fast_calc_ME Equiv. · Scale-Matched IFN"]
    V2M4["V2-M4 · Donor GSVA<br/>71 Pathways across 3 Cohorts<br/>GSVA vs fgsea / CAMERA / UCell"]
    V2M5["V2-M5 · Regulatory Programs<br/>PROGENy · CollecTRI ULM<br/>Curated Signed TF–Target Networks"]
    V2M6["V2-M6 · Synthesis<br/>MS Cross-Modality Replication<br/>ARHGEF25 · 2D Evidence Synthesis"]
    V2M7["V2-M7/M8 · V2.1 Release<br/>Figs 1–7 + 13 Supp · Brief & Report<br/>Strict Tests & Checksummed Archives"]

    V1 --> V2M0
    V2M0 --> V2M1
    V2M0 --> V2M2
    V2M0 --> V2M3
    V2M1 --> V2M4
    V2M2 --> V2M4
    V2M4 --> V2M5
    V2M1 --> V2M6
    V2M2 --> V2M6
    V2M3 --> V2M6
    V2M5 --> V2M6
    V2M6 --> V2M7

    classDef base fill:#f4f6f9,stroke:#1f2937,stroke-width:1.4px,color:#111827
    classDef infer fill:#eef3f9,stroke:#2b4c7e,stroke-width:1.4px,color:#111827
    classDef xcohort fill:#f3eff8,stroke:#6b3fa0,stroke-width:1.4px,color:#111827
    classDef robust fill:#f9eff0,stroke:#9b2c2c,stroke-width:1.4px,color:#111827
    classDef report fill:#edf5f0,stroke:#2f6f4e,stroke-width:1.4px,color:#111827

    class V1,V2M0 base
    class V2M1,V2M2,V2M4 infer
    class V2M3,V2M5 xcohort
    class V2M6 robust
    class V2M7 report
```

### Pinned Computational Stack

| Environment | Manager & Lockfiles | Pinned Core Packages |
|---|---|---|
| **Python Primary (`py-uv`)** | `uv` ([`pyproject.toml`](pyproject.toml), [`uv.lock`](uv.lock)) | `Python 3.12`, `anndata`, `scanpy`, `h5py`, `scipy`, `pandas`, `pyarrow`, `pytest` |
| **V1 R / Quarto (`comp-immuno`)** | `Conda` + `renv` ([`envs/environment.yml`](envs/environment.yml), [`envs/environment.explicit.txt`](envs/environment.explicit.txt), [`envs/renv.lock`](envs/renv.lock)) | `R 4.4.3`, `edgeR 4.4.0`, `limma 3.62.1`, `fgsea 1.32.2`, `singscore 1.26.0`, `Seurat 5.5.1`, `UCell 2.10.1`, `MetaNeighbor 1.26.0`, `msigdbr 26.1.1`, `testthat 3.3.2`, `Quarto 1.11.9` |
| **V2 R / GSVA / decoupleR (`comp-immuno-v2`)** | `Conda` + `renv` ([`envs/v2_environment.yml`](envs/v2_environment.yml), [`envs/v2_environment.explicit.txt`](envs/v2_environment.explicit.txt), [`envs/v2_renv.lock`](envs/v2_renv.lock)) | V1 core stack + `GSVA 2.0.0`, `decoupleR 2.12.0`, `OmnipathR 3.14.0`, `org.Hs.eg.db 3.20.0`, `igraph 2.3.4`, `ggraph 2.2.2` ([`results/v2_environment_manifest.tsv`](results/v2_environment_manifest.tsv)) |
| **CellANOVA Isolated (`py-cellanova`)** | `Conda` + `pip` ([`envs/v2_cellanova_environment.yml`](envs/v2_cellanova_environment.yml), [`envs/v2_cellanova_pip_freeze.txt`](envs/v2_cellanova_pip_freeze.txt)) | `Python 3.11.18`, `cellanova 0.1.0`, `harmonypy 2.1.0`, `scanpy 1.11.5`, `anndata 0.12.19`, `scipy 1.17.1`, `numpy 2.4.6` |

<details>
<summary><strong>Slurm Execution Footprint &amp; Repository Layout</strong> (V1: <code>27</code> jobs · <code>3.53</code> hr · <code>14.43 GB</code> RSS | V2/V2.1: <code>29</code> jobs · <code>2.84</code> hr · <code>47.53 GB</code> RSS)</summary>

- **Compute Provenance:** V1 baseline ([`logs/execution_summary.tsv`](logs/execution_summary.tsv)) ran `27` Slurm jobs in `3.53` cumulative wall-hours (`12,697 s`, peak `14.43 GB` RSS); V2/V2.1 extension ([`logs/v2_execution_summary.tsv`](logs/v2_execution_summary.tsv)) ran `29` Slurm jobs (`EXIT 0`) in `2.84` cumulative wall-hours (`10,231 s`, peak `47.529 GB` RSS on full COVID-19 CellANOVA).
- **Strict Verification (`COMP_IMMUNO_STRICT=1 make test && COMP_IMMUNO_STRICT=1 make v2_test`):** V1 `15/15` pytest + `204,789` testthat assertions; V2+V2.1 `31/31` pytest + `111,224` testthat assertions (`0` failed/warned/skipped).

```text
comparative-immunogenomics/
├── PROTOCOL.md & V2_PROTOCOL.md # Frozen V1 protocol & versioned exploratory V2 protocol
├── AUDIT.md & PRESERVATION.md   # Independent verification guide & archive/backup manifest
├── Makefile                     # Portable local + Slurm HPC orchestration & strict V1/V2 test targets
├── pyproject.toml & uv.lock     # Locked primary Python environment specification
├── envs/                        # V1 & V2 Conda/renv specs + isolated py-cellanova specs
├── python/                      # V1 (m0–m6) + V2/V2.1 (GSE137143, fine MS, CellANOVA, accounting, release)
├── R/                           # V1 (m1–m6) + V2/V2.1 (edgeR, voom, CAMERA, GSVA, decoupleR, figures)
├── slurm/                       # Standardized Slurm HPC batch wrappers (V1 + V2/V2.1)
├── results/                     # Compact auditable TSV summaries (m0..m6 & v2_m1..v2_m6)
├── figures/
│   ├── v2_main/                 # V2.1 Nature-family Main Figures 1–7 (.pdf, .svg, 400 DPI .png)
│   ├── v2_supplementary/        # V2.1 13 supplementary suites across 7 topic directories
│   ├── main/ & supplementary/   # Preserved V1 figures (Figs 1–5 + 8 Supp across 7 topics)
│   └── archive_v1/              # Archived v1 main figures for traceability
├── report/                      # V2.1 & preserved V1 Quarto briefs, full reports, headers & BibTeX
├── logs/                        # Slurm execution_summary.tsv (V1) & v2_execution_summary.tsv (V2)
└── tests/                       # Strict V1 (pytest + testthat) & V2/V2.1 (v2_pytest + v2_testthat) suites
```

</details>

---

## Methodological Rigor & Non-Overclaiming Guardrails

| Analytical Pitfall | Enforced Safeguard & Audit Trail |
|---|---|
| **Donor double-counting across visits or compartments** | Strict non-overlapping unique donor accounting ([`results/v2_donor_accounting_reconciled.tsv`](results/v2_donor_accounting_reconciled.tsv)) separates 336 unique donors from 19 repeat draws, 641 biological samples, 774 sequencing lanes/libraries, and 247 multi-compartment sorted bulk profiles. |
| **Post-hoc analytical drift & file bloat** | [PROTOCOL.md](PROTOCOL.md) and [V2_PROTOCOL.md](V2_PROTOCOL.md) strictly precede their respective DE analyses in Git history; zero raw matrices, `.h5ad`/`.rds`, or files >25 MB are tracked. |
| **Count distortion & imputed DE** | Primary quasi-likelihood models operate strictly on untouched raw integer counts (verified zero-discrepancy pseudobulk conservation; 192 ADT features excised in COVID-19; 9 marker-discordant GSMs excluded in `GSE137143`). CellANOVA is evaluated strictly separately and never used as primary DE input. |
| **Conflating single-cohort discovery with cross-cohort replication** | Two-dimensional evidence classification ([`results/v2_m6_five_tier_evidence_synthesis.tsv`](results/v2_m6_five_tier_evidence_synthesis.tsv)) separates within-cohort statistical support from cross-cohort corroboration; primary (11v11) and non-independent secondary (20v21) MS comparisons are clearly labeled; exploratory top-50 candidates carry explicit `n = 50` BH scope and overlapping-donor caveats. |
| **Scale mismatch & transductive integration claims** | Custom `_fast_calc_ME` is verified numerically equivalent to official `cellanova==0.1.0`; IFN-α amplitude comparisons are scale-matched and donor-standardized; held-out healthy donor checks are explicitly qualified as out-of-control-pool (transductive HVG/scaling/ME/TE), not fully external donor generalization. |
| **Uncalibrated transfer scores & open-set blind spots** | Blind bidirectional Seurat v5 mapping reports matched six-lineage agreement (93.5% / 94.7%) alongside all-qualifying agreement (91.4% / 86.1%) and explicitly documents open-set absorption of >93% of unsupported `Other PBMC` cells. |
| **Causal, experimental binding, or clinical overclaiming** | All CLR shifts reflect relative composition; GSVA, PROGENy, CollecTRI, and curated regulatory networks are observational and prior-knowledge-based (no experimental TF-binding, causal mechanism, diagnostic, or therapeutic claims). |

For step-by-step independent verification instructions covering every safeguard above, consult [AUDIT.md](AUDIT.md).

---

## Data and Software Licensing and Redistribution

- **Public Primary Datasets (Not Redistributed in Git):** Raw expression archives remain subject to the terms of their originating repositories: **ArrayExpress / BioStudies `E-MTAB-10026`** (Stephenson *et al.*, 2021), **NCBI GEO `GSE144744`** (Kaufmann *et al.*, 2021), and **NCBI GEO `GSE137143`** (Kim *et al.*, 2021). Raw matrices and heavy intermediates are retrieved reproducibly with SHA-256 verification into external `SCRATCH_ROOT` storage.
- **Curated Pathway & Prior-Knowledge Resources:** MSigDB Hallmark and Reactome gene sets (`msigdbr 26.1.1`) are used under **CC-BY 4.0** terms; PROGENy signaling footprints and CollecTRI transcription-factor regulons are accessed via `decoupleR` / `OmnipathR` with exact snapshot provenance archived in `results/`.
- **Third-Party Software Stack:** All dependencies are open-source scientific packages pinned in [`pyproject.toml`](pyproject.toml), [`uv.lock`](uv.lock), and [`envs/`](envs/).
- **Repository Access:** This repository is maintained as **private** for PI and authorized collaborator review.

---

## References

1. Stephenson, E. *et al.* Single-cell multi-omics analysis of the immune response in COVID-19. *Nature Medicine* **27**, 904–916 (2021). [doi:10.1038/s41591-021-01329-2](https://doi.org/10.1038/s41591-021-01329-2) · ArrayExpress `E-MTAB-10026`.
2. Kaufmann, M. *et al.* Identifying CNS-colonizing T cells as potential therapeutic targets to prevent progression of multiple sclerosis. *Med* **2**, 296–312 (2021). [doi:10.1016/j.medj.2021.01.006](https://doi.org/10.1016/j.medj.2021.01.006) · GEO `GSE144744`.
3. Kim, K. *et al.* Cell type-specific transcriptomics identifies neddylation as a novel therapeutic target in multiple sclerosis. *Brain* **144**, 450–461 (2021). [doi:10.1093/brain/awaa421](https://doi.org/10.1093/brain/awaa421) · GEO `GSE137143`.
4. Zhang, Z. *et al.* Recovery of biological signals lost in single-cell batch integration with CellANOVA. *Nature Biotechnology* (2025).
5. Korsunsky, I. *et al.* Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods* **16**, 1289–1296 (2019).
6. Hänzelmann, S., Castelo, R. & Guinney, J. GSVA: gene set variation analysis for microarray and RNA-seq data. *BMC Bioinformatics* **14**, 7 (2013).
7. Badia-i-Mompel, P. *et al.* decoupleR: ensemble of computational methods to infer biological activities from omics data. *Bioinformatics Advances* **2**, vbac016 (2022).
8. Schubert, M. *et al.* Perturbation-response genes reveal signaling footprints in cancer gene expression. *Nature Communications* **9**, 20 (2018).
9. Müller-Dott, S. *et al.* Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. *Nucleic Acids Research* **51**, 10934–10949 (2023).
10. Robinson, M. D., McCarthy, D. J. & Smyth, G. K. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics* **26**, 139–140 (2010).
11. Chen, Y., Lun, A. T. L. & Smyth, G. K. From reads to genes to pathways: differential expression analysis of RNA-Seq experiments using Rsubread and the edgeR quasi-likelihood pipeline. *F1000Research* **5**, 1438 (2016).
12. Ritchie, M. E. *et al.* limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research* **43**, e47 (2015). [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007).
13. Law, C. W., Chen, Y., Shi, W. & Smyth, G. K. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biology* **15**, R29 (2014). [doi:10.1186/gb-2014-15-2-r29](https://doi.org/10.1186/gb-2014-15-2-r29).
14. Wu, D. & Smyth, G. K. Camera: a competitive gene set test accounting for inter-gene correlation. *Nucleic Acids Research* **40**, e133 (2012). [doi:10.1093/nar/gks461](https://doi.org/10.1093/nar/gks461).
15. Korotkevich, G. *et al.* Fast gene set enrichment analysis. *bioRxiv* 060012 (2021).
16. Foroutan, M. *et al.* Single sample scoring of molecular phenotypes. *BMC Bioinformatics* **19**, 404 (2018).
17. Hao, Y. *et al.* Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nature Biotechnology* **42**, 293–304 (2024).
18. Andreatta, M. & Carmona, S. J. UCell: robust and scalable single-cell gene signature scoring. *Computational and Structural Biotechnology Journal* **19**, 3796–3798 (2021).
19. Crow, M., Paul, A., Ballouz, S., Huang, Z. J. & Gillis, J. Characterizing the replicability of cell types defined by single cell RNA-sequencing data using MetaNeighbor. *Nature Communications* **9**, 884 (2018).
20. Aitchison, J. *The Statistical Analysis of Compositional Data* (Chapman and Hall, 1986).

---

## Citation

If you build upon this comparative workflow, audit structure, or reproducible analysis code, please cite this repository alongside the original COVID-19 (Stephenson *et al.*, 2021) and multiple sclerosis (Kaufmann *et al.*, 2021; Kim *et al.*, 2021) studies:

```bibtex
@misc{comparative_immunogenomics_v2_1_2026,
  title        = {Comparative Immune Transcriptional and Regulatory Landscapes in COVID-19 and Multiple Sclerosis},
  author       = {{DataCenter-NMC}},
  year         = {2026},
  howpublished = {\url{https://github.com/DataCenter-NMC/comparative-immunogenomics}},
  note         = {Release v2.1-release: Donor-resolved multi-cohort comparative immunogenomics synthesis across E-MTAB-10026, GSE144744, and GSE137143}
}
```
