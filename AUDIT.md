# Independent Scientific Audit Instructions (`AUDIT.md`)

This document provides step-by-step, reproducible verification commands for an independent reviewer to audit both the preserved **V1.0 baseline (M0 through M6)** against `PROTOCOL.md` and the **V2.0 Three-Cohort Comparative Synthesis (V2-M0 through V2-M8)** against `V2_PROTOCOL.md`, including **M3B (Seurat v5 Reference Mapping)**, **M3C (`UCell` Cellular Scoring)**, **M3D (`MetaNeighbor`)**, `CAMERA`, `GSE137143` sorted bulk MS validation, fine `K=24` MS subclusters, control-pool `CellANOVA`, `GSVA`, `PROGENy`/`CollecTRI`, and the 5-tier synthesis.

All audit commands below are lightweight, portable (configurable via `REPO_ROOT` and `SCRATCH_ROOT`), and safe to run locally or on an HPC login node using tracked `results/*.tsv`, Git history, source scripts, and `make test`.

---

## 1. Git Protocol Freeze & Repository Hygiene Audit

Verify that `PROTOCOL.md` (including the timestamped M3B/M3C/M3D amendment) was committed **prior** to any disease-associated differential expression scripts/results, that no large files (`>25 MB`) or prohibited matrix binaries are tracked, and that no sensitive clinical columns (`sample_date`, `birth_year`) are committed.

```bash
# Check chronological commit order (M0a PROTOCOL.md before M1/M2/M4 DE commits)
git log --reverse --pretty=format:"%h %ai %s" --stat

# Confirm zero tracked files > 25 MB and zero .h5ad/.rds/.mtx/.gz tracked
git ls-files -z | xargs -0 ls -lh | awk '$5 ~ /M|G/ {print $5, $9}'
git ls-files | grep -E '\.(h5ad|h5|rds|rdata|mtx|parquet|gz)$' || echo "PASS: No binary matrices tracked"

# Run automated Git, schema, size, and Slurm execution checks
COMP_IMMUNO_STRICT=1 make test
```

---

## 2. Dataset Provenance, Count Integrity & Cohort Exclusions (M0)

1. **Provenance (`results/provenance_manifest.tsv`)**: Confirm SHA-256, byte counts, UTC timestamps, source URLs, and `fallback_used = FALSE` for all 6 downloaded files (`E-MTAB-10026.*`, `covid_portal_210320_with_raw.h5ad`, `GSE144744_*`).
2. **Count, Feature & SDRF Sample Integrity (`results/m0_count_integrity.tsv`, `results/m6_sdrf_sample_audit.tsv`, `results/m1_pseudobulk_conservation.tsv`)**:
   - Confirm `COVID19_EMTAB10026` filtered strictly to `24,737` `Gene Expression` RNA features and excluded all `192` `Antibody Capture` ADT features (`status = PASS`).
   - Confirm nonnegative integer UMI counts (`max_frac = 0.0`, `neg = 0`, `nonfinite = 0`) in both datasets.
   - Confirm `obs_vs_sdrf_sample_correspondence` (`141/143`) is explicitly marked `WARN` (never unconditional `PASS`) and fully reconciled in `results/m6_sdrf_sample_audit.tsv` (upstream `BGCV06`/`BGCV13` pool-prefix swap; `BGCV06_CV0201` excluded at `D28`, `BGCV13_CV0326` retained from `h5ad` `obs` within `Cambridge` with zero covariate impact).
   - Confirm technical lane aggregation in `GSE144744` (`204` `sample_10X` rows -> `71` biological samples) and `diff = 0` exact pseudobulk sum conservation across all `104` COVID-19 and `22` primary MS donors.
3. **Cohort Definitions (`results/m0_cohort_summary.tsv`)**:
   - Total unique donors across both studies: `192` (`130` COVID + `62` MS) = `126` primary + `19` secondary MS (`9 MS1 + 10 HI1`) + `47` exclusively excluded (`26` COVID + `21` MS).
   - COVID-19: `81` acute symptomatic `COVID` vs `23` unstimulated `CTRL`, strictly 1 sample/donor (`10` primary COVID donors also have excluded repeat draws).
   - Primary MS: `11` treatment-naive female `MS2` vs `11` female `HI2`.
   - Secondary MS: `MS1` (`n = 9`, also contributing longitudinal `MS1_nat`) explicitly labeled `Previously treated RRMS` (never treatment-naive).
   - Excluded: `PPMS`, `HI3`, `MS1_nat`, `Non_covid`, `LPS`, `Asymptomatic`.

```bash
column -t -s $'\t' results/m0_cohort_summary.tsv
column -t -s $'\t' results/m0_count_integrity.tsv
awk -F'\t' 'NR>1 && ($6 != 0 || $7 != "PASS") {print}' results/m1_pseudobulk_conservation.tsv || echo "PASS: All diff==0"
```

---

## 3. Statistical Modeling, Diagnostics & Anti-Fallacy Checks (M1, M2, M4)

1. **Design Matrix Diagnostics (`results/m1_model_diagnostics.tsv`, `results/m2_model_diagnostics.tsv`, `results/m4_sensitivity_models.tsv`)**:
   - Confirm `is_full_rank == TRUE`, `disease_contrast_estimable == TRUE`, and `residual_df > 0` for every model.
   - Confirm `true_biological_pairing == FALSE` for all MS and COVID-19 models (never treating `batch_pair`/`match` as within-donor pairs).
   - Confirm `sex` is **excluded** from female-only primary MS (`MS2` vs `HI2`).
   - Confirm `Sanger` (`11 COVID / 0 CTRL`) is explicitly documented as absorbed by `siteSanger`.
2. **Prohibition of `logFC / sqrt(F)` Standard Errors & Imputed DE**:
   - Inspect `R/common/edgeR_utils.R`, `R/m1_de.R`, `R/m2_composition_de.R`, and `R/m4_cross_disease.R` to confirm `edgeR::glmQLFit`/`glmQLFTest` operates strictly on raw UMI pseudobulk counts with zero `logFC / sqrt(F)` SE computation and zero integrated/imputed inputs.
3. **CLR Composition (`results/m2_composition_clr_tests.tsv`, `results/m2_composition_donor.tsv`)**:
   - Verify denominator `total_qualifying_cells` includes `Other_PBMC` ($K = 7$) and donor proportions sum to `1.0`.
4. **Cross-Disease 4-Way & Sensitivity Checks (`results/m4_*.tsv`)**:
   - Confirm `condition_enriched_candidate` never claims disease specificity and `unresolved` never claims demonstrated null.
   - Verify all 4 sensitivity analyses (`S1`–`S4`) are present and feasible (`results/m4_sensitivity_summary.tsv`), with `MS1` explicitly marked previously treated in `S2`.

```bash
grep -rn "sqrt(F)" R/ || echo "PASS: No logFC/sqrt(F) SE derivation"
column -t -s $'\t' results/m1_model_diagnostics.tsv
column -t -s $'\t' results/m4_sensitivity_summary.tsv
```

---

## 4. M3B Zero-Leakage, M3C Donor-Independence & M3D Verification

1. **M3B Query Label Isolation (`python/m3b_export_subsets.py`, `R/m3b_seurat_mapping.R`)**:
   - Inspect `python/m3b_export_subsets.py` to confirm query cell sampling is **donor-balanced unstratified random sampling** without reading `canonical_cell_type` / `author_cell_type`, and query author labels are written separately to `*_query_eval_labels.tsv`.
   - Inspect `R/m3b_seurat_mapping.R` to confirm `FindTransferAnchors`, `TransferData`, and `MapQuery` operate strictly without query author labels, merging `*_query_eval_labels.tsv` only **post-mapping**.
   - Check `results/m3b_mapping_metrics.tsv`, `results/m3b_confusion.tsv` (`raw` and `score_ge_0.50` across `matched_6pop`, `unmatched_other_pbmc`, `all_qualifying`), `results/m3b_confidence_disease_vs_ctrl.tsv` (stratified by `cohort_subset`), and `results/m3b_heldout_ref_eval.tsv`.
2. **M3C Donor-Level Independence (`R/m3c_ucell_scoring.R`, `results/m3c_*.tsv`)**:
   - Confirm `results/m3c_ucell_geneset_provenance.tsv` uses exact shared definitions matching M1 `singscore` (`Antigen_Presentation` `221` defined / `188` shared; `Cytotoxicity` `9/9`).
   - Confirm `results/m3c_ucell_donor_tests.tsv` tests donor-level aggregated medians (`n_cases = 81, n_controls = 23` for COVID; `n_cases = 11, n_controls = 11` for MS) — never cell-level p-values (`n_cells`).
3. **M3D Status (`results/m3d_metaneighbor_auroc.tsv`)**:
   - Confirm `status = completed` and diagonal matched cell-type AUROCs (`0.907–1.000`).

```bash
column -t -s $'\t' results/m3c_ucell_geneset_provenance.tsv
column -t -s $'\t' results/m3b_heldout_ref_eval.tsv
head -n 10 results/m3b_confidence_disease_vs_ctrl.tsv | column -t -s $'\t'
```

---

## 5. M6 Scientific Remediation Audits (`results/m6_*.tsv`)

1. **Correlation-Aware Pathway Sensitivity (`results/m6_camera_whole_pbmc.tsv`, `results/m6_camera_prioritized_summary.tsv`)**:
   - Verify `140` rows (`70` common-universe pathways × `2` cohorts), `66/70` (`94.3%`) directional agreement between `fgsea` and `CAMERA` in both cohorts, `0/70` surviving empirical inter-gene correlation (`camera_emp_fdr < 0.05`), and `25/70` (COVID) / `20/70` (MS) at standard `inter.gene.cor = 0.01`.
2. **MS Matched-Stratum & COVID Excluding-Sanger Sensitivities (`results/m6_ms_matched_stratum_audit.tsv`, `results/m6_additional_sensitivity_*.tsv`)**:
   - Confirm `11` exact distinct-individual `MS2`–`HI2` `batch_pair` strata nested within `exp_name`; confirm full-rank matched-stratum (`~ 0 + group + batch_pair`, `+ age_z`) and COVID excluding-Sanger (`70 vs 23`) sensitivity models preserve primary rankings (`rho >= 0.932` / `0.998`).
3. **`ARHGEF25` Donor-Level Outlier Audit (`results/m6_arhgef25_donor_profile.tsv`, `results/m6_arhgef25_influence.tsv`)**:
   - Confirm `0` UMIs in `39/41` MS donors and `100%` of counts in `2` `HI2` controls (`HH-OX-10`, `HH-OX-14`) within batch `HE-MK-003`; dropping either eliminates `ARHGEF25` at `filterByExpr`, and `limma-voom` yields `FDR = 0.445`.
4. **Covariate-Adjusted Signatures & M3B Donor CIs (`results/m6_signature_adjusted_models.tsv`, `results/m6_m3b_donor_uncertainty.tsv`, `results/m6_m3b_other_pbmc_routing.tsv`)**:
   - Verify donor OLS models matching primary designs, zero-heavy `Immune_Regulatory` median audit (`median_ucell` vs `mean_ucell`), dual-scope (`matched_6pop` + `all_qualifying`) 2,000-resample donor bootstrap 95% CIs, and open-set `Other_PBMC` absorption (`98.5%` MS, `93.7%` COVID accepted at `0.50`).

```bash
column -t -s $'\t' results/m6_sdrf_sample_audit.tsv
column -t -s $'\t' results/m6_arhgef25_influence.tsv
column -t -s $'\t' results/m6_additional_sensitivity_summary.tsv
```

---

## 6. Figure-to-Table Traceability, Visual PDF QA & Test Accounting (M5/M6)

1. Verify `figures/main/fig{1..5}_*.{pdf,svg,png}`, archived v1 figures (`figures/archive_v1/`), and hierarchical `figures/supplementary/<topic>/*.{pdf,svg,png}` (`8` suites across `7` topics) exist with **zero** flat image files directly in `figures/` or `figures/supplementary/`.
2. Confirm both `report/executive_brief.{html,pdf}` (`2–3` pages, zero internal milestone/HPC jargon) and `report/report.{html,pdf}` render cleanly without right-side clipping, duplicate captions, or table overflow; rasterize every PDF page via `pdftoppm` for visual verification.
3. Verify `COMP_IMMUNO_STRICT=1 make test` passes with **0 failures, 0 warnings, 0 skips**, noting independent test cases (`pytest` functions + `testthat` `test_that()` blocks) separately from individual assertions.
4. Confirm `logs/execution_summary.tsv` contains completed Slurm `standard`-partition records spanning `M0` through `M6`.

```bash
ls -lh figures/main/
find figures/supplementary -type f | sort
pdfinfo report/executive_brief.pdf | grep Pages
pdfinfo report/report.pdf | grep Pages
pdftoppm -png -r 150 report/executive_brief.pdf /tmp/brief_page
pdftoppm -png -r 150 report/report.pdf /tmp/report_page
COMP_IMMUNO_STRICT=1 make test
column -t -s $'\t' logs/execution_summary.tsv
```

---

## 7. V2.0 Three-Cohort Extensions, Multi-Method Synthesis & Release Verification (`V2-M0`–`V2-M8`)

1. **V1 Preservation & Git Discipline**: Confirm V1 artifacts (`results/m0..m6_*.tsv`, `PROTOCOL.md`, `figures/main/`, `figures/supplementary/`, `report/executive_brief.*`, `report/report.*`, `logs/execution_summary.tsv`) remain bit-identical to `v1.0-release`, with `V2_PROTOCOL.md` and `V2-M0..V2-M8` tracked cleanly under `research/immunogenomics-v2`.
2. **`GSE137143` Human Sorted Bulk MS Audit (`results/v2_m1_*.tsv`)**:
   - Confirm strictly human scope (`144` unique donors across `CD4_T` `63v18`, `CD8_T` `62v20`, `CD14_Mono` `64v20`), exclusion of `9` marker-discordant/contaminated GSMs and `8` missing-NCBI samples (`results/v2_m1_gse137143_eligibility_qc.tsv`), pipeline concordance (`edgeR` vs `limma-voom` $\rho = 0.94\text{--}0.96$; `NCBI` vs `RSEM` $\rho = 0.81\text{--}0.85$), and `Kim et al. 2021` neddylation/`NAE1` comparison (`results/v2_m1_gse137143_kim2021_comparison.tsv`).
3. **Fine MS Subclusters (`results/v2_m2_*.tsv`)**:
   - Verify `K=24` clusters, `19` DE-eligible (`>=30` median cells/donor and `>=5` donors/group), whole-PBMC and within-parent-lineage CLR composition (`0/24` `FDR < 0.05`), and donor-level `UCell` (`0` shifts `FDR < 0.05`).
4. **Control-Pool `CellANOVA` (`results/v2_m3_*.tsv`)**:
   - Verify Sanger (`11 COVID / 0 CTRL`) is excluded from primary `CellANOVA` control pools (`results/v2_m3_cellanova_batch_audit.tsv`), `Harmony` gene-level recovery is explicitly `NA`, continuous expression concordance vs raw pseudobulks is evaluated alongside IFN amplitude attenuation (`results/v2_m3_cellanova_eval_expression_signatures.tsv`), and `GSE137143` was never used for tuning (`used_for_tuning = FALSE` in `results/v2_m3_cellanova_ms_gse137143_corroboration.tsv`).
5. **Donor `GSVA` (`2.0.0`) & Regulatory Inference (`results/v2_m4_*.tsv`, `results/v2_m5_*.tsv`)**:
   - Verify `71` pathways (`minSize=10, maxSize=500`, Gaussian kernel), raw-count inputs only, and explicit prior-knowledge footprint caveats on `PROGENy` (`top 500`) and `CollecTRI` (`1,186` TFs).
6. **Cross-Modality Replication, 5-Tier Synthesis & Presentation (`results/v2_m6_*.tsv`, `figures/v2_*`, `report/v2_*`)**:
   - Verify zero `COVID_Specific` or `MS_Specific` labels (`results/v2_m6_five_tier_evidence_synthesis.tsv`), `ARHGEF25` non-replication across `GSE144744` + `GSE137143` (`results/v2_m6_arhgef25_replication_check.tsv`), `figures/v2_main/fig{1..7}_*.{pdf,svg,png}` (`7.40 in` / `188 mm`), hierarchical `figures/v2_supplementary/<topic>/` (`7` topic folders, zero flat files), `2–4` page `report/v2_executive_brief.pdf`, clean scientific prose in `report/v2_{executive_brief,report}.{qmd,pdf,html}`, and `standard`-partition runs across `V2-M0`..`V2-M7` in `logs/v2_execution_summary.tsv`.

```bash
ls -lh figures/v2_main/
find figures/v2_supplementary -type f | sort
pdfinfo report/v2_executive_brief.pdf | grep Pages
pdfinfo report/v2_report.pdf | grep Pages
COMP_IMMUNO_STRICT=1 make test
COMP_IMMUNO_STRICT=1 make v2_test
column -t -s $'\t' logs/v2_execution_summary.tsv
```

---

## 8. V2.1 Bounded Remediation Audit (`V2.1-M1`–`V2.1-M4`)

1. **Git Chronology & Baseline Protection**:
   - `v1.0-release` (`a2b4f3182d58f6cddba71ae96c135de4da42e57e`, `2026-12-02 15:34:43 -0500`) is the frozen V1 baseline and ancestor of `research/immunogenomics-v2`.
   - `main` / `origin/main` (`8a068679fdcfd44d6210b7605d8db744a25d74c5`, `2026-12-02 16:19:36 -0500`, `"Editorial: Refine brief and report prose to focus on methodology without coding jargon"`) modifies **only** 8 V1 editorial/log files (`README.md`, `logs/execution_summary.tsv`, `report/executive_brief.*`, `report/report.*`) with zero V2 files or analytical changes; `main` remains untouched.
   - `research/immunogenomics-v2` advances chronologically from V2.0 (`476296a01db0b3048e2271b606361984011a235b`) through V2.1 remediation commits.
2. **Reconciled Unique Donor Accounting (`results/v2_donor_accounting_reconciled.tsv`)**:
   - Confirm `primary_unique_donors + secondary_only_unique_donors + purely_excluded_unique_donors == total_unique_donors_audited`: `104 + 0 + 26 = 130` (`E-MTAB-10026`, `143` samples, `10` repeat draws), `22 + 19 + 21 = 62` (`GSE144744`, `71` samples, `204` lanes, `9` repeat draws), `89 + 0 + 55 = 144` (`GSE137143`, `427` libraries, `247` eligible profiles across `76`/`6`/`7` donors contributing `3`/`2`/`1` compartments) = `215` primary / `336` total unique donors audited.
3. **Cross-Modality Replication & Two-Dimensional Synthesis (`results/v2_m6_*.tsv`)**:
   - Confirm `results/v2_m6_exploratory_candidate_highlights.tsv` matches `intermediates/v2/m6/v2_m6_candidate_replication_detail.tsv` (`BRD4` primary CD4/CD8; `TNFRSF9`, `RNF26`, `FBXO7` secondary CD8; `DAG1` secondary Mono; `ARHGEF25` nonsignificant in tested `CD4` `FDR = 0.739` and `CD8` `FDR = 0.977` vs `filterByExpr`-excluded/untested `CD14`).
   - Confirm `results/v2_m6_five_tier_evidence_synthesis.tsv` includes non-empty `within_cohort_support` and `cross_cohort_corroboration` columns across all 12 rows (`F01`–`F12`), keeping robust within-cohort `GSE137143` DE and `CD14+` GSVA separate from `Tier_4_Preliminary` and `Tier_3_Method_Dependent` neddylation.
4. **CellANOVA Equivalence & Scale-Matched IFN (`results/v2_m3_cellanova_equivalence_check.tsv`, `results/v2_m3_cellanova_scale_matched_ifn.tsv`)**:
   - Confirm Slurm job `V2.1-M2` (`v2_m3_verify_equivalence.sbatch`) completed with `EXIT 0` in `logs/v2_execution_summary.tsv` and `equivalence_verdict = PASS_EQUIVALENT` (`main_effect_pearson >= 0.9999999`, `denoised_pearson >= 0.9999999`, subspace `max_sin_theta <= 1.99e-4`).
   - Confirm scale-matched IFN evaluation distinguishes `lognorm` vs `scale` (`~1.6x`) from standardized `denoised` attenuation (`~2.2x`; `75.0%–86.5%` gene direction concordance) and documents transductive held-out donor participation.
5. **Reference Mapping Reconciliation & V2.1 Release Checksums**:
   - Confirm `results/m3b_mapping_metrics.tsv`, `results/m6_m3b_donor_uncertainty.tsv`, and `results/m6_m3b_other_pbmc_routing.tsv` reconcile `93.5%–94.7%` matched vs `91.4%`/`86.1%` all-qualifying (`98.5%` MS / `93.7%` COVID `Other_PBMC` open-set routing).
   - Verify V1, V2.0, and V2.1 release checksums:

```bash
git rev-parse main origin/main v1.0-release HEAD
git show --stat 8a068679fdcfd44d6210b7605d8db744a25d74c5
(cd /dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/releases/v1.0-collaborator-release && sha256sum -c SHA256SUMS.txt)
(cd /dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/releases/v2.0-collaborator-release && sha256sum -c SHA256SUMS.txt)
(cd /dartfs-hpc/scratch/f008hzc/comparative-immunogenomics/releases/v2.1-collaborator-release && sha256sum -c SHA256SUMS.txt)
```
