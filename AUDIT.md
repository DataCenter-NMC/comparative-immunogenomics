# Independent Scientific Audit Instructions (`AUDIT.md`)

This document provides step-by-step, reproducible verification commands for an independent reviewer to audit **M0 through M5**, including the **M3B (Seurat v5 Reference Mapping)**, **M3C (`UCell` Cellular Scoring)**, and **M3D (`MetaNeighbor`)** deliverables against `PROTOCOL.md` and `ORIGINAL_REQUEST.md` (R1–R10).

All audit commands below are lightweight and safe to run on the login node (`polaris8`) using tracked `results/*.tsv`, Git history, source scripts, and `make test`.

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
2. **Count & Feature Integrity (`results/m0_count_integrity.tsv`, `results/m1_pseudobulk_conservation.tsv`)**:
   - Confirm `COVID19_EMTAB10026` filtered strictly to `24,737` `Gene Expression` RNA features and excluded all `192` `Antibody Capture` ADT features (`status = PASS`).
   - Confirm nonnegative integer UMI counts (`max_frac = 0.0`, `neg = 0`, `nonfinite = 0`) in both datasets.
   - Confirm technical lane aggregation in `GSE144744` (`204` `sample_10X` rows -> `71` biological samples) and `diff = 0` exact pseudobulk sum conservation across all `104` COVID-19 and `22` primary MS donors.
3. **Cohort Definitions (`results/m0_cohort_summary.tsv`)**:
   - COVID-19: `81` acute symptomatic `COVID` vs `23` unstimulated `CTRL`, strictly 1 sample/donor.
   - Primary MS: `11` treatment-naive female `MS2` vs `11` female `HI2`.
   - Secondary MS: `MS1` (`n = 9`) explicitly labeled `Previously treated RRMS` (never treatment-naive).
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

## 5. Figure-to-Table Traceability, Report Rendering & Slurm Logs (M5)

1. Verify `figures/main/fig{1..5}_*.{pdf,svg,png}` and hierarchical `figures/supplementary/<topic>/*.{pdf,svg,png}` exist with **zero** flat image files directly in `figures/` or `figures/supplementary/`.
2. Trace each figure panel in `R/m5_figures.R` back to its source `results/*.tsv` and viz intermediate tables.
3. Confirm `report/report.html` and `report/report.pdf` render cleanly from `report/report.qmd` and document all caveats without overclaiming.
4. Confirm `logs/execution_summary.tsv` contains completed Slurm `standard`-partition records spanning `M0` through `M5`.

```bash
ls -lh figures/main/
find figures/supplementary -type f | sort
ls -lh report/report.html report/report.pdf
column -t -s $'\t' logs/execution_summary.tsv
```
