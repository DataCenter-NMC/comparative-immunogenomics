"""Permanent V2.1 remediation regression invariants.

Covers the 5 required V2.1 regression checks (SPEC.md Section 7):
1. Nonoverlapping unique donor accounting & reconciliation against raw metadata/audit tables.
2. Figure 3a correlation scope consistency (both primary 11v11 and secondary 20v21).
3. Exploratory candidate replication counts & ARHGEF25 compartment qualification.
4. CellANOVA implementation equivalence & scale-matched IFN evaluation.
5. Numerical agreement between rendered HTML/PDF reports, figures, and tables
   (+ updated five-tier synthesis & reference mapping reconciliation).
"""

import csv
import html
import math
import os
import re
import subprocess
from collections import Counter
from pathlib import Path

from conftest import (
    REPO_ROOT,
    assert_required_columns,
    is_na_str,
    parse_bool_str,
    parse_float_or_none,
    read_tsv,
    require_repo_file,
)


def _resolve_scratch_root() -> Path:
    env_scratch = os.environ.get("SCRATCH_ROOT", "").strip()
    if env_scratch:
        return Path(env_scratch).resolve()
    user = os.environ.get("USER", "")
    cand = Path(f"/dartfs-hpc/scratch/{user}/comparative-immunogenomics")
    if cand.exists():
        return cand
    return REPO_ROOT / "work"


def _locate_optional_data_file(repo_rel: str, scratch_rel: str):
    p_repo = REPO_ROOT / repo_rel
    if p_repo.exists():
        return p_repo
    p_scratch = _resolve_scratch_root() / scratch_rel
    if p_scratch.exists():
        return p_scratch
    return None


def _norm_gse137143_ct(raw_ct: str) -> str:
    low = raw_ct.strip().lower()
    if "cd4" in low:
        return "CD4_T"
    if "cd8" in low:
        return "CD8_T"
    if "cd14" in low:
        return "CD14_Mono"
    return raw_ct.strip()


def _extract_html_text(path: Path) -> str:
    raw = path.read_text(encoding="utf-8")
    no_scripts = re.sub(
        r"<script\b[^>]*>.*?</script>|<style\b[^>]*>.*?</style>",
        " ",
        raw,
        flags=re.DOTALL | re.IGNORECASE,
    )
    no_tags = re.sub(r"<[^>]+>", " ", no_scripts)
    return re.sub(r"\s+", " ", html.unescape(no_tags)).strip()


def _extract_pdf_text(path: Path) -> str:
    res = subprocess.run(
        ["pdftotext", str(path), "-"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    assert res.returncode == 0, "pdftotext failed on {}: {}".format(path, res.stderr)
    return res.stdout


# ------------------------------------------------------------------------------
# 1. Nonoverlapping Unique Donor Accounting
# ------------------------------------------------------------------------------
def test_v2_1_nonoverlapping_unique_donor_accounting():
    da_p = require_repo_file("results/v2_donor_accounting_reconciled.tsv", "V2-M6")
    da_cols, da_rows = read_tsv(da_p)
    assert_required_columns(
        da_cols,
        [
            "dataset",
            "cohort_label",
            "total_unique_donors_audited",
            "primary_unique_donors",
            "secondary_only_unique_donors",
            "purely_excluded_unique_donors",
            "repeat_biological_samples",
            "total_biological_samples",
            "technical_libraries_or_lanes",
            "compartment_profiles_eligible",
            "multi_compartment_donors_3_2_1",
            "cross_study_independence_note",
        ],
        da_p.name,
    )
    assert len(da_rows) == 3, "Expected 3 cohort rows in v2_donor_accounting_reconciled.tsv"

    by_ds = {r["dataset"].strip(): r for r in da_rows}
    expected_rows = {
        "COVID19_EMTAB10026": (130, 104, 0, 26, 10, 143, 143),
        "MS_GSE144744": (62, 22, 19, 21, 9, 71, 204),
        "MS_GSE137143": (144, 89, 0, 55, 0, 427, 427),
    }
    assert set(by_ds.keys()) == set(expected_rows.keys())

    tot_audited = 0
    tot_primary = 0
    tot_sec_only = 0
    tot_excluded = 0
    for ds, exp in expected_rows.items():
        r = by_ds[ds]
        vals = (
            int(r["total_unique_donors_audited"]),
            int(r["primary_unique_donors"]),
            int(r["secondary_only_unique_donors"]),
            int(r["purely_excluded_unique_donors"]),
            int(r["repeat_biological_samples"]),
            int(r["total_biological_samples"]),
            int(r["technical_libraries_or_lanes"]),
        )
        assert vals == exp, "Donor accounting mismatch for {}: got {}, expected {}".format(
            ds, vals, exp
        )
        assert vals[1] + vals[2] + vals[3] == vals[0], (
            "{}: non-overlapping sum {}+{}+{} != {}".format(
                ds, vals[1], vals[2], vals[3], vals[0]
            )
        )
        assert r["cross_study_independence_note"].strip() != ""
        tot_audited += vals[0]
        tot_primary += vals[1]
        tot_sec_only += vals[2]
        tot_excluded += vals[3]

    assert tot_audited == 336
    assert tot_primary == 215
    assert tot_sec_only == 19
    assert tot_excluded == 102
    assert tot_primary + tot_sec_only + tot_excluded == tot_audited

    # GSE137143 compartment profile accounting from repo sample audit
    bulk_row = by_ds["MS_GSE137143"]
    assert int(bulk_row["compartment_profiles_eligible"]) == 247
    assert "3:76" in bulk_row["multi_compartment_donors_3_2_1"]
    assert "2:6" in bulk_row["multi_compartment_donors_3_2_1"]
    assert "1:7" in bulk_row["multi_compartment_donors_3_2_1"]

    sa_p = require_repo_file("results/v2_m1_gse137143_sample_audit.tsv", "V2-M1")
    _, sa_rows = read_tsv(sa_p)
    assert len(sa_rows) == 427
    all_bulk_donors = {r["donor_id"].strip() for r in sa_rows}
    assert len(all_bulk_donors) == 144

    elig_rows = [r for r in sa_rows if parse_bool_str(r["included_primary_rrms_vs_hc"])]
    assert len(elig_rows) == 247
    prim_bulk_donors = {r["donor_id"].strip() for r in elig_rows}
    assert len(prim_bulk_donors) == 89
    assert len(all_bulk_donors - prim_bulk_donors) == 55

    donor_comp_counts = Counter()
    pair_seen = set()
    for r in elig_rows:
        d = r["donor_id"].strip()
        ct = _norm_gse137143_ct(r["cell_type"])
        pair_seen.add((d, ct))
    assert len(pair_seen) == 247, "Repeat biological sample detected in eligible bulk profiles"
    for d, _ in pair_seen:
        donor_comp_counts[d] += 1
    mult_hist = Counter(donor_comp_counts.values())
    assert mult_hist[3] == 76 and mult_hist[2] == 6 and mult_hist[1] == 7
    assert 3 * 76 + 2 * 6 + 7 == 247

    # Reconcile against raw scratch/repo M0 metadata when present
    cov_pq = _locate_optional_data_file(
        "m0/covid_cell_metadata.parquet",
        "intermediates/m0/covid_cell_metadata.parquet",
    )
    ms_donor_tsv = _locate_optional_data_file(
        "m0/ms_donor_metadata.tsv",
        "intermediates/m0/ms_donor_metadata.tsv",
    )
    ms_cell_pq = _locate_optional_data_file(
        "m0/ms_cell_metadata.parquet",
        "intermediates/m0/ms_cell_metadata.parquet",
    )
    strict = os.environ.get("COMP_IMMUNO_STRICT", "0") == "1"
    if strict and _resolve_scratch_root().exists():
        assert cov_pq is not None, "Missing covid_cell_metadata.parquet in strict mode"
        assert ms_donor_tsv is not None, "Missing ms_donor_metadata.tsv in strict mode"

    cov_ids = set()
    if cov_pq is not None:
        import pandas as pd

        cov_df = pd.read_parquet(
            cov_pq,
            columns=["donor_id", "sample_id", "selected_primary_sample"],
        )
        cov_ids = set(cov_df["donor_id"].astype(str).unique())
        assert len(cov_ids) == 130
        assert cov_df["sample_id"].nunique() == 143
        prim_mask = cov_df["selected_primary_sample"].astype(bool)
        cov_prim = set(cov_df.loc[prim_mask, "donor_id"].astype(str).unique())
        cov_excl = set(cov_df.loc[~prim_mask, "donor_id"].astype(str).unique())
        assert len(cov_prim) == 104
        assert len(cov_excl - cov_prim) == 26
        cov_rep = cov_df.loc[
            (~prim_mask) & (cov_df["donor_id"].astype(str).isin(cov_prim)),
            "sample_id",
        ].nunique()
        assert int(cov_rep) == 10

    ms_ids = set()
    if ms_donor_tsv is not None:
        _, ms_d_rows = read_tsv(ms_donor_tsv)
        ms_ids = {r["donor"].strip() for r in ms_d_rows}
        assert len(ms_ids) == 62
        assert len({r["sample"].strip() for r in ms_d_rows}) == 71
        ms_prim = {r["donor"].strip() for r in ms_d_rows if r["group"].strip() in ("MS2", "HI2")}
        ms_sec = {r["donor"].strip() for r in ms_d_rows if r["group"].strip() in ("MS1", "HI1")}
        ms_sec_only = ms_sec - ms_prim
        ms_excl_arm = {
            r["donor"].strip()
            for r in ms_d_rows
            if r["group"].strip() not in ("MS2", "HI2", "MS1", "HI1")
        }
        ms_pure_excl = ms_excl_arm - (ms_prim | ms_sec_only)
        assert (len(ms_prim), len(ms_sec_only), len(ms_pure_excl)) == (22, 19, 21)
        rep_donors = ms_excl_arm & (ms_prim | ms_sec_only)
        ms_rep_samples = {
            r["sample"].strip()
            for r in ms_d_rows
            if r["group"].strip() == "MS1_nat" and r["donor"].strip() in rep_donors
        }
        assert len(ms_rep_samples) == 9

    if ms_cell_pq is not None:
        import pandas as pd

        ms_c_df = pd.read_parquet(ms_cell_pq, columns=["donor", "sample", "sample_10X"])
        assert ms_c_df["donor"].nunique() == 62
        assert ms_c_df["sample"].nunique() == 71
        assert ms_c_df["sample_10X"].nunique() == 204

    if cov_ids and ms_ids:
        assert len(cov_ids & ms_ids) == 0
        assert len(cov_ids & all_bulk_donors) == 0
        assert len(ms_ids & all_bulk_donors) == 0


# ------------------------------------------------------------------------------
# 2. Figure 3a Correlation Scope Consistency
# ------------------------------------------------------------------------------
def test_v2_1_figure3a_correlation_scope_consistency():
    fig_script = require_repo_file("R/v2_m7_figures.R", "V2-M7")
    txt = fig_script.read_text(encoding="utf-8")

    # Extract build_fig3 function body
    m = re.search(r"build_fig3\s*<-\s*function\s*\(\)\s*\{(.*?)\n\}\n", txt, flags=re.DOTALL)
    assert m is not None, "Could not locate build_fig3() in R/v2_m7_figures.R"
    fig3_body = m.group(1)

    assert "m2_celltype_de_ms_primary.tsv" in fig3_body, (
        "Figure 3a must include primary 11v11 DE table m2_celltype_de_ms_primary.tsv"
    )
    assert "gse144744_broad_secondary_de.tsv" in fig3_body, (
        "Figure 3a must include secondary 20v21 DE table gse144744_broad_secondary_de.tsv"
    )
    assert "primary_MS2_vs_HI2" in fig3_body
    assert "secondary_MS1_MS2_vs_HI1_HI2" in fig3_body
    assert "11 vs 11" in fig3_body and "20 vs 21" in fig3_body
    assert "n_common_eligible_genes" in fig3_body and "rho = %.3f" in fig3_body
    assert "facet_grid(scope ~ comp)" in fig3_body

    # Verify matching primary & secondary gene universes and correlations in v2_m6_ms_cross_modality_gene_replication.tsv
    gr_p = require_repo_file("results/v2_m6_ms_cross_modality_gene_replication.tsv", "V2-M6")
    _, gr_rows = read_tsv(gr_p)

    expected_univ_rho = {
        ("primary_MS2_vs_HI2", "CD4_T_vs_CD4_T"): (11338, 0.025981),
        ("primary_MS2_vs_HI2", "CD8_T_vs_CD8_T"): (10389, -0.024613),
        ("primary_MS2_vs_HI2", "Classical_Mono_vs_CD14_Mono"): (10670, 0.018018),
        ("secondary_MS1_MS2_vs_HI1_HI2", "CD4_T_vs_CD4_T"): (10063, 0.099160),
        ("secondary_MS1_MS2_vs_HI1_HI2", "CD8_T_vs_CD8_T"): (9237, 0.135729),
        ("secondary_MS1_MS2_vs_HI1_HI2", "Classical_Mono_vs_CD14_Mono"): (9261, 0.153063),
    }
    seen_pairs = set()
    for r in gr_rows:
        key = (r["gse144744_scope"].strip(), r["matched_cell_type"].strip())
        if key in expected_univ_rho:
            exp_n, exp_rho = expected_univ_rho[key]
            assert int(r["n_common_eligible_genes"]) == exp_n
            assert abs(float(r["spearman_logfc_all"]) - exp_rho) < 1e-4
            seen_pairs.add(key)
    assert seen_pairs == set(expected_univ_rho.keys())

    # If secondary DE intermediate exists on scratch, verify common gene universes directly
    sec_de_p = _locate_optional_data_file(
        "intermediates/v2/m6/gse144744_broad_secondary_de.tsv",
        "intermediates/v2/m6/gse144744_broad_secondary_de.tsv",
    )
    if sec_de_p is not None:
        _, sec_rows = read_tsv(sec_de_p)
        sec_genes = {}
        for r in sec_rows:
            sec_genes.setdefault(r["cell_type"].strip(), set()).add(r["gene_symbol"].strip())
        for sc_ct, bulk_fn, mkey in (
            ("CD4_T", "results/v2_m1_gse137143_de_cd4.tsv", "CD4_T_vs_CD4_T"),
            ("CD8_T", "results/v2_m1_gse137143_de_cd8.tsv", "CD8_T_vs_CD8_T"),
            ("Classical_Mono", "results/v2_m1_gse137143_de_cd14.tsv", "Classical_Mono_vs_CD14_Mono"),
        ):
            _, bulk_rows = read_tsv(require_repo_file(bulk_fn, "V2-M1"))
            bulk_genes = {r["gene_symbol"].strip() for r in bulk_rows}
            exp_n, _ = expected_univ_rho[("secondary_MS1_MS2_vs_HI1_HI2", mkey)]
            assert len(sec_genes[sc_ct] & bulk_genes) == exp_n


# ------------------------------------------------------------------------------
# 3. Exploratory Candidate Replication Counts
# ------------------------------------------------------------------------------
def test_v2_1_exploratory_candidate_replication_counts():
    hl_p = require_repo_file("results/v2_m6_exploratory_candidate_highlights.tsv", "V2-M6")
    hl_cols, hl_rows = read_tsv(hl_p)
    assert_required_columns(
        hl_cols,
        [
            "gene_symbol",
            "matched_cell_type",
            "gse144744_scope",
            "candidate_definition_cohort",
            "target_cohort",
            "replication_tier",
            "n_candidates_tested",
            "disc_logFC",
            "disc_PValue",
            "disc_FDR",
            "targ_logFC",
            "targ_PValue",
            "targ_cohort_BH_FDR",
            "same_direction",
            "multiplicity_and_independence_note",
        ],
        hl_p.name,
    )

    hl_idx = {
        (r["gene_symbol"].strip(), r["matched_cell_type"].strip(), r["gse144744_scope"].strip()): r
        for r in hl_rows
    }

    expected_exploratory = {
        ("BRD4", "CD4_T_vs_CD4_T", "primary_MS2_vs_HI2"): 0.0235497388214425,
        ("BRD4", "CD8_T_vs_CD8_T", "primary_MS2_vs_HI2"): 0.0240072664887313,
        ("TNFRSF9", "CD8_T_vs_CD8_T", "secondary_MS1_MS2_vs_HI1_HI2"): 0.00950929736451018,
        ("RNF26", "CD8_T_vs_CD8_T", "secondary_MS1_MS2_vs_HI1_HI2"): 0.00950929736451018,
        ("FBXO7", "CD8_T_vs_CD8_T", "secondary_MS1_MS2_vs_HI1_HI2"): 0.038624722814104,
        ("DAG1", "Classical_Mono_vs_CD14_Mono", "secondary_MS1_MS2_vs_HI1_HI2"): 0.0118744490941651,
    }
    for key, exp_bh in expected_exploratory.items():
        assert key in hl_idx, "Missing exploratory candidate highlight {}".format(key)
        r = hl_idx[key]
        assert r["replication_tier"].strip() == "exploratory_top50_p05"
        assert r["candidate_definition_cohort"].strip() == "GSE144744"
        assert r["target_cohort"].strip() == "GSE137143"
        n_cand = int(r["n_candidates_tested"])
        assert 1 <= n_cand <= 50, "{} n_candidates_tested={} > 50".format(key, n_cand)
        assert n_cand == 50
        assert parse_bool_str(r["same_direction"])
        assert float(r["disc_logFC"]) > 0 and float(r["targ_logFC"]) > 0
        bh = float(r["targ_cohort_BH_FDR"])
        assert abs(bh - exp_bh) < 1e-8 and bh < 0.05

    # ARHGEF25 compartment qualification: CD4 & CD8 tested nonsignificant vs CD14 filtered
    arh_cd4 = hl_idx[("ARHGEF25", "CD4_T_vs_CD4_T", "primary_MS2_vs_HI2")]
    arh_cd8 = hl_idx[("ARHGEF25", "CD8_T_vs_CD8_T", "primary_MS2_vs_HI2")]
    arh_cd14 = hl_idx[("ARHGEF25", "Classical_Mono_vs_CD14_Mono", "primary_MS2_vs_HI2")]
    assert arh_cd4["replication_tier"].strip() == "primary_fdr05" and int(arh_cd4["n_candidates_tested"]) == 2
    assert arh_cd8["replication_tier"].strip() == "primary_fdr05" and int(arh_cd8["n_candidates_tested"]) == 2
    assert float(arh_cd4["targ_cohort_BH_FDR"]) > 0.05
    assert float(arh_cd8["targ_cohort_BH_FDR"]) > 0.05
    assert arh_cd14["replication_tier"].strip() == "not_tested_filterByExpr"
    assert int(arh_cd14["n_candidates_tested"]) == 0
    assert is_na_str(arh_cd14["targ_logFC"]) and is_na_str(arh_cd14["targ_PValue"]) and is_na_str(arh_cd14["targ_cohort_BH_FDR"])

    # Cross-check against results/v2_m6_ms_cross_modality_gene_replication.tsv
    gr_p = require_repo_file("results/v2_m6_ms_cross_modality_gene_replication.tsv", "V2-M6")
    _, gr_rows = read_tsv(gr_p)
    gr_idx = {
        (
            r["matched_cell_type"].strip(),
            r["gse144744_scope"].strip(),
            r["replication_tier"].strip(),
            r["candidate_definition_cohort"].strip(),
        ): r
        for r in gr_rows
    }
    for key in expected_exploratory:
        gene, mct, scope = key
        gr_r = gr_idx[(mct, scope, "exploratory_top50_p05", "GSE144744")]
        assert int(gr_r["n_candidates_tested"]) == int(hl_idx[key]["n_candidates_tested"])
        assert gene in gr_r["replicated_genes_list"].split(";")

    # Cross-check against results/v2_m6_arhgef25_replication_check.tsv
    ar_p = require_repo_file("results/v2_m6_arhgef25_replication_check.tsv", "V2-M6")
    _, ar_rows = read_tsv(ar_p)
    ar_137 = {r["cell_type_or_compartment"].strip(): r for r in ar_rows if r["dataset"].strip() == "MS_GSE137143"}
    assert parse_bool_str(ar_137["CD4_T"]["passed_filterByExpr"])
    assert abs(float(ar_137["CD4_T"]["FDR"]) - 0.738569601540478) < 1e-6
    assert parse_bool_str(ar_137["CD8_T"]["passed_filterByExpr"])
    assert abs(float(ar_137["CD8_T"]["FDR"]) - 0.976619677969316) < 1e-6
    assert not parse_bool_str(ar_137["CD14_Mono"]["passed_filterByExpr"])
    assert is_na_str(ar_137["CD14_Mono"]["FDR"])

    # Cross-check exact numbers against intermediates/v2/m6/v2_m6_candidate_replication_detail.tsv
    detail_p = _locate_optional_data_file(
        "intermediates/v2/m6/v2_m6_candidate_replication_detail.tsv",
        "intermediates/v2/m6/v2_m6_candidate_replication_detail.tsv",
    )
    if os.environ.get("COMP_IMMUNO_STRICT", "0") == "1" and _resolve_scratch_root().exists():
        assert detail_p is not None, "Missing v2_m6_candidate_replication_detail.tsv in strict mode"
    if detail_p is not None:
        _, det_rows = read_tsv(detail_p)
        grp_counts = Counter(
            (
                r["matched_cell_type"].strip(),
                r["gse144744_scope"].strip(),
                r["replication_tier"].strip(),
                r["candidate_definition_cohort"].strip(),
            )
            for r in det_rows
        )
        det_idx = {
            (
                r["gene_symbol"].strip(),
                r["matched_cell_type"].strip(),
                r["gse144744_scope"].strip(),
                r["replication_tier"].strip(),
                r["candidate_definition_cohort"].strip(),
            ): r
            for r in det_rows
        }
        for key in list(expected_exploratory.keys()) + [
            ("ARHGEF25", "CD4_T_vs_CD4_T", "primary_MS2_vs_HI2"),
            ("ARHGEF25", "CD8_T_vs_CD8_T", "primary_MS2_vs_HI2"),
        ]:
            gene, mct, scope = key
            hl_r = hl_idx[key]
            tier = hl_r["replication_tier"].strip()
            dc = hl_r["candidate_definition_cohort"].strip()
            det_r = det_idx[(gene, mct, scope, tier, dc)]
            assert int(hl_r["n_candidates_tested"]) == grp_counts[(mct, scope, tier, dc)]
            for col in ("disc_logFC", "disc_PValue", "disc_FDR", "targ_logFC", "targ_PValue", "targ_cohort_BH_FDR"):
                assert abs(float(hl_r[col]) - float(det_r[col])) < 1e-10
            assert parse_bool_str(hl_r["same_direction"]) == parse_bool_str(det_r["same_direction"])


# ------------------------------------------------------------------------------
# 4. CellANOVA Implementation Equivalence & Scale-Matched IFN
# ------------------------------------------------------------------------------
def test_v2_1_cellanova_equivalence_and_scale_matched_ifn():
    eq_p = require_repo_file("results/v2_m3_cellanova_equivalence_check.tsv", "V2-M3")
    eq_cols, eq_rows = read_tsv(eq_p)
    assert_required_columns(
        eq_cols,
        [
            "dataset",
            "subset_name",
            "n_cells",
            "n_genes",
            "dim_me",
            "cmat_max_sin_theta",
            "cmat_proj_rel_frob_err",
            "main_effect_pearson",
            "main_effect_rmse",
            "v_be_max_sin_theta",
            "corrected_pearson",
            "w_te_max_sin_theta",
            "trt_effect_pearson",
            "denoised_pearson",
            "denoised_rmse",
            "donor_ols_logfc_spearman",
            "equivalence_verdict",
        ],
        eq_p.name,
    )
    by_ds = {r["dataset"].strip(): r for r in eq_rows}
    assert set(by_ds.keys()) == {"E-MTAB-10026", "GSE144744"}
    assert by_ds["E-MTAB-10026"]["subset_name"].strip() == "covid_feasibility"
    assert by_ds["GSE144744"]["subset_name"].strip() == "ms_feasibility"

    for ds, r in by_ds.items():
        assert r["equivalence_verdict"].strip() == "PASS_EQUIVALENT", (
            "CellANOVA equivalence failed for {}: {}".format(ds, r["equivalence_verdict"])
        )
        assert int(r["n_cells"]) == 15000
        assert int(r["n_genes"]) > 1000
        assert int(r["dim_me"]) > 0
        for pcol in (
            "main_effect_pearson",
            "corrected_pearson",
            "trt_effect_pearson",
            "denoised_pearson",
            "donor_ols_logfc_spearman",
        ):
            val = float(r[pcol])
            assert math.isfinite(val) and val >= 0.999, "{}: {}={} < 0.999".format(ds, pcol, val)
        for scol in ("cmat_max_sin_theta", "v_be_max_sin_theta", "w_te_max_sin_theta"):
            val = float(r[scol])
            assert math.isfinite(val) and 0.0 <= val < 1e-3, "{}: {}={} >= 1e-3".format(ds, scol, val)
        for ecol in ("cmat_proj_rel_frob_err", "main_effect_rmse", "denoised_rmse"):
            val = float(r[ecol])
            assert math.isfinite(val) and 0.0 <= val < 1e-3, "{}: {}={} >= 1e-3".format(ds, ecol, val)

    # Scale-matched IFN evaluation
    ifn_p = require_repo_file("results/v2_m3_cellanova_scale_matched_ifn.tsv", "V2-M3")
    ifn_cols, ifn_rows = read_tsv(ifn_p)
    assert_required_columns(
        ifn_cols,
        [
            "dataset",
            "run_scope",
            "cell_type",
            "signature_name",
            "n_genes",
            "method",
            "expr_space",
            "donor_pooled_sd",
            "raw_ols_beta",
            "std_ols_beta",
            "ols_pval",
            "ols_fdr",
            "gene_dir_concordance_vs_uncorr",
            "gene_beta_spearman_vs_uncorr",
        ],
        ifn_p.name,
    )
    assert len(ifn_rows) >= 30
    spaces_seen = {(r["method"].strip(), r["expr_space"].strip()) for r in ifn_rows}
    assert {
        ("uncorrected", "lognorm"),
        ("uncorrected", "scale"),
        ("cellanova", "denoised"),
    }.issubset(spaces_seen)

    datasets_seen = {(r["dataset"].strip(), r["run_scope"].strip()) for r in ifn_rows}
    assert ("E-MTAB-10026", "restricted_cambridge_ncl") in datasets_seen
    assert ("GSE144744", "primary_MS2_vs_HI2") in datasets_seen

    for idx, r in enumerate(ifn_rows):
        sd = float(r["donor_pooled_sd"])
        raw_b = float(r["raw_ols_beta"])
        std_b = float(r["std_ols_beta"])
        pval = float(r["ols_pval"])
        fdr = float(r["ols_fdr"])
        gdir = float(r["gene_dir_concordance_vs_uncorr"])
        gspr = float(r["gene_beta_spearman_vs_uncorr"])
        for val in (sd, raw_b, std_b, pval, fdr, gdir, gspr):
            assert math.isfinite(val), "Non-finite value in scale_matched_ifn row {}".format(idx)
        assert sd > 0.0
        assert 0.0 <= pval <= 1.0 and 0.0 <= fdr <= 1.0
        assert 0.0 <= gdir <= 1.0 and -1.0 <= gspr <= 1.0

    # Verify E-MTAB-10026 Whole_PBMC IFN_alpha scale-matched standardized betas & concordance
    cov_ifn = {
        (r["method"].strip(), r["expr_space"].strip()): r
        for r in ifn_rows
        if r["dataset"].strip() == "E-MTAB-10026"
        and r["run_scope"].strip() == "restricted_cambridge_ncl"
        and r["cell_type"].strip() == "Whole_PBMC"
        and r["signature_name"].strip() == "IFN_alpha"
    }
    assert len(cov_ifn) == 3
    assert abs(float(cov_ifn[("uncorrected", "lognorm")]["std_ols_beta"]) - 0.611829) < 1e-3
    assert abs(float(cov_ifn[("uncorrected", "scale")]["std_ols_beta"]) - 0.563861) < 1e-3
    assert abs(float(cov_ifn[("cellanova", "denoised")]["std_ols_beta"]) - 0.274173) < 1e-3
    assert float(cov_ifn[("cellanova", "denoised")]["gene_dir_concordance_vs_uncorr"]) > 0.80


# ------------------------------------------------------------------------------
# 5. Rendered Reports, Synthesis & Reference Mapping Numerical Agreement
# ------------------------------------------------------------------------------
def test_v2_1_rendered_reports_synthesis_and_ref_mapping_agreement():
    # Five-tier evidence synthesis V2.1 columns and tier classification
    ft_p = require_repo_file("results/v2_m6_five_tier_evidence_synthesis.tsv", "V2-M6")
    ft_cols, ft_rows = read_tsv(ft_p)
    assert_required_columns(
        ft_cols,
        [
            "finding_id",
            "biological_program",
            "disease_context",
            "evidence_tier",
            "within_cohort_support",
            "cross_cohort_corroboration",
        ],
        ft_p.name,
    )
    ft_by_id = {r["finding_id"].strip(): r for r in ft_rows}
    for r in ft_rows:
        assert r["within_cohort_support"].strip() != "", (
            "Empty within_cohort_support in {}".format(r["finding_id"])
        )
        assert r["cross_cohort_corroboration"].strip() != "", (
            "Empty cross_cohort_corroboration in {}".format(r["finding_id"])
        )

    f06 = ft_by_id["F06_GSE137143_Neddylation_and_NAE1_Evaluation"]
    f07 = ft_by_id["F07_GSE137143_CD14_Myeloid_Inflammatory_NFkB_IL6_Footprint"]
    f11 = ft_by_id["F11_GSE137143_Sorted_Compartment_Bulk_DE_Robustness"]
    assert f06["evidence_tier"].strip() == "Tier_3_Method_Dependent"
    assert f07["evidence_tier"].strip() == "Tier_2_Donor_Level_Complementary"
    assert f11["evidence_tier"].strip() == "Tier_2_Donor_Level_Complementary"
    assert f07["evidence_tier"].strip() != "Tier_4_Preliminary"
    assert f11["evidence_tier"].strip() != "Tier_4_Preliminary"

    # Reference mapping metrics exact check against results/m3b_mapping_metrics.tsv
    mm_p = require_repo_file("results/m3b_mapping_metrics.tsv", "V2-M6")
    _, mm_rows = read_tsv(mm_p)
    mm_idx = {
        (r["direction"].strip(), r["cohort_subset"].strip(), r["query_subset"].strip(), float(r["rejection_threshold"])): r
        for r in mm_rows
    }
    cov_to_ms_m6 = round(float(mm_idx[("covid_ref_to_ms", "MS2_vs_HI2", "matched_6pop", 0.5)]["overall_agreement_accepted"]) * 100.0, 1)
    cov_to_ms_all = round(float(mm_idx[("covid_ref_to_ms", "MS2_vs_HI2", "all_qualifying", 0.5)]["overall_agreement_accepted"]) * 100.0, 1)
    ms_to_cov_m6 = round(float(mm_idx[("ms_ref_to_covid", "COVID_vs_CTRL", "matched_6pop", 0.5)]["overall_agreement_accepted"]) * 100.0, 1)
    ms_to_cov_all = round(float(mm_idx[("ms_ref_to_covid", "COVID_vs_CTRL", "all_qualifying", 0.5)]["overall_agreement_accepted"]) * 100.0, 1)
    assert (cov_to_ms_m6, ms_to_cov_m6, cov_to_ms_all, ms_to_cov_all) == (93.5, 94.7, 91.4, 86.1)

    # Bulk DEG counts exact check against results/v2_m1_gse137143_de_summary.tsv
    de_sum_p = require_repo_file("results/v2_m1_gse137143_de_summary.tsv", "V2-M1")
    _, de_sum_rows = read_tsv(de_sum_p)
    de_sum_idx = {r["cell_type"].strip(): r for r in de_sum_rows}
    deg_cd4 = int(de_sum_idx["CD4_T"]["n_sig_edger_fdr05"])
    deg_cd8 = int(de_sum_idx["CD8_T"]["n_sig_edger_fdr05"])
    deg_cd14 = int(de_sum_idx["CD14_Mono"]["n_sig_edger_fdr05"])
    assert (deg_cd4, deg_cd8, deg_cd14) == (288, 322, 767)

    # Rendered report files and page count (3-4 pages for executive brief)
    brief_html_p = require_repo_file("report/v2_executive_brief.html", "V2-M7")
    brief_pdf_p = require_repo_file("report/v2_executive_brief.pdf", "V2-M7")
    report_html_p = require_repo_file("report/v2_report.html", "V2-M7")
    report_pdf_p = require_repo_file("report/v2_report.pdf", "V2-M7")

    pdfinfo_res = subprocess.run(
        ["pdfinfo", str(brief_pdf_p)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    assert pdfinfo_res.returncode == 0, "pdfinfo failed: {}".format(pdfinfo_res.stderr)
    m_pages = re.search(r"^Pages:\s+(\d+)", pdfinfo_res.stdout, flags=re.MULTILINE)
    assert m_pages is not None
    brief_pages = int(m_pages.group(1))
    assert 3 <= brief_pages <= 4, (
        "V2.1 executive brief PDF must be 3-4 pages, got {}".format(brief_pages)
    )

    rendered_texts = {
        "v2_executive_brief.html": _extract_html_text(brief_html_p),
        "v2_executive_brief.pdf": _extract_pdf_text(brief_pdf_p),
        "v2_report.html": _extract_html_text(report_html_p),
        "v2_report.pdf": _extract_pdf_text(report_pdf_p),
    }

    required_tokens = [
        # Donor accounting totals
        "336",
        "130",
        "62",
        "144",
        "215",
        # Reference mapping percentages
        f"{cov_to_ms_m6:.1f}",
        f"{ms_to_cov_m6:.1f}",
        f"{cov_to_ms_all:.1f}",
        f"{ms_to_cov_all:.1f}",
        # Bulk DEGs
        str(deg_cd4),
        str(deg_cd8),
        str(deg_cd14),
        # ARHGEF25
        "ARHGEF25",
        "0.739",
        "0.977",
    ]
    for doc_name, txt in rendered_texts.items():
        for tok in required_tokens:
            assert tok in txt, "{} missing verified number/token {!r}".format(doc_name, tok)
        assert ("22/71" in txt) or ("22 of 71" in txt), (
            "{} missing CD14+ GSVA count ('22/71' or '22 of 71')".format(doc_name)
        )
        assert ("not formally tested" in txt.lower()) or ("filtered" in txt.lower()), (
            "{} missing qualified ARHGEF25 CD14+ filtering note".format(doc_name)
        )
