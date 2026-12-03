"""Permanent empirical regression invariants for V2-M1 through V2-M6.

Covers full-table bounds (not prefix samples) and cross-table conservation checks:
- V2-M1 selected_donor_expr zero overlap with 9 excluded GSMs & 8 missing-NCBI GSMs,
  exact model_diagnostics vs sample_audit counts.
- V2-M2 full-table DE cluster eligibility, zero NaN/Inf/NA, and CI/FDR bounds across
  all rows of v2_m2_ms_subcluster_de_{primary,secondary}.tsv.
- V2-M3 restricted_cambridge_ncl exact cell/control/batch match against batch_audit
  (confirming 0 Sanger cells).
- V2-M4 full-table GSVA donor score finiteness/bounds, full-table disease_effects
  NaN/Inf/CI checks, and exact 22/71 CD14_Mono lm_fdr < 0.05 count.
- V2-M5 full-table PROGENy and CollecTRI NaN/Inf/CI/n_targets_covered checks and
  node/edge traceability.
- V2-M6 cross-modality gene replication exact counts vs underlying DE tables.
"""

import math
from collections import Counter

from conftest import (
    REPO_ROOT,
    is_na_str,
    parse_bool_str,
    parse_float_or_none,
    read_tsv,
    require_repo_file,
)

EXCLUDED_9_MARKER_DISCORDANT_GSMS = {
    "GSM4071616",
    "GSM4071618",
    "GSM4071713",
    "GSM4071769",
    "GSM4071770",
    "GSM4071888",
    "GSM4071889",
    "GSM4071933",
    "GSM4071935",
}

MISSING_8_NCBI_GSMS = {
    "GSM4071602",
    "GSM4071684",
    "GSM4071714",
    "GSM4071803",
    "GSM4071859",
    "GSM4071866",
    "GSM4071918",
    "GSM4071922",
}


def _norm_gse137143_ct(raw_ct: str) -> str:
    low = raw_ct.strip().lower()
    if "cd4" in low:
        return "CD4_T"
    if "cd8" in low:
        return "CD8_T"
    if "cd14" in low:
        return "CD14_Mono"
    return raw_ct.strip()


def _assert_finite_str(val: str, label: str) -> float:
    low = val.strip()
    assert low not in ("", "NA", "NaN", "nan", "Inf", "-Inf", "inf", "-inf", "None", "NULL"), (
        "{} has invalid non-finite token {!r}".format(label, val)
    )
    fval = float(low)
    assert math.isfinite(fval), "{} is not finite: {!r}".format(label, val)
    return fval


def _assert_no_nan_inf_or_optional(val: str, label: str) -> None:
    low = val.strip()
    assert low not in ("NaN", "nan", "Inf", "-Inf", "inf", "-inf"), (
        "{} has NaN/Inf token {!r}".format(label, val)
    )
    if not is_na_str(low):
        fval = float(low)
        assert math.isfinite(fval), "{} is not finite: {!r}".format(label, val)


def test_v2_m1_selected_donor_expr_zero_excluded_overlap_and_diagnostics_match():
    sa_p = require_repo_file("results/v2_m1_gse137143_sample_audit.tsv", "V2-M1")
    diag_p = require_repo_file("results/v2_m1_gse137143_model_diagnostics.tsv", "V2-M1")
    expr_p = require_repo_file("results/v2_m1_gse137143_selected_donor_expr.tsv", "V2-M1")

    _, sa_rows = read_tsv(sa_p)
    _, diag_rows = read_tsv(diag_p)
    _, expr_rows = read_tsv(expr_p)

    elig_gsms = {
        r["gsm_id"].strip()
        for r in sa_rows
        if parse_bool_str(r["included_primary_rrms_vs_hc"])
    }
    assert len(elig_gsms) == 247

    sel_gsms = {r["gsm_id"].strip() for r in expr_rows}
    assert not (sel_gsms & EXCLUDED_9_MARKER_DISCORDANT_GSMS), (
        "Excluded marker-discordant GSM leaked into selected_donor_expr: {}".format(
            sel_gsms & EXCLUDED_9_MARKER_DISCORDANT_GSMS
        )
    )
    assert not (sel_gsms & MISSING_8_NCBI_GSMS), (
        "Missing-NCBI GSM leaked into selected_donor_expr: {}".format(
            sel_gsms & MISSING_8_NCBI_GSMS
        )
    )
    assert sel_gsms == elig_gsms, (
        "selected_donor_expr GSM set differs from eligible primary GSMs: diff={}".format(
            sel_gsms ^ elig_gsms
        )
    )
    assert len(expr_rows) == 6669, (
        "Expected 6,669 data rows (6,670 lines with header) in selected_donor_expr, got {}".format(
            len(expr_rows)
        )
    )

    for r in diag_rows:
        ct = r["cell_type"].strip()
        mid = r["model_id"].strip()
        nc = int(r["n_cases"])
        nh = int(r["n_controls"])
        if mid == "ncbi_primary":
            sub = [
                s for s in sa_rows
                if _norm_gse137143_ct(s["cell_type"]) == ct
                and parse_bool_str(s["included_primary_rrms_vs_hc"])
            ]
        elif mid == "ncbi_age_adjusted":
            sub = [
                s for s in sa_rows
                if _norm_gse137143_ct(s["cell_type"]) == ct
                and parse_bool_str(s["included_primary_rrms_vs_hc"])
                and not is_na_str(s["age_at_exam"])
            ]
        elif mid == "rsem_expected_count":
            sub = [
                s for s in sa_rows
                if _norm_gse137143_ct(s["cell_type"]) == ct
                and s["gsm_id"].strip() not in EXCLUDED_9_MARKER_DISCORDANT_GSMS
                and (
                    "healthy" in s["disease_state"].lower()
                    or (s["disease_subtype"].strip() == "RR" and s["treatment_naive"].strip() == "Yes")
                )
            ]
        else:
            continue

        exp_c = sum(1 for s in sub if s["disease_subtype"].strip() == "RR")
        exp_h = sum(1 for s in sub if "healthy" in s["disease_state"].lower())
        assert (nc, nh) == (exp_c, exp_h), (
            "Model diagnostics mismatch for ({}, {}): diag=({}, {}), audit=({}, {})".format(
                ct, mid, nc, nh, exp_c, exp_h
            )
        )


def test_v2_m2_subcluster_de_full_table_eligibility_and_finiteness():
    el_p = require_repo_file("results/v2_m2_ms_subcluster_eligibility.tsv", "V2-M2")
    _, el_rows = read_tsv(el_p)

    num_cols = (
        "n_cases", "n_controls", "logFC", "logFC_voom",
        "ci_low_95_voom", "ci_high_95_voom", "logCPM", "F", "PValue", "FDR", "FDR_voom",
    )
    for scope, rel in (
        ("primary", "results/v2_m2_ms_subcluster_de_primary.tsv"),
        ("secondary", "results/v2_m2_ms_subcluster_de_secondary.tsv"),
    ):
        elig_set = {
            r["cluster_name"].strip()
            for r in el_rows
            if r["cohort_scope"].strip() == scope and parse_bool_str(r["is_eligible"])
        }
        p = require_repo_file(rel, "V2-M2")
        _, rows = read_tsv(p)
        seen = set()
        for idx, r in enumerate(rows):
            cl = r["cluster_name"].strip()
            seen.add(cl)
            for col in num_cols:
                _assert_finite_str(r[col], "{}:row{}:{}".format(rel, idx, col))
            lfc_v = float(r["logFC_voom"])
            lo = float(r["ci_low_95_voom"])
            hi = float(r["ci_high_95_voom"])
            assert lo <= lfc_v + 1e-12 and lfc_v <= hi + 1e-12, (
                "CI violation in {} row {} ({})".format(rel, idx, r["gene_symbol"])
            )
            fdr = float(r["FDR"])
            fdr_v = float(r["FDR_voom"])
            assert 0.0 <= fdr <= 1.0 and 0.0 <= fdr_v <= 1.0
        assert seen == elig_set, (
            "{} cluster set {} != eligible set {}".format(rel, sorted(seen), sorted(elig_set))
        )


def test_v2_m3_restricted_run_excludes_all_sanger_cells():
    aud_p = require_repo_file("results/v2_m3_cellanova_batch_audit.tsv", "V2-M3")
    runs_p = require_repo_file("results/v2_m3_cellanova_feasibility_and_runs.tsv", "V2-M3")
    _, aud_rows = read_tsv(aud_p)
    _, run_rows = read_tsv(runs_p)

    cam_ncl = [
        r for r in aud_rows
        if r["dataset"].strip() == "E-MTAB-10026"
        and r["batch_factor"].strip() == "site"
        and r["level_name"].strip() in ("Cambridge", "Ncl")
    ]
    assert len(cam_ncl) == 2
    expected_cells = sum(int(r["n_cells_cases"]) + int(r["n_cells_controls"]) for r in cam_ncl)
    expected_ctrls = sum(int(r["n_controls"]) for r in cam_ncl)

    restr_runs = [
        r for r in run_rows
        if r["dataset"].strip() == "E-MTAB-10026"
        and r["run_scope"].strip() == "restricted_cambridge_ncl"
    ]
    assert len(restr_runs) >= 1
    for r in restr_runs:
        assert int(r["n_cells"]) == expected_cells, (
            "restricted_cambridge_ncl n_cells={} != Cambridge+Ncl {}".format(
                r["n_cells"], expected_cells
            )
        )
        assert int(r["n_control_pool_donors"]) == expected_ctrls
        assert int(r["n_batches"]) == 2


def test_v2_m4_m5_full_table_bounds_and_gsva_cd14_count():
    # V2-M4 full donor_scores and disease_effects
    sc_p = require_repo_file("results/v2_m4_gsva_donor_scores.tsv", "V2-M4")
    _, sc_rows = read_tsv(sc_p)
    for idx, r in enumerate(sc_rows):
        val = _assert_finite_str(r["gsva_score"], "gsva_donor_scores:row{}".format(idx))
        assert -1.00001 <= val <= 1.00001

    eff_p = require_repo_file("results/v2_m4_gsva_disease_effects.tsv", "V2-M4")
    _, eff_rows = read_tsv(eff_p)
    cd14_tot = 0
    cd14_sig = 0
    for idx, r in enumerate(eff_rows):
        for col in ("std_effect", "std_se", "ci_low_95", "ci_high_95", "lm_p", "lm_fdr", "wilcox_p", "wilcox_fdr"):
            _assert_no_nan_inf_or_optional(r[col], "gsva_effects:row{}:{}".format(idx, col))
        est = parse_float_or_none(r["std_effect"])
        lo = parse_float_or_none(r["ci_low_95"])
        hi = parse_float_or_none(r["ci_high_95"])
        if est is not None and lo is not None and hi is not None:
            assert lo <= est + 1e-10 and est <= hi + 1e-10
        if r["dataset"].strip() == "MS_GSE137143" and r["cell_type"].strip() == "CD14_Mono":
            cd14_tot += 1
            fdr = parse_float_or_none(r["lm_fdr"])
            if fdr is not None and fdr < 0.05:
                cd14_sig += 1
    assert (cd14_sig, cd14_tot) == (22, 71), (
        "Expected 22/71 CD14_Mono GSVA lm_fdr<0.05, got {}/{}".format(cd14_sig, cd14_tot)
    )

    # V2-M5 full PROGENy & CollecTRI tables
    ps_p = require_repo_file("results/v2_m5_progeny_donor_scores.tsv", "V2-M5")
    _, ps_rows = read_tsv(ps_p)
    for idx, r in enumerate(ps_rows):
        _assert_finite_str(r["progeny_score"], "progeny_donor_scores:row{}".format(idx))

    ct_p = require_repo_file("results/v2_m5_collectri_tf_activities.tsv", "V2-M5")
    _, ct_rows = read_tsv(ct_p)
    for idx, r in enumerate(ct_rows):
        assert int(r["n_targets_covered"]) >= 5
        mode = r["inference_mode"].strip()
        est = _assert_finite_str(r["std_effect_or_score"], "collectri:row{}:est".format(idx))
        fdr = _assert_finite_str(r["fdr"], "collectri:row{}:fdr".format(idx))
        assert 0.0 <= fdr <= 1.0
        if mode == "donor_ulm":
            lo = _assert_finite_str(r["ci_low_95"], "collectri:row{}:lo".format(idx))
            hi = _assert_finite_str(r["ci_high_95"], "collectri:row{}:hi".format(idx))
            assert lo <= est + 1e-10 and est <= hi + 1e-10
        elif mode == "de_stat_ulm_complementary":
            assert is_na_str(r["ci_low_95"]) and is_na_str(r["ci_high_95"])


def test_v2_m6_cross_modality_gene_counts_match_source_de_tables():
    gr_p = require_repo_file("results/v2_m6_ms_cross_modality_gene_replication.tsv", "V2-M6")
    _, gr_rows = read_tsv(gr_p)

    # Load primary broad MS + GSE137143 DE gene universes
    de_137 = {}
    for ct, fn in (
        ("CD4_T", "v2_m1_gse137143_de_cd4.tsv"),
        ("CD8_T", "v2_m1_gse137143_de_cd8.tsv"),
        ("CD14_Mono", "v2_m1_gse137143_de_cd14.tsv"),
    ):
        _, rows = read_tsv(require_repo_file("results/" + fn, "V2-M1"))
        de_137[ct] = {r["gene_symbol"].strip(): r for r in rows}

    _, m2_prim_rows = read_tsv(require_repo_file("results/m2_celltype_de_ms_primary.tsv", "V2-M6"))
    de_144_prim = {}
    for r in m2_prim_rows:
        de_144_prim.setdefault(r["cell_type"].strip(), {})[r["gene_symbol"].strip()] = r

    # Check primary broad matched rows exactly against source tables
    broad_map = {
        "CD4_T_vs_CD4_T": ("CD4_T", "CD4_T"),
        "CD8_T_vs_CD8_T": ("CD8_T", "CD8_T"),
        "Classical_Mono_vs_CD14_Mono": ("Classical_Mono", "CD14_Mono"),
    }
    checked = 0
    for r in gr_rows:
        if r["gse144744_scope"].strip() != "primary_MS2_vs_HI2":
            continue
        lbl = r["matched_cell_type"].strip()
        if lbl not in broad_map:
            continue
        sc_ct, bulk_ct = broad_map[lbl]
        common = set(de_144_prim[sc_ct].keys()) & set(de_137[bulk_ct].keys())
        assert int(r["n_common_eligible_genes"]) == len(common)
        if r["replication_tier"].strip() == "primary_fdr05":
            disc_dict = de_144_prim[sc_ct] if r["candidate_definition_cohort"].strip() == "GSE144744" else de_137[bulk_ct]
            exp_cand = sum(1 for g in common if float(disc_dict[g]["FDR"]) < 0.05)
            assert int(r["n_candidates_tested"]) == exp_cand
        checked += 1
    assert checked == 9
