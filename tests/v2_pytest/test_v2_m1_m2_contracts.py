import math
import re
import pytest

from conftest import (
    REPO_ROOT,
    assert_required_columns,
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

REP_3_GSMS = {
    "GSM4071577",
    "GSM4071578",
    "GSM4071589",
}

SINGLETON_MS_CLUSTERS = {"B01", "M03", "CDC01", "PDC01", "PLC01"}

M1_SAMPLE_AUDIT_COLS = [
    "gsm_id",
    "sample_title",
    "donor_id",
    "cell_type",
    "disease_state",
    "disease_subtype",
    "treatment_naive",
    "sex",
    "age_at_exam",
    "disease_duration",
    "edss",
    "instrument_model",
    "is_technical_replicate",
    "replicate_action",
    "included_primary_rrms_vs_hc",
    "exclusion_reason",
    "ncbi_total_counts",
    "rsem_expected_count_sum",
]

M1_ELIG_QC_COLS = [
    "cell_type",
    "diagnosis_arm",
    "n_gsm_samples",
    "n_unique_donors",
    "n_technical_replicates_resolved",
    "n_eligible_primary_profiles",
    "n_female",
    "n_male",
    "n_age_nonmissing",
    "median_library_size",
    "min_library_size",
    "hgnc_mapping_rate",
    "count_conservation_diff",
    "notes",
]

M1_DIAG_COLS = [
    "cell_type",
    "model_id",
    "quantification_source",
    "design_formula",
    "n_cases",
    "n_controls",
    "n_coef",
    "matrix_rank",
    "is_full_rank",
    "residual_df",
    "disease_contrast_estimable",
    "true_biological_pairing",
    "covariate_notes",
]

M1_DE_COLS = [
    "gene_symbol",
    "entrez_ids",
    "dataset",
    "cell_type",
    "n_cases",
    "n_controls",
    "logFC",
    "logFC_voom",
    "ci_low_95_voom",
    "ci_high_95_voom",
    "logCPM",
    "F",
    "PValue",
    "FDR",
    "PValue_voom",
    "FDR_voom",
    "in_common_ms_universe",
]

M1_DE_SUMMARY_COLS = [
    "cell_type",
    "n_cases",
    "n_controls",
    "n_genes_tested_edger",
    "n_sig_edger_fdr05",
    "n_sig_voom_fdr05",
    "spearman_logfc_edger_vs_voom",
    "spearman_logfc_ncbi_vs_rsem",
    "n_sig_rsem_fdr05",
    "arhgef25_tested",
    "arhgef25_logfc",
    "arhgef25_fdr",
    "nae1_logfc",
    "nae1_fdr",
]

M1_SEL_EXPR_COLS = [
    "gsm_id",
    "donor_id",
    "cell_type",
    "group",
    "gene_symbol",
    "raw_count",
    "tmm_log2_cpm",
]

M1_PW_COLS = [
    "cell_type",
    "pathway_id",
    "collection",
    "msigdb_version",
    "universe_size",
    "fgsea_size",
    "fgsea_NES",
    "fgsea_pval",
    "fgsea_padj",
    "leadingEdge",
    "camera_ngenes",
    "camera_emp_cor",
    "camera_emp_direction",
    "camera_emp_pval",
    "camera_emp_fdr",
    "camera_01_pval",
    "camera_01_fdr",
    "same_direction_fgsea_camera",
]

M1_KIM_COLS = [
    "cell_type",
    "feature_or_axis",
    "feature_type",
    "kim2021_reported_summary",
    "v2_observed_effect",
    "v2_pval",
    "v2_fdr",
    "concordance_status",
    "notes",
]


def test_v2_m1_gse137143_sample_audit_and_exclusions():
    path = require_repo_file("results/v2_m1_gse137143_sample_audit.tsv", "V2-M1")
    cols, rows = read_tsv(path)
    assert_required_columns(cols, M1_SAMPLE_AUDIT_COLS, "v2_m1_gse137143_sample_audit.tsv")
    assert len(rows) == 427, "Expected 427 GSE137143 GSM rows, got {}".format(len(rows))

    by_gsm = {r["gsm_id"].strip(): r for r in rows}
    assert len(by_gsm) == 427, "Duplicate gsm_id rows detected"
    donors = {r["donor_id"].strip() for r in rows}
    assert len(donors) == 144, "Expected 144 unique GSE137143 donors, got {}".format(len(donors))

    # Zero overlap with Kaufmann GSE144744 donor naming or IDs
    assert not any(d.startswith(("HH-OX-", "HH-MU-")) for d in donors)

    # Verify all 9 marker-discordant/contaminated GSMs are excluded
    for gsm in EXCLUDED_9_MARKER_DISCORDANT_GSMS:
        assert gsm in by_gsm, "Missing audited marker-discordant sample {}".format(gsm)
        r = by_gsm[gsm]
        assert not parse_bool_str(r["included_primary_rrms_vs_hc"]), (
            "Marker-discordant GSM {} must be excluded from primary".format(gsm)
        )
        reason = r["exclusion_reason"].lower()
        assert any(k in reason for k in ("marker", "swap", "contam", "mismatch", "discord")), (
            "GSM {} exclusion_reason must document marker discordance/contamination: {}".format(
                gsm, r["exclusion_reason"]
            )
        )

    # Verify all 8 missing-NCBI GSMs are excluded and lack NCBI counts
    for gsm in MISSING_8_NCBI_GSMS:
        assert gsm in by_gsm, "Missing audited omitted-NCBI sample {}".format(gsm)
        r = by_gsm[gsm]
        assert not parse_bool_str(r["included_primary_rrms_vs_hc"]), (
            "Missing-NCBI GSM {} must be excluded from primary".format(gsm)
        )
        ncbi_val = parse_float_or_none(r["ncbi_total_counts"])
        assert ncbi_val is None or ncbi_val == 0.0, (
            "Missing-NCBI GSM {} should have NA/0 ncbi_total_counts, got {}".format(
                gsm, r["ncbi_total_counts"]
            )
        )

    # Verify *rep technical replicates resolved with 0 paired non-rep duplicates
    for gsm in REP_3_GSMS:
        assert gsm in by_gsm, "Missing *rep sample {}".format(gsm)
        r = by_gsm[gsm]
        assert parse_bool_str(r["is_technical_replicate"]), (
            "*rep GSM {} must have is_technical_replicate=TRUE".format(gsm)
        )
        assert "rep" in r["sample_title"].lower()
        assert r["replicate_action"].strip() not in ("", "NA")

    # Verify included primary samples: unique (donor_id, cell_type), exact sample counts,
    # non-identical NCBI vs RSEM counts
    included_pairs = set()
    counts_by_arm = {}
    diff_ncbi_rsem = 0

    for r in rows:
        assert r["instrument_model"].strip() == "Illumina NovaSeq 6000"
        ncbi = parse_float_or_none(r["ncbi_total_counts"])
        rsem = parse_float_or_none(r["rsem_expected_count_sum"])
        if ncbi is not None:
            assert ncbi >= 0 and ncbi == int(ncbi), "NCBI counts must be nonnegative integers"
        if ncbi is not None and rsem is not None and abs(ncbi - rsem) > 1e-3:
            diff_ncbi_rsem += 1

        if parse_bool_str(r["included_primary_rrms_vs_hc"]):
            assert r["gsm_id"].strip() not in EXCLUDED_9_MARKER_DISCORDANT_GSMS
            assert r["gsm_id"].strip() not in MISSING_8_NCBI_GSMS
            assert ncbi is not None and ncbi > 0
            ct = r["cell_type"].strip()
            ds = r["disease_state"].strip()
            sub = r["disease_subtype"].strip()
            tn = r["treatment_naive"].strip()
            if "healthy" in ds.lower():
                arm = "HC"
            else:
                assert sub == "RR" and tn == "Yes", (
                    "Primary MS sample must be treatment-naive RRMS: {}".format(r)
                )
                arm = "RR"
            pair = (r["donor_id"].strip(), ct)
            assert pair not in included_pairs, "Duplicate (donor, cell_type) included: {}".format(pair)
            included_pairs.add(pair)
            counts_by_arm[(ct, arm)] = counts_by_arm.get((ct, arm), 0) + 1

    assert diff_ncbi_rsem > 350, (
        "NCBI raw counts and RSEM expected counts must not be treated as identical (diff_count={})".format(
            diff_ncbi_rsem
        )
    )

    # Check exact compartment sample counts matching V2_PROTOCOL.md
    norm_counts = {}
    for (ct, arm), n in counts_by_arm.items():
        low = ct.lower()
        key_ct = "CD4" if "cd4" in low else ("CD8" if "cd8" in low else ("CD14" if "cd14" in low else ct))
        norm_counts[(key_ct, arm)] = n

    assert norm_counts == {
        ("CD4", "RR"): 63,
        ("CD4", "HC"): 18,
        ("CD8", "RR"): 62,
        ("CD8", "HC"): 20,
        ("CD14", "RR"): 64,
        ("CD14", "HC"): 20,
    }, "Unexpected GSE137143 primary counts: {}".format(norm_counts)


def test_v2_m1_gse137143_eligibility_diagnostics_and_de_schemas():
    qc_p = require_repo_file("results/v2_m1_gse137143_eligibility_qc.tsv", "V2-M1")
    _, qc_rows = read_tsv(qc_p)
    assert_required_columns(
        list(qc_rows[0].keys()), M1_ELIG_QC_COLS, "v2_m1_gse137143_eligibility_qc.tsv"
    )
    for r in qc_rows:
        assert float(r["count_conservation_diff"]) == 0.0, (
            "Non-zero HGNC count conservation diff in GSE137143: {}".format(r)
        )
        assert float(r["hgnc_mapping_rate"]) > 0.90

    diag_p = require_repo_file("results/v2_m1_gse137143_model_diagnostics.tsv", "V2-M1")
    d_cols, d_rows = read_tsv(diag_p)
    assert_required_columns(d_cols, M1_DIAG_COLS, "v2_m1_gse137143_model_diagnostics.tsv")
    assert len(d_rows) >= 3
    for r in d_rows:
        assert parse_bool_str(r["is_full_rank"])
        assert parse_bool_str(r["disease_contrast_estimable"])
        assert not parse_bool_str(r["true_biological_pairing"]), (
            "GSE137143 compartments are separate per-cell-type models, true_biological_pairing must be FALSE"
        )
        rk = int(r["matrix_rank"])
        nc = int(r["n_coef"])
        rdf = int(r["residual_df"])
        n_tot = int(r["n_cases"]) + int(r["n_controls"])
        assert rk == nc and rdf == n_tot - rk and rdf > 0

    for comp in ("cd4", "cd8", "cd14"):
        de_p = require_repo_file("results/v2_m1_gse137143_de_{}.tsv".format(comp), "V2-M1")
        de_cols, de_rows = read_tsv(de_p)
        assert_required_columns(de_cols, M1_DE_COLS, de_p.name)
        assert "SE" not in de_cols and "logFC_SE" not in de_cols
        assert len(de_rows) > 5000
        seen_genes = set()
        for r in de_rows:
            g = r["gene_symbol"].strip()
            assert g and g not in ("NA", "NaN", "None", "NULL")
            assert g not in seen_genes, "Duplicate gene {} in {}".format(g, de_p.name)
            seen_genes.add(g)
            lfc_v = float(r["logFC_voom"])
            lo = float(r["ci_low_95_voom"])
            hi = float(r["ci_high_95_voom"])
            assert lo <= lfc_v + 1e-12 and lfc_v <= hi + 1e-12, (
                "Invalid limma-voom CI for {} in {}: [{}, {}, {}]".format(g, de_p.name, lo, lfc_v, hi)
            )
            fdr = float(r["FDR"])
            fdr_v = float(r["FDR_voom"])
            assert 0.0 <= fdr <= 1.0 and 0.0 <= fdr_v <= 1.0
            assert parse_bool_str(r["in_common_ms_universe"]) in (True, False)

    sum_p = require_repo_file("results/v2_m1_gse137143_de_summary.tsv", "V2-M1")
    s_cols, s_rows = read_tsv(sum_p)
    assert_required_columns(s_cols, M1_DE_SUMMARY_COLS, sum_p.name)
    assert len(s_rows) == 3

    expr_p = require_repo_file("results/v2_m1_gse137143_selected_donor_expr.tsv", "V2-M1")
    e_cols, e_rows = read_tsv(expr_p)
    assert_required_columns(e_cols, M1_SEL_EXPR_COLS, expr_p.name)
    assert len(e_rows) >= 50
    genes_present = {r["gene_symbol"].strip() for r in e_rows}
    assert "NAE1" in genes_present and "ARHGEF25" in genes_present

    pw_p = require_repo_file("results/v2_m1_gse137143_pathway_fgsea_camera.tsv", "V2-M1")
    p_cols, p_rows = read_tsv(pw_p)
    assert_required_columns(p_cols, M1_PW_COLS, pw_p.name)
    assert len(p_rows) >= 210, "Expected 70+ pathways x 3 compartments"
    pw_ids = {r["pathway_id"].strip() for r in p_rows}
    assert "REACTOME_NEDDYLATION" in pw_ids, "Expected REACTOME_NEDDYLATION in V2-M1 pathway output"
    for r in p_rows:
        cor = parse_float_or_none(r["camera_emp_cor"])
        if cor is not None:
            assert -1.0 < cor < 1.0

    kim_p = require_repo_file("results/v2_m1_gse137143_kim2021_comparison.tsv", "V2-M1")
    k_cols, k_rows = read_tsv(kim_p)
    assert_required_columns(k_cols, M1_KIM_COLS, kim_p.name)
    assert len(k_rows) >= 3


def test_v2_m1_and_m2_zero_donor_overlap():
    m1_p = require_repo_file("results/v2_m1_gse137143_sample_audit.tsv", "V2-M1")
    m2_p = require_repo_file("results/v2_m2_ms_subcluster_composition_donor.tsv", "V2-M2")
    _, m1_rows = read_tsv(m1_p)
    _, m2_rows = read_tsv(m2_p)
    m1_donors = {r["donor_id"].strip() for r in m1_rows}
    m2_donors = {r["donor_id"].strip() for r in m2_rows}
    overlap = m1_donors & m2_donors
    assert not overlap, "Donor ID overlap between GSE137143 and GSE144744: {}".format(overlap)


def test_v2_m2_ms_fine_taxonomy_eligibility_composition_and_de():
    tax_p = require_repo_file("results/v2_m2_ms_subcluster_taxonomy.tsv", "V2-M2")
    t_cols, t_rows = read_tsv(tax_p)
    assert_required_columns(
        t_cols,
        [
            "cluster_name",
            "basictype",
            "canonical_broad_lineage",
            "biological_label",
            "defining_markers",
            "n_cells_primary_ms2",
            "n_cells_primary_hi2",
            "n_cells_secondary_ms1",
            "n_cells_secondary_hi1",
            "included_in_pb_de_primary",
            "included_in_pb_de_secondary",
        ],
        tax_p.name,
    )
    assert len(t_rows) == 24, "Expected K=24 qualifying PBMC fine clusters, got {}".format(len(t_rows))
    assert all(r["cluster_name"].strip() != "PT01" for r in t_rows), "Platelets PT01 must be excluded"

    mk_p = require_repo_file("results/v2_m2_ms_subcluster_markers.tsv", "V2-M2")
    mk_cols, mk_rows = read_tsv(mk_p)
    assert_required_columns(
        mk_cols,
        [
            "cluster_name",
            "canonical_broad_lineage",
            "marker_gene",
            "expected_subpopulation",
            "n_cells",
            "pct_expressing",
            "mean_log1p",
        ],
        mk_p.name,
    )
    assert len(mk_rows) >= 24

    el_p = require_repo_file("results/v2_m2_ms_subcluster_eligibility.tsv", "V2-M2")
    el_cols, el_rows = read_tsv(el_p)
    assert_required_columns(
        el_cols,
        [
            "cohort_scope",
            "cluster_name",
            "canonical_broad_lineage",
            "min_cells_threshold",
            "min_donors_per_group",
            "n_cases_eligible",
            "n_ctrls_eligible",
            "is_eligible",
            "median_cells_per_donor_case",
            "median_cells_per_donor_ctrl",
        ],
        el_p.name,
    )
    for r in el_rows:
        assert int(r["min_cells_threshold"]) == 30
        assert int(r["min_donors_per_group"]) == 5
        nc = int(r["n_cases_eligible"])
        nh = int(r["n_ctrls_eligible"])
        assert parse_bool_str(r["is_eligible"]) == (nc >= 5 and nh >= 5)

    # Whole-PBMC + parent-lineage CLR rules
    comp_p = require_repo_file("results/v2_m2_ms_subcluster_composition_donor.tsv", "V2-M2")
    c_cols, c_rows = read_tsv(comp_p)
    assert_required_columns(
        c_cols,
        [
            "cohort_scope",
            "donor_id",
            "group",
            "cluster_name",
            "canonical_broad_lineage",
            "n_cells",
            "total_qualifying_pbmc",
            "parent_lineage_cells",
            "prop_whole_pbmc",
            "clr_whole_pbmc",
            "prop_parent_lineage",
            "clr_parent_lineage",
            "clr_pseudocount",
        ],
        comp_p.name,
    )

    # Check parent-lineage cluster counts per lineage
    clusters_per_lineage = {}
    by_donor = {}
    by_donor_lineage = {}
    for r in c_rows:
        assert abs(float(r["clr_pseudocount"]) - 0.5) < 1e-9
        lin = r["canonical_broad_lineage"].strip()
        cl = r["cluster_name"].strip()
        clusters_per_lineage.setdefault(lin, set()).add(cl)
        by_donor.setdefault((r["cohort_scope"].strip(), r["donor_id"].strip()), []).append(r)
        by_donor_lineage.setdefault((r["cohort_scope"].strip(), r["donor_id"].strip(), lin), []).append(r)

    for k, sub in by_donor.items():
        assert len(sub) == 24, "Expected 24 fine clusters per donor for {}, got {}".format(k, len(sub))
        assert abs(sum(float(r["prop_whole_pbmc"]) for r in sub) - 1.0) < 1e-5
        assert abs(sum(float(r["clr_whole_pbmc"]) for r in sub)) < 1e-5

    for (scope, donor, lin), sub in by_donor_lineage.items():
        k_parent = len(clusters_per_lineage[lin])
        p_cells = int(sub[0]["parent_lineage_cells"])
        if k_parent < 2 or p_cells == 0 or sub[0]["cluster_name"].strip() in SINGLETON_MS_CLUSTERS:
            for r in sub:
                assert is_na_str(r["prop_parent_lineage"]), (
                    "Singleton/zero parent lineage must have NA prop_parent_lineage: {}".format(r)
                )
                assert is_na_str(r["clr_parent_lineage"]), (
                    "Singleton/zero parent lineage must have NA clr_parent_lineage: {}".format(r)
                )
        else:
            assert abs(sum(float(r["prop_parent_lineage"]) for r in sub) - 1.0) < 1e-5
            assert abs(sum(float(r["clr_parent_lineage"]) for r in sub)) < 1e-5

    ct_p = require_repo_file("results/v2_m2_ms_subcluster_composition_tests.tsv", "V2-M2")
    ct_cols, ct_rows = read_tsv(ct_p)
    assert_required_columns(
        ct_cols,
        [
            "cohort_scope",
            "denominator_scope",
            "cluster_name",
            "canonical_broad_lineage",
            "n_cases",
            "n_controls",
            "median_prop_case",
            "median_prop_ctrl",
            "clr_diff_median",
            "wilcox_p",
            "wilcox_fdr",
            "lm_clr_est",
            "lm_clr_se",
            "lm_clr_p",
            "lm_clr_fdr",
        ],
        ct_p.name,
    )
    assert len(ct_rows) >= 24

    # Model diagnostics: primary MS2 vs HI2 excludes sex, full rank, residual_df >= 2
    diag_p = require_repo_file("results/v2_m2_ms_subcluster_model_diagnostics.tsv", "V2-M2")
    d_cols, d_rows = read_tsv(diag_p)
    assert_required_columns(
        d_cols,
        [
            "cohort_scope",
            "cluster_name",
            "design_formula",
            "n_cases",
            "n_controls",
            "n_coef",
            "matrix_rank",
            "is_full_rank",
            "residual_df",
            "disease_contrast_estimable",
            "true_biological_pairing",
            "covariate_notes",
        ],
        diag_p.name,
    )
    for r in d_rows:
        assert parse_bool_str(r["is_full_rank"])
        assert parse_bool_str(r["disease_contrast_estimable"])
        assert not parse_bool_str(r["true_biological_pairing"])
        rk = int(r["matrix_rank"])
        nc = int(r["n_coef"])
        rdf = int(r["residual_df"])
        assert rk == nc and rdf >= 2
        if "primary" in r["cohort_scope"].lower() or "ms2" in r["cohort_scope"].lower():
            if "ms1" not in r["cohort_scope"].lower():
                assert re.search(r"\bsex\b", r["design_formula"], flags=re.IGNORECASE) is None, (
                    "Primary MS2 vs HI2 must exclude sex: {}".format(r)
                )

    for rel in (
        "results/v2_m2_ms_subcluster_de_primary.tsv",
        "results/v2_m2_ms_subcluster_de_secondary.tsv",
    ):
        p = require_repo_file(rel, "V2-M2")
        cols, rows = read_tsv(p)
        assert_required_columns(
            cols,
            [
                "gene_symbol",
                "cluster_name",
                "canonical_broad_lineage",
                "n_cases",
                "n_controls",
                "logFC",
                "logFC_voom",
                "ci_low_95_voom",
                "ci_high_95_voom",
                "logCPM",
                "F",
                "PValue",
                "FDR",
                "FDR_voom",
            ],
            rel,
        )
        assert "SE" not in cols and "logFC_SE" not in cols
        assert len(rows) > 1000
        for r in rows[:500]:
            lfc_v = float(r["logFC_voom"])
            assert float(r["ci_low_95_voom"]) <= lfc_v + 1e-12 <= float(r["ci_high_95_voom"]) + 2e-12

    for rel, req_cols in (
        (
            "results/v2_m2_ms_subcluster_pathway_fgsea_camera.tsv",
            [
                "cohort_scope",
                "cluster_name",
                "pathway_id",
                "collection",
                "universe_size",
                "fgsea_NES",
                "fgsea_pval",
                "fgsea_padj",
                "camera_emp_cor",
                "camera_emp_direction",
                "camera_emp_pval",
                "camera_emp_fdr",
                "camera_01_fdr",
            ],
        ),
        (
            "results/v2_m2_ms_subcluster_signatures.tsv",
            [
                "cohort_scope",
                "assay",
                "cluster_name",
                "signature_name",
                "n_cases",
                "n_controls",
                "median_case",
                "median_ctrl",
                "diff_median",
                "wilcox_p",
                "wilcox_fdr",
                "lm_est",
                "ci_low_95",
                "ci_high_95",
                "lm_p",
                "lm_fdr",
            ],
        ),
        (
            "results/v2_m2_ms_broad_vs_fine_comparison.tsv",
            [
                "canonical_broad_lineage",
                "cluster_name",
                "broad_de_sig_fdr05",
                "fine_de_sig_fdr05",
                "broad_clr_fdr",
                "fine_whole_clr_fdr",
                "fine_parent_clr_fdr",
                "logfc_spearman_broad_vs_fine",
                "nes_spearman_broad_vs_fine",
                "interpretation_summary",
            ],
        ),
    ):
        p = require_repo_file(rel, "V2-M2")
        cols, rows = read_tsv(p)
        assert_required_columns(cols, req_cols, rel)
        assert len(rows) >= 10
