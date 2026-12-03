import json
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


def test_v2_m3_cellanova_batch_audit_and_sanger_rule():
    p = require_repo_file("results/v2_m3_cellanova_batch_audit.tsv", "V2-M3")
    cols, rows = read_tsv(p)
    assert_required_columns(
        cols,
        [
            "dataset",
            "batch_factor",
            "level_name",
            "n_cases",
            "n_controls",
            "n_cells_cases",
            "n_cells_controls",
            "has_control_pool",
            "control_pool_eligible",
            "audit_notes",
        ],
        p.name,
    )
    assert len(rows) >= 5

    sanger_rows = [r for r in rows if r["level_name"].strip().lower() == "sanger"]
    assert len(sanger_rows) == 1, "Expected Sanger audit row in v2_m3_cellanova_batch_audit.tsv"
    sr = sanger_rows[0]
    assert int(sr["n_controls"]) == 0
    assert int(sr["n_cells_controls"]) == 0
    assert not parse_bool_str(sr["has_control_pool"]), "Sanger has_control_pool must be FALSE"
    assert not parse_bool_str(sr["control_pool_eligible"]), "Sanger control_pool_eligible must be FALSE"

    full_scope = [r for r in rows if r["level_name"].strip().lower() == "full_cohort_with_sanger"]
    assert len(full_scope) == 1, "Expected full_cohort_with_sanger cohort_scope audit row"
    assert not parse_bool_str(full_scope[0]["has_control_pool"]), (
        "full_cohort_with_sanger has_control_pool must be FALSE because Sanger lacks controls"
    )
    assert not parse_bool_str(full_scope[0]["control_pool_eligible"]), (
        "full_cohort_with_sanger control_pool_eligible must be FALSE because Sanger lacks controls"
    )

    for r in rows:
        nc = int(r["n_controls"])
        has_cp = parse_bool_str(r["has_control_pool"])
        if r["batch_factor"].strip() != "cohort_scope":
            assert has_cp == (nc > 0), "has_control_pool mismatch for {}".format(r)


def test_v2_m3_cellanova_runs_no_joint_covid_ms_and_hvg_bounds():
    p = require_repo_file("results/v2_m3_cellanova_feasibility_and_runs.tsv", "V2-M3")
    cols, rows = read_tsv(p)
    assert_required_columns(
        cols,
        [
            "dataset",
            "run_scope",
            "n_cells",
            "n_genes_input",
            "n_hvgs",
            "n_control_pool_donors",
            "n_batches",
            "hyperparams_json",
            "status",
            "validity_assessment",
            "wall_seconds",
            "max_rss_gb",
            "notes",
        ],
        p.name,
    )
    assert len(rows) >= 2

    datasets_seen = set()
    for r in rows:
        ds = r["dataset"].strip()
        low_ds = ds.lower()
        # Zero joint COVID + MS model
        assert not ("covid" in low_ds and "ms" in low_ds), (
            "Prohibited joint COVID+MS CellANOVA run detected: {}".format(r)
        )
        assert not ("10026" in low_ds and "144744" in low_ds), (
            "Prohibited joint COVID+MS CellANOVA run detected: {}".format(r)
        )
        datasets_seen.add(low_ds)

        n_genes = int(r["n_genes_input"])
        n_hvgs = int(r["n_hvgs"])
        assert 1500 <= n_hvgs <= 3500, "n_hvgs outside bounded HVG range: {}".format(n_hvgs)
        assert 1500 <= n_genes <= 4000, "n_genes_input outside HVG+marker bound: {}".format(n_genes)
        json.loads(r["hyperparams_json"])

    assert any("covid" in d or "10026" in d for d in datasets_seen)
    assert any("ms" in d or "144744" in d for d in datasets_seen)


def test_v2_m3_cellanova_evals_harmony_na_and_no_gse137143_tuning():
    bi_p = require_repo_file("results/v2_m3_cellanova_eval_batch_identity.tsv", "V2-M3")
    bi_cols, bi_rows = read_tsv(bi_p)
    assert_required_columns(
        bi_cols,
        [
            "dataset",
            "run_scope",
            "method",
            "metric_domain",
            "metric_name",
            "stratum",
            "value",
            "higher_is_better",
            "notes",
        ],
        bi_p.name,
    )
    assert len(bi_rows) >= 6
    methods = {r["method"].strip().lower() for r in bi_rows}
    assert {"uncorrected", "harmony", "cellanova"}.issubset(methods)

    ho_p = require_repo_file("results/v2_m3_cellanova_eval_heldout_controls.tsv", "V2-M3")
    ho_cols, ho_rows = read_tsv(ho_p)
    assert_required_columns(
        ho_cols,
        [
            "dataset",
            "run_scope",
            "heldout_donor_id",
            "batch_level",
            "method",
            "n_cells",
            "silhouette_batch",
            "silhouette_celltype",
            "lisi_batch",
            "lisi_celltype",
            "marker_corr",
            "feasible",
            "notes",
        ],
        ho_p.name,
    )
    assert len(ho_rows) >= 2

    ex_p = require_repo_file("results/v2_m3_cellanova_eval_expression_signatures.tsv", "V2-M3")
    ex_cols, ex_rows = read_tsv(ex_p)
    assert_required_columns(
        ex_cols,
        [
            "dataset",
            "run_scope",
            "cell_type",
            "method",
            "evaluation_type",
            "target_name",
            "effect_or_corr",
            "pval",
            "fdr",
            "spearman_vs_v1_raw_pb",
            "sign_agreement_vs_v1_raw_pb",
            "notes",
        ],
        ex_p.name,
    )
    assert len(ex_rows) >= 6
    harmony_rows = [r for r in ex_rows if r["method"].strip().lower() == "harmony"]
    if harmony_rows:
        for r in harmony_rows:
            assert is_na_str(r["spearman_vs_v1_raw_pb"]), (
                "Harmony operates in PCA space only; spearman_vs_v1_raw_pb must be NA: {}".format(r)
            )
            assert is_na_str(r["sign_agreement_vs_v1_raw_pb"]), (
                "Harmony operates in PCA space only; sign_agreement_vs_v1_raw_pb must be NA: {}".format(r)
            )
            if r["evaluation_type"].strip() in (
                "supplementary_continuous_expression",
                "pseudobulk_concordance",
                "donor_ifn_signature",
            ):
                assert is_na_str(r["effect_or_corr"]), (
                    "Harmony gene-level expression recovery must be NA: {}".format(r)
                )

    hp_p = require_repo_file("results/v2_m3_cellanova_hyperparam_sensitivity.tsv", "V2-M3")
    hp_cols, hp_rows = read_tsv(hp_p)
    assert_required_columns(
        hp_cols,
        [
            "dataset",
            "run_scope",
            "param_set_id",
            "n_pcs",
            "n_neighbors_or_me_dim",
            "batch_asw",
            "celltype_asw",
            "pseudobulk_logfc_spearman",
            "ifn_sig_preserved",
            "notes",
        ],
        hp_p.name,
    )
    assert len(hp_rows) >= 2

    cor_p = require_repo_file("results/v2_m3_cellanova_ms_gse137143_corroboration.tsv", "V2-M3")
    cor_cols, cor_rows = read_tsv(cor_p)
    assert_required_columns(
        cor_cols,
        [
            "ms_cohort_scope",
            "cell_type_matched",
            "gse137143_cell_type",
            "method",
            "n_shared_genes",
            "logfc_spearman_vs_gse137143",
            "top_de_direction_agreement",
            "ifn_direction_agreement",
            "used_for_tuning",
        ],
        cor_p.name,
    )
    assert len(cor_rows) >= 3
    for r in cor_rows:
        assert not parse_bool_str(r["used_for_tuning"]), (
            "GSE137143 must NEVER be used for CellANOVA hyperparameter tuning: {}".format(r)
        )


def test_v2_no_cellanova_output_fed_to_edger_or_gsva():
    for rel in (
        "R/v2_m1_gse137143_de_pathway.R",
        "R/v2_m2_ms_fine_de_pathway.R",
        "R/v2_m4_gsva.R",
        "R/v2_m5_decoupler_networks.R",
    ):
        p = REPO_ROOT / rel
        if not p.exists():
            continue
        lines_no_cmt = [re.sub(r"#.*$", "", ln) for ln in p.read_text(encoding="utf-8").splitlines()]
        txt = "\n".join(lines_no_cmt)
        assert "cellanova" not in txt.lower() and "harmony" not in txt.lower(), (
            "{} must never read or pass CellANOVA/Harmony outputs to DE/GSVA/decoupleR".format(rel)
        )


def test_v2_m4_gsva_contracts_and_within_cohort_standardization():
    prov_p = require_repo_file("results/v2_m4_gsva_geneset_provenance.tsv", "V2-M4")
    p_cols, p_rows = read_tsv(prov_p)
    assert_required_columns(
        p_cols,
        [
            "pathway_id",
            "collection",
            "msigdb_version",
            "min_size",
            "n_genes_defined",
            "n_genes_covid_pb",
            "n_genes_ms_pb",
            "n_genes_gse137143_cd4",
            "n_genes_gse137143_cd8",
            "n_genes_gse137143_cd14",
            "prioritized_axis",
        ],
        prov_p.name,
    )
    assert len(p_rows) >= 71
    pw_ids = {r["pathway_id"].strip() for r in p_rows}
    assert "REACTOME_NEDDYLATION" in pw_ids
    for r in p_rows:
        assert int(r["min_size"]) == 10, "Pinned GSVA minSize must be 10: {}".format(r)

    sc_p = require_repo_file("results/v2_m4_gsva_donor_scores.tsv", "V2-M4")
    sc_cols, sc_rows = read_tsv(sc_p)
    assert_required_columns(
        sc_cols,
        ["dataset", "cohort_scope", "cell_type", "donor_id", "group", "pathway_id", "gsva_score"],
        sc_p.name,
    )
    assert len(sc_rows) >= 100
    for r in sc_rows[:500]:
        val = float(r["gsva_score"])
        assert -1.00001 <= val <= 1.00001

    eff_p = require_repo_file("results/v2_m4_gsva_disease_effects.tsv", "V2-M4")
    e_cols, e_rows = read_tsv(eff_p)
    assert_required_columns(
        e_cols,
        [
            "dataset",
            "cohort_scope",
            "cell_type",
            "pathway_id",
            "n_cases",
            "n_controls",
            "n_genes_used",
            "design_formula",
            "raw_diff_mean",
            "std_effect",
            "std_se",
            "ci_low_95",
            "ci_high_95",
            "lm_t",
            "lm_p",
            "lm_fdr",
            "wilcox_p",
            "wilcox_fdr",
        ],
        eff_p.name,
    )
    assert len(e_rows) >= 200
    for r in e_rows[:1000]:
        est = parse_float_or_none(r["std_effect"])
        lo = parse_float_or_none(r["ci_low_95"])
        hi = parse_float_or_none(r["ci_high_95"])
        fdr = parse_float_or_none(r["lm_fdr"])
        if est is not None and lo is not None and hi is not None:
            assert lo <= est + 1e-10 and est <= hi + 1e-10
        if fdr is not None:
            assert 0.0 <= fdr <= 1.0

    cc_p = require_repo_file("results/v2_m4_gsva_cross_cohort_concordance.tsv", "V2-M4")
    cc_cols, cc_rows = read_tsv(cc_p)
    assert_required_columns(
        cc_cols,
        [
            "comparison_pair",
            "cell_type_a",
            "cell_type_b",
            "n_pathways",
            "spearman_std_effect",
            "directional_agreement_rate",
            "n_concordant_fdr05",
            "n_discordant_fdr05",
            "independence_status",
        ],
        cc_p.name,
    )
    assert len(cc_rows) >= 3
    for r in cc_rows:
        assert r["independence_status"].strip() in (
            "same_cohort_complementary",
            "independent_cohort",
        )
        rho = float(r["spearman_std_effect"])
        agr = float(r["directional_agreement_rate"])
        assert -1.0 <= rho <= 1.0
        assert 0.0 <= agr <= 1.0

    mm_p = require_repo_file("results/v2_m4_gsva_multimethod_comparison.tsv", "V2-M4")
    mm_cols, mm_rows = read_tsv(mm_p)
    assert_required_columns(
        mm_cols,
        [
            "dataset",
            "cohort_scope",
            "cell_type",
            "pathway_or_axis",
            "gsva_std_effect",
            "gsva_fdr",
            "fgsea_nes",
            "fgsea_padj",
            "camera_emp_dir",
            "camera_emp_fdr",
            "singscore_adj_est",
            "singscore_adj_fdr",
            "ucell_adj_est",
            "ucell_adj_fdr",
            "agreement_class",
            "independence_note",
        ],
        mm_p.name,
    )
    assert len(mm_rows) >= 10


def test_v2_m5_progeny_collectri_and_network_contracts():
    ps_p = require_repo_file("results/v2_m5_progeny_donor_scores.tsv", "V2-M5")
    ps_cols, ps_rows = read_tsv(ps_p)
    assert_required_columns(
        ps_cols,
        [
            "dataset",
            "cohort_scope",
            "cell_type",
            "donor_id",
            "group",
            "pathway",
            "progeny_score",
            "resource_version",
            "top_n_targets",
        ],
        ps_p.name,
    )
    assert len(ps_rows) >= 100
    assert len({r["pathway"].strip() for r in ps_rows}) == 14
    for r in ps_rows[:200]:
        assert int(r["top_n_targets"]) == 500

    pe_p = require_repo_file("results/v2_m5_progeny_disease_effects.tsv", "V2-M5")
    pe_cols, pe_rows = read_tsv(pe_p)
    assert_required_columns(
        pe_cols,
        [
            "dataset",
            "cohort_scope",
            "cell_type",
            "pathway",
            "n_cases",
            "n_controls",
            "n_targets_covered",
            "design_formula",
            "std_effect",
            "ci_low_95",
            "ci_high_95",
            "lm_p",
            "lm_fdr",
            "resource_version",
        ],
        pe_p.name,
    )
    assert len(pe_rows) >= 50
    for r in pe_rows:
        assert int(r["n_targets_covered"]) >= 5
        est = parse_float_or_none(r["std_effect"])
        lo = parse_float_or_none(r["ci_low_95"])
        hi = parse_float_or_none(r["ci_high_95"])
        fdr = parse_float_or_none(r["lm_fdr"])
        if est is not None and lo is not None and hi is not None:
            assert lo <= est + 1e-10 and est <= hi + 1e-10
        if fdr is not None:
            assert 0.0 <= fdr <= 1.0

    ct_p = require_repo_file("results/v2_m5_collectri_tf_activities.tsv", "V2-M5")
    ct_cols, ct_rows = read_tsv(ct_p)
    assert_required_columns(
        ct_cols,
        [
            "dataset",
            "cohort_scope",
            "cell_type",
            "tf_name",
            "tf_family",
            "inference_mode",
            "n_cases",
            "n_controls",
            "n_targets_covered",
            "std_effect_or_score",
            "ci_low_95",
            "ci_high_95",
            "pval",
            "fdr",
            "tf_mrna_logfc",
            "tf_mrna_fdr",
            "resource_version",
        ],
        ct_p.name,
    )
    assert len(ct_rows) >= 100
    modes = {r["inference_mode"].strip() for r in ct_rows}
    assert "donor_ulm" in modes
    assert "de_stat_ulm_complementary" in modes
    for r in ct_rows[:2000]:
        assert int(r["n_targets_covered"]) >= 5
        mode = r["inference_mode"].strip()
        est = parse_float_or_none(r["std_effect_or_score"])
        lo = parse_float_or_none(r["ci_low_95"])
        hi = parse_float_or_none(r["ci_high_95"])
        if mode == "donor_ulm" and est is not None and lo is not None and hi is not None:
            assert lo <= est + 1e-10 and est <= hi + 1e-10
        elif mode == "de_stat_ulm_complementary":
            assert lo is None and hi is None
        fdr = parse_float_or_none(r["fdr"])
        if fdr is not None:
            assert 0.0 <= fdr <= 1.0

    cs_p = require_repo_file("results/v2_m5_collectri_summary.tsv", "V2-M5")
    cs_cols, cs_rows = read_tsv(cs_p)
    assert_required_columns(
        cs_cols,
        [
            "tf_name",
            "tf_family",
            "n_contexts_tested",
            "n_contexts_fdr05",
            "covid_whole_std_effect",
            "covid_whole_fdr",
            "ms_primary_whole_std_effect",
            "ms_primary_whole_fdr",
            "gse137143_cd4_std_effect",
            "gse137143_cd4_fdr",
            "gse137143_cd8_std_effect",
            "gse137143_cd8_fdr",
            "gse137143_cd14_std_effect",
            "gse137143_cd14_fdr",
            "cross_context_pattern",
        ],
        cs_p.name,
    )
    assert len(cs_rows) >= 50

    nd_p = require_repo_file("results/v2_m5_regulatory_network_nodes.tsv", "V2-M5")
    nd_cols, nd_rows = read_tsv(nd_p)
    assert_required_columns(
        nd_cols,
        [
            "program_name",
            "node_id",
            "node_type",
            "covid_whole_logfc",
            "ms_primary_whole_logfc",
            "gse137143_cd4_logfc",
            "gse137143_cd8_logfc",
            "gse137143_cd14_logfc",
            "inferred_tf_activity_covid",
            "inferred_tf_activity_ms",
            "inferred_tf_activity_gse137143_cd4",
            "inferred_tf_activity_gse137143_cd8",
            "inferred_tf_activity_gse137143_cd14",
            "selection_criterion",
        ],
        nd_p.name,
    )
    assert len(nd_rows) >= 10
    node_keys = set()
    for r in nd_rows:
        assert r["node_type"].strip() in ("TF", "Target")
        node_keys.add((r["program_name"].strip(), r["node_id"].strip()))

    ed_p = require_repo_file("results/v2_m5_regulatory_network_edges.tsv", "V2-M5")
    ed_cols, ed_rows = read_tsv(ed_p)
    assert_required_columns(
        ed_cols,
        [
            "program_name",
            "source_tf",
            "target_gene",
            "mor",
            "weight",
            "resource_version",
            "edge_provenance",
            "target_logfc_covid",
            "target_logfc_ms_sc",
            "target_logfc_ms_bulk_cd4",
            "target_logfc_ms_bulk_cd8",
            "target_logfc_ms_bulk_cd14",
        ],
        ed_p.name,
    )
    assert len(ed_rows) >= 10
    for r in ed_rows:
        assert r["mor"].strip() in ("1", "-1")
        assert not is_na_str(r["edge_provenance"])
        assert not is_na_str(r["resource_version"])
        prog = r["program_name"].strip()
        assert (prog, r["source_tf"].strip()) in node_keys, (
            "Edge source_tf missing from nodes table: {}".format(r)
        )
        assert (prog, r["target_gene"].strip()) in node_keys, (
            "Edge target_gene missing from nodes table: {}".format(r)
        )

    syn_p = require_repo_file("results/v2_m5_pathway_tf_synthesis.tsv", "V2-M5")
    syn_cols, syn_rows = read_tsv(syn_p)
    assert_required_columns(
        syn_cols,
        [
            "axis_or_program",
            "gsva_summary",
            "progeny_summary",
            "collectri_summary",
            "de_gsea_camera_summary",
            "convergence_status",
            "contradictions_or_caveats",
        ],
        syn_p.name,
    )
    assert len(syn_rows) >= 4
