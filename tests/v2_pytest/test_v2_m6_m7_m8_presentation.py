import re
import subprocess
import pytest

from conftest import (
    REPO_ROOT,
    assert_required_columns,
    parse_float_or_none,
    read_tsv,
    require_repo_file,
)

FIVE_TIERS = {
    "Tier_1_Independently_Corroborated",
    "Tier_2_Donor_Level_Complementary",
    "Tier_3_Method_Dependent",
    "Tier_4_Preliminary",
    "Tier_5_Unsupported_Inconclusive",
}


def _extract_prose_from_qmd(qmd_text: str) -> str:
    # Strip YAML frontmatter
    txt = re.sub(r"\A---\s*\n.*?\n---\s*\n", "", qmd_text, flags=re.DOTALL)
    # Strip HTML comments
    txt = re.sub(r"<!--.*?-->", "", txt, flags=re.DOTALL)
    # Strip fenced code blocks (```{r} ... ``` or ``` ... ```)
    txt = re.sub(r"```.*?```", "", txt, flags=re.DOTALL)
    # Strip inline R / Python expressions (`r ...` or `python ...`)
    txt = re.sub(r"`(?:r|python)\s+[^`]+`", "", txt)
    # Strip inline code spans (`...`)? Keep check: coding variables shouldn't appear in prose even backticked!
    # Keep markdown image/link alt text while stripping target path/URL
    txt = re.sub(r"!\[([^\]]*)\]\([^)]+\)", r"\1", txt)
    txt = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", txt)
    # Strip LaTeX display and inline math so math subscripts like $K_{\text{parent}}$ are allowed
    txt = re.sub(r"\$\$.*?\$\$", " ", txt, flags=re.DOTALL)
    txt = re.sub(r"\$[^$\n]+\$", " ", txt)
    return txt


def test_v2_m6_ms_cross_modality_replication_and_arhgef25():
    gr_p = require_repo_file("results/v2_m6_ms_cross_modality_gene_replication.tsv", "V2-M6")
    gr_cols, gr_rows = read_tsv(gr_p)
    assert_required_columns(
        gr_cols,
        [
            "matched_cell_type",
            "gse144744_scope",
            "replication_tier",
            "n_common_eligible_genes",
            "spearman_logfc_all",
            "directional_agreement_all",
            "candidate_definition_cohort",
            "candidate_rule",
            "n_candidates_tested",
            "n_replicated_same_dir_bh05",
            "n_replicated_same_dir_nom05",
            "replicated_genes_list",
            "notes",
        ],
        gr_p.name,
    )
    assert len(gr_rows) >= 6

    valid_tiers = {"primary_fdr05", "exploratory_top50_p05", "exploratory_top50"}
    disc_cohorts = set()
    for r in gr_rows:
        tier = r["replication_tier"].strip().lower()
        assert tier in valid_tiers, "Unexpected replication_tier: {}".format(r["replication_tier"])
        n_cand = int(r["n_candidates_tested"])
        n_bh = int(r["n_replicated_same_dir_bh05"])
        n_nom = int(r["n_replicated_same_dir_nom05"])
        assert 0 <= n_bh <= n_nom <= n_cand
        if "exploratory" in tier:
            assert n_cand <= 50, "Exploratory tier must test <= 50 candidates: {}".format(r)
        disc_cohorts.add(r["candidate_definition_cohort"].strip())

    assert any("144744" in c for c in disc_cohorts), "Missing GSE144744 -> GSE137143 direction"
    assert any("137143" in c for c in disc_cohorts), "Missing GSE137143 -> GSE144744 direction"

    pr_p = require_repo_file("results/v2_m6_ms_cross_modality_pathway_replication.tsv", "V2-M6")
    pr_cols, pr_rows = read_tsv(pr_p)
    assert_required_columns(
        pr_cols,
        [
            "matched_cell_type",
            "gse144744_scope",
            "method",
            "n_common_features",
            "spearman_effect",
            "directional_agreement",
            "n_both_fdr05_same_dir",
            "n_both_fdr05_opp_dir",
            "top_concordant_features",
        ],
        pr_p.name,
    )
    assert len(pr_rows) >= 12
    methods_seen = {r["method"].strip() for r in pr_rows}
    assert {"GSEA", "CAMERA", "GSVA", "PROGENy", "CollecTRI"}.issubset(methods_seen)
    for r in pr_rows:
        rho = parse_float_or_none(r["spearman_effect"])
        agr = parse_float_or_none(r["directional_agreement"])
        if rho is not None:
            assert -1.0 <= rho <= 1.0
        if agr is not None:
            assert 0.0 <= agr <= 1.0

    ar_p = require_repo_file("results/v2_m6_arhgef25_replication_check.tsv", "V2-M6")
    ar_cols, ar_rows = read_tsv(ar_p)
    assert_required_columns(
        ar_cols,
        [
            "dataset",
            "cell_type_or_compartment",
            "quantification",
            "n_cases",
            "n_controls",
            "n_nonzero_cases",
            "n_nonzero_controls",
            "passed_filterByExpr",
            "logFC",
            "PValue",
            "FDR",
            "interpretation",
        ],
        ar_p.name,
    )
    assert len(ar_rows) >= 4
    ar_ds = " ".join(r["dataset"] for r in ar_rows)
    assert "144744" in ar_ds and "137143" in ar_ds


def test_v2_m6_five_tier_synthesis_and_no_disease_specific_labels():
    ft_p = require_repo_file("results/v2_m6_five_tier_evidence_synthesis.tsv", "V2-M6")
    ft_cols, ft_rows = read_tsv(ft_p)
    assert_required_columns(
        ft_cols,
        [
            "finding_id",
            "biological_program",
            "disease_context",
            "evidence_tier",
            "supporting_cohorts",
            "supporting_methods",
            "discordant_or_null_methods",
            "effect_summary",
            "uncertainty_and_caveats",
        ],
        ft_p.name,
    )
    assert len(ft_rows) >= 6
    for r in ft_rows:
        tier = r["evidence_tier"].strip()
        assert tier in FIVE_TIERS, "Invalid 5-tier classification {!r}".format(tier)
        row_txt = " ".join(r.values())
        assert "COVID_Specific" not in row_txt and "MS_Specific" not in row_txt

    cv_p = require_repo_file("results/v2_m6_covid_vs_ms_synthesis.tsv", "V2-M6")
    cv_cols, cv_rows = read_tsv(cv_p)
    assert_required_columns(
        cv_cols,
        [
            "biological_axis",
            "covid_effect_summary",
            "ms_sc_effect_summary",
            "ms_bulk_effect_summary",
            "four_way_or_tier_status",
            "interpretive_guardrail",
        ],
        cv_p.name,
    )
    assert len(cv_rows) >= 5
    for r in cv_rows:
        row_txt = " ".join(r.values())
        assert "COVID_Specific" not in row_txt and "MS_Specific" not in row_txt


def test_v2_m7_figures_and_reports_exist_and_page_count():
    require_repo_file("report/v2_executive_brief.qmd", "V2-M7")
    require_repo_file("report/v2_executive_brief.html", "V2-M7")
    brief_pdf = require_repo_file("report/v2_executive_brief.pdf", "V2-M7")
    require_repo_file("report/v2_report.qmd", "V2-M7")
    require_repo_file("report/v2_report.html", "V2-M7")
    report_pdf = require_repo_file("report/v2_report.pdf", "V2-M7")
    require_repo_file("report/v2_header.tex", "V2-M7")
    require_repo_file("report/v2_references.bib", "V2-M7")

    for doc in (
        brief_pdf,
        report_pdf,
        REPO_ROOT / "report" / "v2_executive_brief.html",
        REPO_ROOT / "report" / "v2_report.html",
    ):
        assert doc.stat().st_size > 5000, "Rendered V2 report file unexpectedly small: {}".format(doc)

    # Executive brief PDF page count MUST be 2..4 pages
    res = subprocess.run(
        ["pdfinfo", str(brief_pdf)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    assert res.returncode == 0, "pdfinfo failed on {}: {}".format(brief_pdf, res.stderr)
    m = re.search(r"^Pages:\s+(\d+)", res.stdout, flags=re.MULTILINE)
    assert m is not None, "Could not parse page count from pdfinfo output"
    pages = int(m.group(1))
    assert 2 <= pages <= 4, "v2_executive_brief.pdf must be 2-4 pages, got {}".format(pages)

    # Main figures: PDF + SVG + PNG, non-empty
    required_main_figs = [
        "fig1_v2_study_design_three_cohorts",
        "fig2_v2_cellular_responses_ms_fine",
        "fig3_v2_ms_cross_modality_replication",
        "fig4_v2_pathway_landscapes_gsva_progeny",
        "fig5_v2_cross_cohort_replicability_ucell",
        "fig7_v2_tf_activity_regulatory_networks",
    ]
    for stem in required_main_figs:
        for ext in ("pdf", "svg", "png"):
            fp = require_repo_file("figures/v2_main/{}.{}".format(stem, ext), "V2-M7")
            assert fp.stat().st_size > 1000, "V2 main figure empty/too small: {}".format(fp)

    # fig6 can be in figures/v2_main/ OR moved to figures/v2_supplementary/cellanova/
    fig6_main = REPO_ROOT / "figures" / "v2_main" / "fig6_v2_cellanova_recovery_evaluation.pdf"
    if fig6_main.exists():
        for ext in ("pdf", "svg", "png"):
            fp = require_repo_file("figures/v2_main/fig6_v2_cellanova_recovery_evaluation.{}".format(ext), "V2-M7")
            assert fp.stat().st_size > 1000
    else:
        cellanova_supp = REPO_ROOT / "figures" / "v2_supplementary" / "cellanova"
        assert cellanova_supp.exists() and any(
            p.is_file() and p.suffix.lower() == ".pdf" and p.stat().st_size > 1000
            for p in cellanova_supp.iterdir()
        ), "CellANOVA figure must exist in figures/v2_main/ or figures/v2_supplementary/cellanova/"

    # Supplementary figures: zero flat files in figures/ or figures/v2_supplementary/
    figs_root = REPO_ROOT / "figures"
    flat_root = [
        p for p in figs_root.iterdir()
        if p.is_file() and p.suffix.lower() in (".pdf", ".svg", ".png")
    ]
    assert not flat_root, "Flat figures directly under figures/: {}".format([p.name for p in flat_root])

    supp_dir = figs_root / "v2_supplementary"
    assert supp_dir.exists() and supp_dir.is_dir(), "Missing figures/v2_supplementary/"
    flat_supp = [
        p for p in supp_dir.iterdir()
        if p.is_file() and p.suffix.lower() in (".pdf", ".svg", ".png")
    ]
    assert not flat_supp, (
        "Flat figure files found directly under figures/v2_supplementary/ (must be in <topic>/): {}".format(
            [p.name for p in flat_supp]
        )
    )
    topic_dirs = [d for d in supp_dir.iterdir() if d.is_dir()]
    assert len(topic_dirs) >= 3, "Expected organized topic subdirectories under figures/v2_supplementary/"
    for td in topic_dirs:
        figs_in_topic = [
            p for p in td.iterdir()
            if p.is_file() and p.suffix.lower() in (".pdf", ".svg", ".png")
        ]
        assert figs_in_topic, "Empty supplementary topic directory: {}".format(td.name)
        for fp in figs_in_topic:
            assert fp.stat().st_size > 1000, "Supplementary figure unexpectedly small: {}".format(fp)


def test_v2_m7_m8_strict_prose_hygiene_and_v1_doc_preservation():
    brief_qmd = require_repo_file("report/v2_executive_brief.qmd", "V2-M7")
    report_qmd = require_repo_file("report/v2_report.qmd", "V2-M7")

    banned_case_sensitive = [
        r"\bM[0-8][a-d]?\b",
        r"\bR(?:10|[1-9])\b",
        r"\b(?:PASS|FAIL|WARN)\b",
        r"\b(?:MS1|MS2|HI1|HI2|HI3|MS1_nat|CD4_T|CD8_T|Classical_Mono|Nonclassical_Mono|Other_PBMC)\b",
        r"\b(?:COVID_Specific|MS_Specific)\b",
    ]
    banned_case_insensitive = [
        r"\bV2[-_]M[0-8]\b",
        r"\b(?:gate|worker|judge|orchestrator|teamwork|dartfs|discovery8|polaris8)\b",
        r"(?:COVID-19|SARS-CoV-2|interferon|infection|MS|multiple sclerosis|inflammation)\s+drives\b",
        r"\bdrives\s+(?:expression|activation|pathology|disease|inflammation|response)\b",
    ]
    file_path_re = re.compile(
        r"(?:results|figures|report|python|R|slurm|envs|logs|tests)/[A-Za-z0-9_./-]+|"
        r"\b[A-Za-z0-9_.-]+\.(?:tsv|csv|rds|h5ad|qmd|py|sbatch|R)\b"
    )
    underscore_ident_re = re.compile(r"\b[A-Za-z0-9]+_[A-Za-z0-9_]+\b")

    for name, qmd_path in (
        ("v2_executive_brief.qmd", brief_qmd),
        ("v2_report.qmd", report_qmd),
    ):
        prose = _extract_prose_from_qmd(qmd_path.read_text(encoding="utf-8"))
        assert len(prose.strip()) > 500, "{} prose unexpectedly short".format(name)

        for pat in banned_case_sensitive:
            m = re.search(pat, prose)
            assert m is None, "{} prose contains banned term {!r} matching {!r}".format(
                name, m.group(0), pat
            )
        for pat in banned_case_insensitive:
            m = re.search(pat, prose, flags=re.IGNORECASE)
            assert m is None, "{} prose contains banned term/phrasing {!r} matching {!r}".format(
                name, m.group(0), pat
            )
        m_fp = file_path_re.search(prose)
        assert m_fp is None, "{} prose contains file path or script name {!r}".format(
            name, m_fp.group(0)
        )
        m_us = underscore_ident_re.search(prose)
        assert m_us is None, "{} prose contains underscore identifier {!r}".format(
            name, m_us.group(0)
        )
        assert re.search(r"Figure\s+[0-9]+:\s*Figure\s+[0-9]+", prose) is None, (
            "{} contains duplicate Figure X: Figure X caption".format(name)
        )

    # Verify V2-M8 documentation preserves V1 test expectations ("MetaNeighbor", "CAMERA")
    for doc_name in ("README.md", "AUDIT.md"):
        doc_p = require_repo_file(doc_name, "V2-M8")
        txt = doc_p.read_text(encoding="utf-8")
        assert "MetaNeighbor" in txt, "{} must preserve MetaNeighbor coverage".format(doc_name)
        assert "CAMERA" in txt, "{} must preserve CAMERA coverage".format(doc_name)
