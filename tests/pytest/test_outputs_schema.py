import re
import subprocess
from pathlib import Path
import pytest

from conftest import REPO_ROOT, highest_present_milestone, read_tsv, require_repo_file

PROHIBITED_TRACKED_EXTS = (
    ".h5ad",
    ".h5",
    ".hdf5",
    ".rds",
    ".rdata",
    ".loom",
    ".mtx",
    ".tar.gz",
    ".tgz",
    ".zip",
    ".gz",
    ".parquet",
    ".feather",
    ".arrow",
)

MAX_TRACKED_BYTES = 25 * 1024 * 1024  # 25 MB hard ceiling


def _git_output(args):
    res = subprocess.run(
        ["git"] + args,
        cwd=str(REPO_ROOT),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    return res.returncode, res.stdout, res.stderr


def test_git_protocol_precedence_and_file_sizes():
    rc, tracked_out, err = _git_output(["ls-files", "-z"])
    if rc != 0:
        pytest.skip("Not a git repository or git unavailable: {}".format(err))

    tracked_files = [f for f in tracked_out.split("\0") if f]
    if not tracked_files:
        pytest.skip("No committed/tracked files yet (pending M0a commit)")

    # 1. File size and prohibited extension guard across all tracked files
    for rel in tracked_files:
        low = rel.lower()
        assert not any(low.endswith(ext) for ext in PROHIBITED_TRACKED_EXTS), (
            "Prohibited binary/matrix extension tracked in Git: {}".format(rel)
        )
        full = REPO_ROOT / rel
        if full.exists():
            size = full.stat().st_size
            assert size < MAX_TRACKED_BYTES, (
                "Tracked file exceeds 25 MB limit ({} bytes): {}".format(size, rel)
            )

    # 2. Check commit chronology: PROTOCOL.md must be committed BEFORE any DE scripts/results
    rc_log, log_out, _ = _git_output(["log", "--reverse", "--pretty=format:__COMMIT__%H", "--name-only"])
    if rc_log != 0 or not log_out.strip():
        pytest.skip("No commits in git history yet")

    commits = []
    cur = None
    for line in log_out.splitlines():
        if line.startswith("__COMMIT__"):
            cur = {"hash": line[len("__COMMIT__"):], "files": []}
            commits.append(cur)
        elif line.strip() and cur is not None:
            cur["files"].append(line.strip())

    protocol_commit_idx = None
    first_de_commit_idx = None
    de_pattern = re.compile(
        r"(^R/m1_de\.R$|^R/m2_composition_de\.R$|^R/m4_cross_disease\.R$|^results/m1_de_|^results/m2_celltype_de_|^results/m4_)"
    )

    for idx, c in enumerate(commits):
        if "PROTOCOL.md" in c["files"] and protocol_commit_idx is None:
            protocol_commit_idx = idx
        if any(de_pattern.search(f) for f in c["files"]) and first_de_commit_idx is None:
            first_de_commit_idx = idx

    if first_de_commit_idx is not None:
        assert protocol_commit_idx is not None, (
            "DE files committed without PROTOCOL.md in Git history"
        )
        assert protocol_commit_idx < first_de_commit_idx, (
            "PROTOCOL.md (commit idx {}) must strictly precede first DE commit (idx {})".format(
                protocol_commit_idx, first_de_commit_idx
            )
        )

    # 3. Verify PROTOCOL.md covers M3B/M3C/M3D amendment
    proto_path = REPO_ROOT / "PROTOCOL.md"
    if proto_path.exists():
        proto_txt = proto_path.read_text(encoding="utf-8")
        assert "M3B" in proto_txt and "M3C" in proto_txt, (
            "PROTOCOL.md must document the M3B/M3C additive amendment"
        )
        assert "M3D" in proto_txt, (
            "PROTOCOL.md must document optional M3D status"
        )


def test_execution_summary_slurm_jobs():
    import os

    path = require_repo_file("logs/execution_summary.tsv", "M5")
    cols, rows = read_tsv(path)
    required = [
        "job_id",
        "milestone",
        "dataset",
        "script",
        "partition",
        "cpus",
        "req_mem_gb",
        "max_rss_gb",
        "elapsed",
        "wall_seconds",
        "exit_code",
        "state",
        "timestamp_utc",
    ]
    for col in required:
        assert col in cols, "Missing column {} in logs/execution_summary.tsv".format(col)

    strict = os.environ.get("COMP_IMMUNO_STRICT", "0") == "1"
    if not strict and highest_present_milestone() < 5 and len(rows) < 6:
        pytest.skip(
            "logs/execution_summary.tsv has {} row(s); full M0-M5 check deferred until M5".format(
                len(rows)
            )
        )

    assert len(rows) >= 6, "Expected Slurm execution rows spanning M0–M5"

    milestones_seen = set()
    for row in rows:
        assert row["job_id"].strip() not in ("", "NA"), "Missing Slurm job_id"
        assert row["partition"].strip() == "standard", (
            "Unexpected Slurm partition: {}".format(row["partition"])
        )
        assert int(row["cpus"]) >= 1
        assert float(row["req_mem_gb"]) > 0
        assert float(row["wall_seconds"]) >= 0
        assert row["exit_code"].strip().startswith("0"), (
            "Non-zero exit code in execution_summary.tsv: {}".format(row)
        )
        state = row["state"].strip().upper()
        assert "COMPLETED" in state or "RUNNING" in state, (
            "Unexpected Slurm state: {}".format(row)
        )
        ms = row["milestone"].strip().upper()
        for m in ("M0", "M1", "M2", "M3", "M4", "M5"):
            if ms.startswith(m):
                milestones_seen.add(m)

    for required_ms in ("M0", "M1", "M2", "M3", "M4", "M5"):
        assert required_ms in milestones_seen, (
            "logs/execution_summary.tsv missing Slurm records for {}".format(required_ms)
        )


def test_environment_specs_exist():
    """Verify uv Python specs (pyproject.toml, uv.lock) and R/Quarto Conda/renv lockfiles exist."""
    for rel in ("pyproject.toml", "uv.lock", "envs/environment.yml", "envs/renv.lock"):
        p = require_repo_file(rel, "M0")
        assert p.stat().st_size > 0, "Environment spec file is empty: {}".format(rel)


def test_figures_report_and_audit_exist():
    # Require M5/M6 hierarchical figures (figures/main/ + figures/supplementary/<topic>/ + figures/archive_v1/),
    # Quarto HTML/PDF (executive brief & full report), README.md, AUDIT.md, and M6 remediation tables
    require_repo_file("report/report.html", "M5")
    require_repo_file("report/report.pdf", "M5")
    require_repo_file("report/report.qmd", "M5")
    require_repo_file("report/executive_brief.html", "M5")
    require_repo_file("report/executive_brief.pdf", "M5")
    require_repo_file("report/executive_brief.qmd", "M5")
    require_repo_file("report/references.bib", "M5")
    require_repo_file("figures/archive_v1/README.md", "M5")

    figures_dir = REPO_ROOT / "figures"
    if figures_dir.exists():
        flat_figs = [
            p for p in figures_dir.iterdir()
            if p.is_file() and p.suffix.lower() in (".pdf", ".svg", ".png")
        ]
        assert not flat_figs, (
            "Flat figure files found directly under figures/ (must be under figures/main/ or figures/supplementary/<topic>/): {}".format(
                [p.name for p in flat_figs]
            )
        )
        supp_dir = figures_dir / "supplementary"
        if supp_dir.exists():
            flat_supp = [
                p for p in supp_dir.iterdir()
                if p.is_file() and p.suffix.lower() in (".pdf", ".svg", ".png")
            ]
            assert not flat_supp, (
                "Flat figure files found directly under figures/supplementary/ (must be under figures/supplementary/<topic>/): {}".format(
                    [p.name for p in flat_supp]
                )
            )

    expected_figs = [
        "fig1_study_design_cohorts",
        "fig2_global_celltype_responses",
        "fig3_pathways_sensitivity",
        "fig4_reference_mapping_replicability",
        "fig5_cellular_signature_heterogeneity",
    ]
    for stem in expected_figs:
        for ext in ("pdf", "svg", "png"):
            fig_path = require_repo_file("figures/main/{}.{}".format(stem, ext), "M5")
            assert fig_path.stat().st_size > 1000, (
                "Figure file unexpectedly small/empty: {}".format(fig_path)
            )

    m6_tables = [
        "results/m6_sdrf_sample_audit.tsv",
        "results/m6_camera_whole_pbmc.tsv",
        "results/m6_camera_prioritized_summary.tsv",
        "results/m6_ms_matched_stratum_audit.tsv",
        "results/m6_additional_sensitivity_models.tsv",
        "results/m6_additional_sensitivity_summary.tsv",
        "results/m6_additional_sensitivity_pathways.tsv",
        "results/m6_arhgef25_donor_profile.tsv",
        "results/m6_arhgef25_influence.tsv",
        "results/m6_signature_adjusted_models.tsv",
        "results/m6_m3b_donor_uncertainty.tsv",
        "results/m6_m3b_other_pbmc_routing.tsv",
    ]
    for tbl in m6_tables:
        p = require_repo_file(tbl, "M5")
        assert p.stat().st_size > 50, "M6 remediation table unexpectedly small: {}".format(tbl)

    for doc_name in (
        "report/report.html",
        "report/report.pdf",
        "report/executive_brief.html",
        "report/executive_brief.pdf",
    ):
        p = REPO_ROOT / doc_name
        assert p.stat().st_size > 5000, "{} is unexpectedly small".format(doc_name)

    readme = require_repo_file("README.md", "M5").read_text(encoding="utf-8")
    audit = require_repo_file("AUDIT.md", "M5").read_text(encoding="utf-8")
    qmd = (REPO_ROOT / "report" / "report.qmd").read_text(encoding="utf-8")

    for name, txt in (("README.md", readme), ("AUDIT.md", audit), ("report.qmd", qmd)):
        assert "MetaNeighbor" in txt, "{} must cover MetaNeighbor replicability".format(name)
        assert "CAMERA" in txt, "{} must cover correlation-aware CAMERA sensitivity".format(name)


def test_scientific_language_and_presentation_hygiene():
    """Guard against banned causal wording, internal jargon in brief, duplicate captions, and known numeric typos."""
    brief = require_repo_file("report/executive_brief.qmd", "M5").read_text(encoding="utf-8")
    report = require_repo_file("report/report.qmd", "M5").read_text(encoding="utf-8")
    readme = require_repo_file("README.md", "M5").read_text(encoding="utf-8")

    # 1. Executive brief must be free of internal milestone, agent, and host-specific HPC jargon
    # Strip R code chunks so internal file paths like m6_*.tsv aren't flagged while prose stays spotless
    brief_prose = re.sub(r"```\{r.*?```", "", brief, flags=re.DOTALL)
    for pat in (r"\bM[0-6][a-d]?\b", r"\bM3[BCD]\b", r"\bteamwork\b", r"\bdartfs\b", r"\bdiscovery8\b", r"\bpolaris8\b"):
        assert re.search(pat, brief_prose, flags=re.IGNORECASE) is None, (
            "Executive brief prose contains internal/HPC jargon matching {!r}".format(pat)
        )

    # 2. Cross-document scientific language & consistency guardrails
    for name, txt in (("executive_brief.qmd", brief_prose), ("report.qmd", report), ("README.md", readme)):
        assert "94.1%–94.7%" not in txt and "94.1–94.7%" not in txt, (
            "{} contains inaccurate mapping range 94.1-94.7% (must be 93.5-94.7%)".format(name)
        )
        assert "66 donors excluded" not in txt, (
            "{} contains unreconciled '66 donors excluded' string".format(name)
        )
        assert re.search(r"Figure\s+[0-9]+:\s*Figure\s+[0-9]+", txt) is None, (
            "{} contains duplicate Figure X: Figure X caption".format(name)
        )
        assert re.search(r"(COVID-19|interferon|infection)\s+drives\b", txt, flags=re.IGNORECASE) is None, (
            "{} contains causal 'drives' phrasing".format(name)
        )
