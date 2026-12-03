import os
import re
import subprocess
import pytest

from conftest import (
    REPO_ROOT,
    assert_required_columns,
    highest_present_milestone,
    parse_bool_str,
    read_tsv,
    require_repo_file,
)

V1_RELEASE_COMMIT = "a2b4f3182d58f6cddba71ae96c135de4da42e57e"
MAX_TRACKED_BYTES = 25 * 1024 * 1024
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

PROVENANCE_COLS = [
    "dataset",
    "filename",
    "source_url",
    "fallback_used",
    "version_or_release",
    "download_date_utc",
    "bytes",
    "sha256",
    "published_checksum_or_etag",
    "role",
    "local_scratch_path",
]

COHORT_SUMMARY_COLS = [
    "dataset",
    "modality",
    "cohort_arm",
    "group_label",
    "n_donors",
    "n_samples",
    "n_libraries_or_lanes",
    "n_cells_or_profiles_raw",
    "n_cells_or_profiles_eligible",
    "n_female",
    "n_male",
    "age_median",
    "age_iqr",
    "treatment_status",
    "included_in_primary",
    "exclusion_reason",
]

ENV_MANIFEST_COLS = [
    "env_name",
    "env_path",
    "manager",
    "package",
    "version",
    "lockfile_path",
    "verified_utc",
]

SLURM_LOG_COLS = [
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


def _git_output(args):
    res = subprocess.run(
        ["git"] + args,
        cwd=str(REPO_ROOT),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    return res.returncode, res.stdout.strip(), res.stderr.strip()


def test_v2_git_baseline_tag_main_and_file_sizes():
    rc, tracked_out, err = _git_output(["ls-files", "-z"])
    assert rc == 0, "git ls-files failed: {}".format(err)

    tracked_files = [f for f in tracked_out.split("\0") if f]
    assert tracked_files, "Expected tracked files in repository"

    # 1. Zero large or binary/matrix/archive files tracked in Git
    for rel in tracked_files:
        low = rel.lower()
        assert not any(low.endswith(ext) for ext in PROHIBITED_TRACKED_EXTS), (
            "Prohibited binary/matrix/archive extension tracked in Git: {}".format(rel)
        )
        full = REPO_ROOT / rel
        if full.exists():
            size = full.stat().st_size
            assert size < MAX_TRACKED_BYTES, (
                "Tracked file exceeds 25 MB limit ({} bytes): {}".format(size, rel)
            )

    # 2. Preserved V1 branch unchanged (matches origin/v1 and contains no V2 artifacts)
    #    after authorized V2 promotion to main; HEAD must be on 'main' or 'research/immunogenomics-v2'.
    rc_v1, v1_sha, err_v1 = _git_output(["rev-parse", "v1"])
    assert rc_v1 == 0, "Could not resolve preserved 'v1' branch: {}".format(err_v1)
    rc_orig_v1, orig_v1_sha, _ = _git_output(["rev-parse", "origin/v1"])
    if rc_orig_v1 == 0 and orig_v1_sha:
        assert v1_sha == orig_v1_sha, (
            "Branch 'v1' ({}) diverged from 'origin/v1' ({})".format(
                v1_sha, orig_v1_sha
            )
        )
    rc_v1_tree, v1_v2_files, _ = _git_output(
        ["ls-tree", "-r", "--name-only", "v1", "--", "V2_PROTOCOL.md", "results/v2_*"]
    )
    assert rc_v1_tree == 0 and not v1_v2_files.strip(), (
        "V2 files must NEVER be committed or merged into preserved 'v1' branch: {}".format(v1_v2_files)
    )

    rc_head_br, head_branch, _ = _git_output(["rev-parse", "--abbrev-ref", "HEAD"])
    assert rc_head_br == 0 and head_branch in ("main", "research/immunogenomics-v2"), (
        "V2 work must be on 'main' or 'research/immunogenomics-v2', got {!r}".format(head_branch)
    )

    # 3. v1.0-release tag intact at V1_RELEASE_COMMIT and is an ancestor of HEAD
    rc_tag, tag_sha, err_tag = _git_output(["rev-list", "-n", "1", "v1.0-release"])
    assert rc_tag == 0, "Tag 'v1.0-release' missing or unreadable: {}".format(err_tag)
    assert tag_sha == V1_RELEASE_COMMIT, (
        "Tag 'v1.0-release' points to {} instead of {}".format(
            tag_sha, V1_RELEASE_COMMIT
        )
    )
    rc_anc, _, _ = _git_output(["merge-base", "--is-ancestor", "v1.0-release", "HEAD"])
    assert rc_anc == 0, "HEAD must descend from V1 release tag v1.0-release"


def test_v2_protocol_precedence_over_v2_analyses():
    v2_proto = require_repo_file("V2_PROTOCOL.md", "V2-M0")
    proto_txt = v2_proto.read_text(encoding="utf-8")
    assert "GSE137143" in proto_txt
    assert "CellANOVA" in proto_txt
    assert "GSVA" in proto_txt
    assert "PROGENy" in proto_txt and "CollecTRI" in proto_txt
    assert "PRIMARY_FDR05" in proto_txt and "EXPLORATORY_TOP50" in proto_txt

    rc_log, log_out, err = _git_output(
        ["log", "--reverse", "--pretty=format:__COMMIT__%H", "--name-only"]
    )
    assert rc_log == 0 and log_out, "Failed to read git commit log: {}".format(err)

    commits = []
    cur = None
    for line in log_out.splitlines():
        if line.startswith("__COMMIT__"):
            cur = {"hash": line[len("__COMMIT__"):], "files": []}
            commits.append(cur)
        elif line.strip() and cur is not None:
            cur["files"].append(line.strip())

    v2_proto_idx = None
    first_v2_analysis_idx = None
    v2_analysis_pat = re.compile(
        r"(^R/v2_m[1-6]_|^python/v2_m[1-6]_|^results/v2_m[1-6]_)"
    )

    for idx, c in enumerate(commits):
        if "V2_PROTOCOL.md" in c["files"] and v2_proto_idx is None:
            v2_proto_idx = idx
        if any(v2_analysis_pat.search(f) for f in c["files"]) and first_v2_analysis_idx is None:
            first_v2_analysis_idx = idx

    assert v2_proto_idx is not None, (
        "V2_PROTOCOL.md must be committed to Git prior to any V2 analytical code/results"
    )
    if first_v2_analysis_idx is not None:
        assert v2_proto_idx < first_v2_analysis_idx, (
            "V2_PROTOCOL.md (commit idx {}) must strictly precede first V2 analysis commit (idx {})".format(
                v2_proto_idx, first_v2_analysis_idx
            )
        )


def test_v1_results_and_logs_preserved_intact():
    # V1 frozen files must exist and have zero diff against v1.0-release
    rc_ls, v1_files_out, err = _git_output(
        ["ls-tree", "-r", "--name-only", "v1.0-release", "results/", "logs/execution_summary.tsv", "PROTOCOL.md"]
    )
    assert rc_ls == 0, "Could not inspect v1.0-release tree: {}".format(err)
    v1_files = [f.strip() for f in v1_files_out.splitlines() if f.strip()]
    v1_m_files = [f for f in v1_files if re.match(r"^results/m[0-6]_", f) or f in ("results/provenance_manifest.tsv", "logs/execution_summary.tsv", "PROTOCOL.md")]
    assert len(v1_m_files) >= 35, "Expected full V1 m0..m6 deliverables in v1.0-release"

    for rel in v1_m_files:
        p = REPO_ROOT / rel
        assert p.exists() and p.stat().st_size > 0, "V1 preserved file missing/empty: {}".format(rel)

    rc_diff, diff_out, diff_err = _git_output(
        ["diff", "--name-only", "v1.0-release", "--", "PROTOCOL.md", "logs/execution_summary.tsv", "results/provenance_manifest.tsv"]
        + [f for f in v1_m_files if f.startswith("results/m")]
    )
    assert rc_diff == 0, "git diff failed: {}".format(diff_err)
    assert not diff_out.strip(), (
        "Frozen V1 deliverables modified after v1.0-release: {}".format(diff_out)
    )


def test_v2_execution_summary_slurm_records():
    path = require_repo_file("logs/v2_execution_summary.tsv", "V2-M0")
    cols, rows = read_tsv(path)
    assert_required_columns(cols, SLURM_LOG_COLS, "logs/v2_execution_summary.tsv")
    assert len(rows) >= 1, "Expected at least V2-M0 Slurm records in logs/v2_execution_summary.tsv"

    utc_re = re.compile(r"^\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}:\d{2}")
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
            "Non-zero exit code in logs/v2_execution_summary.tsv: {}".format(row)
        )
        state = row["state"].strip().upper()
        assert "COMPLETED" in state or "RUNNING" in state, (
            "Unexpected Slurm state: {}".format(row)
        )
        assert utc_re.match(row["timestamp_utc"].strip()), (
            "Invalid timestamp_utc: {}".format(row["timestamp_utc"])
        )
        ms = row["milestone"].strip().upper()
        for m in ("V2-M0", "V2-M1", "V2-M2", "V2-M3", "V2-M4", "V2-M5", "V2-M6", "V2-M7"):
            if ms.startswith(m):
                milestones_seen.add(m)

    assert "V2-M0" in milestones_seen, "Missing V2-M0 Slurm record in logs/v2_execution_summary.tsv"

    strict = os.environ.get("COMP_IMMUNO_STRICT", "0") == "1"
    if strict or highest_present_milestone() >= 7:
        for req_ms in ("V2-M0", "V2-M1", "V2-M2", "V2-M3", "V2-M4", "V2-M5", "V2-M6", "V2-M7"):
            assert req_ms in milestones_seen, (
                "logs/v2_execution_summary.tsv missing Slurm records for {}".format(req_ms)
            )


def test_v2_provenance_manifest_complete():
    path = require_repo_file("results/v2_provenance_manifest.tsv", "V2-M0")
    cols, rows = read_tsv(path)
    assert_required_columns(cols, PROVENANCE_COLS, "results/v2_provenance_manifest.tsv")
    assert len(rows) >= 10, "Expected provenance rows across V1 cohorts, GSE137143, and pinned resources"

    sha256_re = re.compile(r"^[0-9a-fA-F]{64}$")
    utc_re = re.compile(r"^\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}:\d{2}")
    by_filename = {}

    for row in rows:
        for col in PROVENANCE_COLS:
            if col == "published_checksum_or_etag":
                assert row[col].strip() != "", "Empty published_checksum_or_etag"
            else:
                assert row[col].strip() not in ("", "NA"), (
                    "Empty/NA '{}' in provenance row for {}".format(col, row.get("filename"))
                )
        assert row["source_url"].startswith(("http://", "https://", "ftp://")), (
            "Invalid source_url: {}".format(row["source_url"])
        )
        assert parse_bool_str(row["fallback_used"]) in (True, False)
        assert int(row["bytes"]) > 0, "Non-positive byte size for {}".format(row["filename"])
        assert sha256_re.match(row["sha256"].strip()), (
            "Invalid SHA-256 checksum for {}: {}".format(row["filename"], row["sha256"])
        )
        assert utc_re.match(row["download_date_utc"].strip()), (
            "Invalid UTC timestamp for {}".format(row["filename"])
        )
        by_filename[row["filename"].strip()] = row

    required_files = {
        "covid_portal_210320_with_raw.h5ad",
        "GSE144744_RNA_counts.tar.gz",
        "GSE137143_raw_counts_GRCh38.p13_NCBI.tsv.gz",
        "Human.GRCh38.p13.annot.tsv.gz",
        "GSE137143_series_matrix.txt.gz",
        "GSE137143_RAW.tar",
        "progeny_human_top500.rds",
        "collectri_human_raw.rds",
    }
    missing = required_files - set(by_filename.keys())
    assert not missing, "v2_provenance_manifest.tsv missing files: {}".format(sorted(missing))

    # Verify pinned offline snapshot SHA-256 hashes from V2_PROTOCOL.md
    assert by_filename["progeny_human_top500.rds"]["sha256"] == (
        "5362246cd44078f0ee157216ef86b3fb303ecf9882090e393eed595fdc98540e"
    )
    assert by_filename["collectri_human_raw.rds"]["sha256"] == (
        "b037308839f4cb5a2ec4f3f48fee0471bb9942a04d298b49c466fc6b5aa22b9d"
    )


def test_v2_cohort_summary_rules():
    path = require_repo_file("results/v2_cohort_summary.tsv", "V2-M0")
    cols, rows = read_tsv(path)
    assert_required_columns(cols, COHORT_SUMMARY_COLS, "results/v2_cohort_summary.tsv")
    assert len(rows) >= 12, "Expected cohort summary rows across E-MTAB-10026, GSE144744, and GSE137143"

    gse137143_primary = {}
    ms_sc_primary = {}

    for row in rows:
        ds = row["dataset"].strip()
        arm = row["cohort_arm"].strip()
        grp = row["group_label"].strip()
        included = parse_bool_str(row["included_in_primary"])
        n_donors = int(row["n_donors"])
        n_samples = int(row["n_samples"])
        n_female = int(row["n_female"])
        n_male = int(row["n_male"])
        n_raw = int(row["n_cells_or_profiles_raw"])
        n_elig = int(row["n_cells_or_profiles_eligible"])
        treatment = row["treatment_status"].strip().lower()

        assert n_elig <= n_raw, "Eligible count exceeds raw in {}:{}".format(ds, arm)
        assert n_female + n_male == n_donors, (
            "Sex counts do not sum to n_donors in {}:{}".format(ds, arm)
        )

        if "10026" in ds and included:
            assert n_donors == n_samples
            assert grp in ("COVID", "CTRL")
            if grp == "COVID":
                assert n_donors == 81
            else:
                assert n_donors == 23

        if "144744" in ds:
            if included:
                assert n_male == 0, "Primary GSE144744 arm must be female-only: {}".format(row)
                assert grp in ("MS2", "HI2")
                ms_sc_primary[grp] = n_donors
            else:
                if grp == "MS1":
                    assert "previously treated" in treatment, (
                        "MS1 must be explicitly labeled previously treated: {}".format(row)
                    )
                    assert "naive" not in treatment
                if grp in ("PPMS", "HI3", "MS1_nat"):
                    assert not included

        if "137143" in ds and included:
            assert grp in ("RR", "Healthy_Control")
            assert "naive" in treatment or "healthy" in treatment or "control" in treatment
            comp = arm.split("_")[0]
            gse137143_primary[(comp, grp)] = n_donors

    assert ms_sc_primary == {"MS2": 11, "HI2": 11}, (
        "Unexpected primary GSE144744 sample sizes: {}".format(ms_sc_primary)
    )
    assert gse137143_primary == {
        ("CD4+ T cells", "RR"): 63,
        ("CD4+ T cells", "Healthy_Control"): 18,
        ("CD8+ T cells", "RR"): 62,
        ("CD8+ T cells", "Healthy_Control"): 20,
        ("CD14+ monocytes", "RR"): 64,
        ("CD14+ monocytes", "Healthy_Control"): 20,
    }, "Unexpected primary GSE137143 sample sizes: {}".format(gse137143_primary)


def test_v2_environment_manifest_and_lockfiles():
    path = require_repo_file("results/v2_environment_manifest.tsv", "V2-M0")
    cols, rows = read_tsv(path)
    assert_required_columns(cols, ENV_MANIFEST_COLS, "results/v2_environment_manifest.tsv")

    pkgs = {(r["env_name"].strip(), r["package"].strip()): r["version"].strip() for r in rows}
    assert pkgs.get(("comp-immuno-v2", "R/GSVA")) == "2.0.0"
    assert pkgs.get(("comp-immuno-v2", "R/decoupleR")) == "2.12.0"
    assert ("comp-immuno-v2", "R/OmnipathR") in pkgs
    assert pkgs.get(("comp-immuno-v2", "R/edgeR")) == "4.4.0"
    assert pkgs.get(("comp-immuno-v2", "R/limma")) == "3.62.1"
    assert pkgs.get(("comp-immuno-v2", "R/msigdbr")) == "26.1.1"
    assert pkgs.get(("py-cellanova", "python/cellanova")) == "0.1.0"
    assert pkgs.get(("py-cellanova", "python/harmonypy")) == "2.1.0"

    for rel in (
        "envs/v2_environment.yml",
        "envs/v2_environment.explicit.txt",
        "envs/v2_renv.lock",
        "envs/v2_cellanova_environment.yml",
        "envs/v2_cellanova_pip_freeze.txt",
    ):
        p = require_repo_file(rel, "V2-M0")
        assert p.stat().st_size > 0, "Empty V2 environment lockfile: {}".format(rel)
