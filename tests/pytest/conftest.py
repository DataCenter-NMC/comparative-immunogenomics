import csv
import os
from pathlib import Path
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]

MILESTONE_ORDER = {
    "M0": 0,
    "M1": 1,
    "M2": 2,
    "M3": 3,
    "M4": 4,
    "M5": 5,
}


def highest_present_milestone() -> int:
    """Detect the highest milestone whose outputs have begun appearing."""
    markers = [
        (5, REPO_ROOT / "report" / "report.html"),
        (5, REPO_ROOT / "figures" / "main" / "fig1_cohort_design_whole_pbmc.pdf"),
        (4, REPO_ROOT / "results" / "m4_cross_disease_genes.tsv"),
        (4, REPO_ROOT / "results" / "m4_sensitivity_summary.tsv"),
        (3, REPO_ROOT / "results" / "m3b_mapping_metrics.tsv"),
        (3, REPO_ROOT / "results" / "m3c_ucell_donor_tests.tsv"),
        (2, REPO_ROOT / "results" / "m2_celltype_eligibility.tsv"),
        (2, REPO_ROOT / "results" / "m2_composition_donor.tsv"),
        (1, REPO_ROOT / "results" / "m1_de_covid.tsv"),
        (1, REPO_ROOT / "results" / "m1_de_ms_primary.tsv"),
        (0, REPO_ROOT / "results" / "provenance_manifest.tsv"),
        (0, REPO_ROOT / "results" / "m0_count_integrity.tsv"),
    ]
    for level, path in markers:
        if path.exists():
            return level
    return -1


def require_repo_file(rel_path: str, milestone: str) -> Path:
    """Return absolute path if present; fail if strict or later milestone exists, else skip."""
    path = REPO_ROOT / rel_path
    if path.exists():
        return path
    strict = os.environ.get("COMP_IMMUNO_STRICT", "0") == "1"
    highest = highest_present_milestone()
    req_level = MILESTONE_ORDER.get(milestone, 0)
    if strict or highest > req_level:
        pytest.fail(
            "Required artifact missing for {} (highest present milestone={}): {}".format(
                milestone, highest, rel_path
            )
        )
    pytest.skip("{} not yet generated (pending {})".format(rel_path, milestone))


def read_tsv(path: Path):
    """Read a UTF-8 TSV file strictly, returning (fieldnames, list_of_row_dicts)."""
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        assert reader.fieldnames is not None and len(reader.fieldnames) > 0, (
            "TSV has empty header: {}".format(path)
        )
        rows = []
        for idx, row in enumerate(reader, start=2):
            assert None not in row, (
                "{} line {}: extra tab-separated columns detected".format(path, idx)
            )
            for col in reader.fieldnames:
                assert row[col] is not None, (
                    "{} line {}: missing column '{}'".format(path, idx, col)
                )
            rows.append(row)
        return list(reader.fieldnames), rows


def assert_required_columns(fieldnames, required_cols, label: str):
    missing = [c for c in required_cols if c not in fieldnames]
    assert not missing, "{} missing required columns: {}".format(label, missing)


def parse_bool_str(val: str) -> bool:
    norm = val.strip().upper()
    if norm in ("TRUE", "T", "1", "YES"):
        return True
    if norm in ("FALSE", "F", "0", "NO"):
        return False
    raise AssertionError("Expected boolean string, got {!r}".format(val))
