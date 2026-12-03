import csv
import math
import os
from pathlib import Path
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]

MILESTONE_ORDER = {
    "V2-M0": 0,
    "V2-M1": 1,
    "V2-M2": 2,
    "V2-M3": 3,
    "V2-M4": 4,
    "V2-M5": 5,
    "V2-M6": 6,
    "V2-M7": 7,
    "V2-M8": 8,
}

# Downstream milestones whose presence strictly implies an earlier milestone must be complete
# (respecting parallel Stage 1: V2-M1, V2-M2, V2-M3; and Stage 2: V2-M4, V2-M5).
_DOWNSTREAM_DEPENDENTS = {
    "V2-M0": ("V2-M1", "V2-M2", "V2-M3", "V2-M4", "V2-M5", "V2-M6", "V2-M7", "V2-M8"),
    "V2-M1": ("V2-M4", "V2-M5", "V2-M6", "V2-M7", "V2-M8"),
    "V2-M2": ("V2-M4", "V2-M5", "V2-M6", "V2-M7", "V2-M8"),
    "V2-M3": ("V2-M6", "V2-M7", "V2-M8"),
    "V2-M4": ("V2-M6", "V2-M7", "V2-M8"),
    "V2-M5": ("V2-M6", "V2-M7", "V2-M8"),
    "V2-M6": ("V2-M7", "V2-M8"),
    "V2-M7": ("V2-M8",),
    "V2-M8": (),
}

_MILESTONE_MARKERS = {
    "V2-M8": [
        REPO_ROOT / "PRESERVATION.md",
        REPO_ROOT / "report" / "v2_report.pdf",
    ],
    "V2-M7": [
        REPO_ROOT / "report" / "v2_report.html",
        REPO_ROOT / "report" / "v2_executive_brief.pdf",
        REPO_ROOT / "figures" / "v2_main" / "fig1_v2_study_design_three_cohorts.pdf",
    ],
    "V2-M6": [
        REPO_ROOT / "results" / "v2_m6_five_tier_evidence_synthesis.tsv",
        REPO_ROOT / "results" / "v2_m6_ms_cross_modality_gene_replication.tsv",
    ],
    "V2-M5": [
        REPO_ROOT / "results" / "v2_m5_progeny_disease_effects.tsv",
        REPO_ROOT / "results" / "v2_m5_collectri_tf_activities.tsv",
    ],
    "V2-M4": [
        REPO_ROOT / "results" / "v2_m4_gsva_disease_effects.tsv",
        REPO_ROOT / "results" / "v2_m4_gsva_geneset_provenance.tsv",
    ],
    "V2-M3": [
        REPO_ROOT / "results" / "v2_m3_cellanova_batch_audit.tsv",
        REPO_ROOT / "results" / "v2_m3_cellanova_feasibility_and_runs.tsv",
    ],
    "V2-M2": [
        REPO_ROOT / "results" / "v2_m2_ms_subcluster_taxonomy.tsv",
        REPO_ROOT / "results" / "v2_m2_ms_subcluster_de_primary.tsv",
    ],
    "V2-M1": [
        REPO_ROOT / "results" / "v2_m1_gse137143_sample_audit.tsv",
        REPO_ROOT / "results" / "v2_m1_gse137143_de_cd4.tsv",
    ],
    "V2-M0": [
        REPO_ROOT / "results" / "v2_provenance_manifest.tsv",
        REPO_ROOT / "results" / "v2_cohort_summary.tsv",
        REPO_ROOT / "results" / "v2_environment_manifest.tsv",
    ],
}


def present_v2_milestones() -> set[str]:
    """Return the set of V2 milestones whose marker outputs have appeared."""
    present = set()
    for ms, paths in _MILESTONE_MARKERS.items():
        if ms == "V2-M8":
            # PRESERVATION.md exists from V1; require V2 mention or V2-M7 + release doc
            pres = REPO_ROOT / "PRESERVATION.md"
            rep = REPO_ROOT / "report" / "v2_report.pdf"
            if pres.exists() and rep.exists():
                txt = pres.read_text(encoding="utf-8", errors="ignore")
                if "v2.0" in txt.lower() or "comparative-immunogenomics-v2" in txt.lower():
                    present.add("V2-M8")
            continue
        if any(p.exists() for p in paths):
            present.add(ms)
    return present


def highest_present_milestone() -> int:
    """Return the highest V2 milestone index present (0..8), or -1 if none."""
    present = present_v2_milestones()
    if not present:
        return -1
    return max(MILESTONE_ORDER[m] for m in present)


def require_repo_file(rel_path: str, milestone: str) -> Path:
    """Return absolute path if present; fail if strict or a dependent downstream milestone exists, else skip."""
    path = REPO_ROOT / rel_path
    if path.exists():
        return path
    strict = os.environ.get("COMP_IMMUNO_STRICT", "0") == "1"
    present = present_v2_milestones()
    dependents = _DOWNSTREAM_DEPENDENTS.get(milestone, ())
    downstream_present = [d for d in dependents if d in present]
    if strict or downstream_present:
        pytest.fail(
            "Required V2 artifact missing for {} (strict={}, downstream_present={}, highest={}): {}".format(
                milestone, strict, downstream_present, highest_present_milestone(), rel_path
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


def is_na_str(val: str) -> bool:
    return val.strip() in ("", "NA", "NaN", "nan", "None", "NULL")


def parse_float_or_none(val: str):
    if is_na_str(val):
        return None
    out = float(val)
    if math.isnan(out):
        return None
    return out
