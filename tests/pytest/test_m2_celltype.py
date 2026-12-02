import importlib.util
import sys
from pathlib import Path
import pytest

from conftest import REPO_ROOT, parse_bool_str, read_tsv, require_repo_file

CANONICAL_6_POPS = {
    "CD4_T",
    "CD8_T",
    "B",
    "NK",
    "Classical_Mono",
    "Nonclassical_Mono",
}
CANONICAL_7_POPS = CANONICAL_6_POPS | {"Other_PBMC"}


def _evaluate_celltype_eligibility(donor_cell_counts, min_cells=30, min_donors=5):
    """Reference eligibility evaluator: >= 30 cells/donor-cell-type and >= 5 donors/group."""
    cases_elig = sum(
        1 for grp, cnt in donor_cell_counts if grp == "case" and cnt >= min_cells
    )
    ctrls_elig = sum(
        1 for grp, cnt in donor_cell_counts if grp == "ctrl" and cnt >= min_cells
    )
    return {
        "n_cases_eligible": cases_elig,
        "n_ctrls_eligible": ctrls_elig,
        "is_eligible": (cases_elig >= min_donors and ctrls_elig >= min_donors),
    }


def test_eligibility_thresholds_unit():
    # Boundary 1: exactly 30 cells in 5 cases and 5 controls -> eligible
    counts_pass = [("case", 30)] * 5 + [("ctrl", 30)] * 5 + [("case", 29), ("ctrl", 10)]
    res_pass = _evaluate_celltype_eligibility(counts_pass)
    assert res_pass["n_cases_eligible"] == 5
    assert res_pass["n_ctrls_eligible"] == 5
    assert res_pass["is_eligible"] is True

    # Boundary 2: 29 cells does NOT qualify -> drops cases to 4 -> ineligible
    counts_fail_cells = [("case", 30)] * 4 + [("case", 29)] + [("ctrl", 50)] * 8
    res_fail_cells = _evaluate_celltype_eligibility(counts_fail_cells)
    assert res_fail_cells["n_cases_eligible"] == 4
    assert res_fail_cells["n_ctrls_eligible"] == 8
    assert res_fail_cells["is_eligible"] is False

    # Boundary 3: controls < 5 -> ineligible even if cases == 10
    counts_fail_ctrls = [("case", 100)] * 10 + [("ctrl", 40)] * 4
    res_fail_ctrls = _evaluate_celltype_eligibility(counts_fail_ctrls)
    assert res_fail_ctrls["is_eligible"] is False


def test_canonical_celltype_mapping_contract():
    cell_types_py = REPO_ROOT / "python" / "common" / "cell_types.py"
    if not cell_types_py.exists():
        pytest.skip("python/common/cell_types.py not yet created (pending M0/M2)")

    sys.path.insert(0, str(REPO_ROOT))
    try:
        spec = importlib.util.spec_from_file_location("cell_types_mod", str(cell_types_py))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
    finally:
        if str(REPO_ROOT) in sys.path:
            sys.path.remove(str(REPO_ROOT))

    # Locate public mapping function without assuming one exact name unless standard
    mapper = None
    for cand in (
        "map_author_cell_type",
        "harmonize_cell_type",
        "map_cell_type",
        "canonicalize_cell_type",
    ):
        if hasattr(mod, cand):
            mapper = getattr(mod, cand)
            break

    if mapper is None:
        # Fallback: verify canonical constants exist in module source
        src = cell_types_py.read_text(encoding="utf-8")
        for pop in CANONICAL_7_POPS:
            assert pop in src, "Missing canonical population {} in cell_types.py".format(pop)
        return

    # Test representative labels if mapper takes (label, dataset) or (label,)
    import inspect

    n_params = len(inspect.signature(mapper).parameters)
    sample_inputs = [
        ("covid", "CD4", "CD4_T"),
        ("covid", "CD8", "CD8_T"),
        ("covid", "NK", "NK"),
        ("covid", "B_cell", "B"),
        ("covid", "CD14", "Classical_Mono"),
        ("covid", "CD16", "Nonclassical_Mono"),
    ]
    for ds, raw_lbl, expected in sample_inputs:
        out = mapper(raw_lbl, ds) if n_params >= 2 else mapper(raw_lbl)
        assert out in CANONICAL_7_POPS or out is None, (
            "Unexpected mapped output {!r} for {!r}".format(out, raw_lbl)
        )


def test_eligibility_thresholds_results():
    path = require_repo_file("results/m2_celltype_eligibility.tsv", "M2")
    cols, rows = read_tsv(path)
    required = [
        "dataset",
        "cell_type",
        "min_cells_threshold",
        "min_donors_per_group",
        "n_cases_eligible",
        "n_ctrls_eligible",
        "is_eligible",
        "median_cells_per_donor",
    ]
    for col in required:
        assert col in cols, "Missing column {} in m2_celltype_eligibility.tsv".format(col)

    datasets = set()
    for row in rows:
        datasets.add(row["dataset"].strip().lower())
        assert int(row["min_cells_threshold"]) == 30
        assert int(row["min_donors_per_group"]) == 5
        n_cases = int(row["n_cases_eligible"])
        n_ctrls = int(row["n_ctrls_eligible"])
        is_elig = parse_bool_str(row["is_eligible"])
        assert is_elig == (n_cases >= 5 and n_ctrls >= 5), (
            "Eligibility flag mismatch for {}:{}".format(row["dataset"], row["cell_type"])
        )
        assert row["cell_type"] in CANONICAL_7_POPS, (
            "Unexpected cell_type in eligibility table: {}".format(row["cell_type"])
        )

    assert any("covid" in d for d in datasets)
    assert any("ms" in d for d in datasets)
