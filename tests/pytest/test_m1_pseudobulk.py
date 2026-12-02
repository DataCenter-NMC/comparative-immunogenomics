import importlib.util
import sys
from pathlib import Path
import pytest

from conftest import REPO_ROOT, read_tsv, require_repo_file


def _pure_sparse_pseudobulk(indptr, indices, data, n_genes, cell_donors):
    """Reference donor-level sparse CSR pseudobulk summation (cells x genes -> donors x genes)."""
    donors = sorted(set(cell_donors))
    donor_idx = {d: i for i, d in enumerate(donors)}
    pb = [[0] * n_genes for _ in donors]
    for cell_i, donor in enumerate(cell_donors):
        d_i = donor_idx[donor]
        start, end = indptr[cell_i], indptr[cell_i + 1]
        for ptr in range(start, end):
            val = data[ptr]
            assert val >= 0 and val == int(val), "Non-integer or negative UMI count"
            pb[d_i][indices[ptr]] += int(val)
    return donors, pb


def _aggregate_duplicate_hgnc(donors, pb_native, native_to_hgnc):
    """Aggregate native feature pseudobulk counts to unique HGNC symbols by exact summation."""
    hgnc_symbols = sorted({s for s in native_to_hgnc if s and s.strip()})
    sym_idx = {s: i for i, s in enumerate(hgnc_symbols)}
    pb_hgnc = [[0] * len(hgnc_symbols) for _ in donors]
    mapped_native_indices = [i for i, s in enumerate(native_to_hgnc) if s and s.strip()]
    for d_i in range(len(donors)):
        for f_i in mapped_native_indices:
            s_i = sym_idx[native_to_hgnc[f_i]]
            pb_hgnc[d_i][s_i] += pb_native[d_i][f_i]
    return hgnc_symbols, pb_hgnc, mapped_native_indices


def test_pseudobulk_sum_conservation_unit():
    # 5 cells across 2 donors, 4 native genes (stored in CSR cells x genes)
    cell_donors = ["D1", "D2", "D1", "D2", "D1"]
    indptr = [0, 2, 4, 6, 7, 9]
    indices = [0, 2, 1, 3, 0, 3, 2, 1, 2]
    data = [5, 3, 2, 7, 4, 1, 10, 6, 8]
    n_genes = 4

    donors, pb = _pure_sparse_pseudobulk(indptr, indices, data, n_genes, cell_donors)
    assert donors == ["D1", "D2"]

    # Per-donor exact sum conservation: diff == 0
    for d_i, d in enumerate(donors):
        raw_donor_sum = sum(
            data[p]
            for c_i, c_d in enumerate(cell_donors)
            if c_d == d
            for p in range(indptr[c_i], indptr[c_i + 1])
        )
        pb_donor_sum = sum(pb[d_i])
        assert pb_donor_sum - raw_donor_sum == 0

    # Global exact sum conservation
    assert sum(sum(row) for row in pb) - sum(data) == 0

    # If scipy.sparse is installed in the active environment, verify identical CSR summation
    scipy_sparse = pytest.importorskip("scipy.sparse")
    import numpy as np

    mat = scipy_sparse.csr_matrix(
        (np.array(data, dtype=np.int64), np.array(indices), np.array(indptr)),
        shape=(len(cell_donors), n_genes),
    )
    for d_i, d in enumerate(donors):
        mask = np.array([cd == d for cd in cell_donors])
        row_sum = np.asarray(mat[mask, :].sum(axis=0)).ravel()
        assert list(row_sum) == pb[d_i]
        assert int(row_sum.sum()) - int(mat[mask, :].sum()) == 0


def test_duplicate_hgnc_sum_conservation_unit():
    # 4 native features: ENSG1->ISG15, ENSG2->ISG15 (duplicate), ENSG3->"" (unmapped), ENSG4->MX1
    cell_donors = ["D1", "D1", "D2"]
    indptr = [0, 3, 5, 8]
    indices = [0, 1, 2, 0, 3, 1, 2, 3]
    data = [10, 4, 99, 6, 3, 5, 100, 8]
    native_to_hgnc = ["ISG15", "ISG15", "", "MX1"]

    donors, pb_native = _pure_sparse_pseudobulk(
        indptr, indices, data, len(native_to_hgnc), cell_donors
    )
    hgnc_syms, pb_hgnc, mapped_idx = _aggregate_duplicate_hgnc(
        donors, pb_native, native_to_hgnc
    )

    assert hgnc_syms == ["ISG15", "MX1"]
    # D1 ISG15 = 10 + 4 + 6 = 20; D1 MX1 = 3; D2 ISG15 = 5; D2 MX1 = 8
    assert pb_hgnc == [[20, 3], [5, 8]]

    # Exact mapped sum conservation per donor: diff == 0
    for d_i in range(len(donors)):
        native_mapped_sum = sum(pb_native[d_i][f_i] for f_i in mapped_idx)
        hgnc_sum = sum(pb_hgnc[d_i])
        assert hgnc_sum - native_mapped_sum == 0
        # Nonnegative integers preserved
        assert all(isinstance(v, int) and v >= 0 for v in pb_hgnc[d_i])


def test_m1_pseudobulk_module_contract_if_present():
    mod_path = REPO_ROOT / "python" / "m1_pseudobulk.py"
    if not mod_path.exists():
        pytest.skip("python/m1_pseudobulk.py not yet created (pending M1)")
    src = mod_path.read_text(encoding="utf-8")
    assert "todense" not in src and ".toarray()" not in src, (
        "python/m1_pseudobulk.py must not densify full single-cell matrices"
    )
    assert "adata.raw.X" not in src, (
        "python/m1_pseudobulk.py must use chunked h5py CSR instead of adata.raw.X slicing"
    )


def test_m1_reported_sum_conservation_checks():
    # Once M1 has run, m1_de_covid.tsv / m1_de_ms_primary.tsv exist and conservation checks in m0_count_integrity.tsv should PASS
    # (audited WARN allowed only for obs_vs_sdrf_sample_correspondence when backed by results/m6_sdrf_sample_audit.tsv)
    require_repo_file("results/m1_de_covid.tsv", "M1")
    require_repo_file("results/m1_de_ms_primary.tsv", "M1")
    integrity_path = require_repo_file("results/m0_count_integrity.tsv", "M0")
    _, rows = read_tsv(integrity_path)
    failed = []
    for r in rows:
        st = r["status"].strip().upper()
        if st == "PASS":
            continue
        if st == "WARN" and r["check_name"] == "obs_vs_sdrf_sample_correspondence":
            audit_p = require_repo_file("results/m6_sdrf_sample_audit.tsv", "M0")
            assert audit_p.stat().st_size > 50
            continue
        failed.append(r)
    assert not failed, "Failed integrity rows after M1: {}".format(failed)
