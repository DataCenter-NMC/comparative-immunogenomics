"""Export harmonized shared-gene sparse count subsets for M3B (Seurat v5 mapping)
and M3D (MetaNeighbor).

CRITICAL SCIENTIFIC & ZERO-LEAKAGE DESIGN:
1. Reference subsets are sampled deterministically balanced by (donor, canonical_cell_type)
   across the 6 major immune populations from unstimulated healthy controls:
   - covid_ref_to_ms: COVID-19 unstimulated CTRL donors (23 donors)
   - ms_ref_to_covid: MS primary healthy control HI2 donors (11 donors)
2. Query subsets are sampled via donor-balanced UNSTRATIFIED random sampling across ALL
   qualifying PBMC cells (including Other_PBMC), with ZERO access to query author cell-type
   labels during sampling.
3. Query metadata written for Seurat mapping omits all cell-type labels; true author labels
   are isolated into a separate *_query_eval_labels.tsv file read ONLY post-mapping.
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import io as sp_io
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.cell_types import CANONICAL_MAJOR_POPULATIONS
from python.common.io import (
    DATA_DIR,
    INTERMEDIATES_DIR,
    atomic_write_tsv,
    build_hgnc_aggregation_matrix,
    get_h5_matrix_shape,
    iter_csr_chunks,
)


def sample_reference_balanced(
    df: pd.DataFrame,
    donor_col: str,
    ct_col: str,
    cap_per_donor_ct: int,
    seed: int,
) -> np.ndarray:
    """Sample up to cap_per_donor_ct cells per (donor, cell_type) in sorted order."""
    rng = np.random.default_rng(seed)
    grouped = df.groupby([donor_col, ct_col], sort=True, observed=True).indices
    chosen: list[np.ndarray] = []
    for key in sorted(grouped.keys()):
        pos = np.sort(np.asarray(grouped[key], dtype=np.int64))
        if len(pos) <= cap_per_donor_ct:
            chosen.append(pos)
        else:
            sel = rng.choice(pos, size=cap_per_donor_ct, replace=False)
            chosen.append(np.sort(sel))
    return np.sort(np.concatenate(chosen))


def sample_query_unstratified(
    blind_df: pd.DataFrame,
    donor_col: str,
    cap_per_donor: int,
    seed: int,
) -> np.ndarray:
    """
    Donor-balanced UNSTRATIFIED random sampling of query cells.
    Asserts that no cell-type label columns are present in blind_df.
    """
    forbidden = {"canonical_cell_type", "author_cell_type", "true_canonical_cell_type", "cluster_names", "basictype"}
    present_forbidden = forbidden & set(blind_df.columns)
    if present_forbidden:
        raise AssertionError(f"Label leakage guard violated: {present_forbidden} present in query sampling frame")

    rng = np.random.default_rng(seed)
    grouped = blind_df.groupby(donor_col, sort=True, observed=True).indices
    chosen: list[np.ndarray] = []
    for donor in sorted(grouped.keys()):
        pos = np.sort(np.asarray(grouped[donor], dtype=np.int64))
        if len(pos) <= cap_per_donor:
            chosen.append(pos)
        else:
            sel = rng.choice(pos, size=cap_per_donor, replace=False)
            chosen.append(np.sort(sel))
    return np.sort(np.concatenate(chosen))


def write_mtx_gz(mat_genes_by_cells: sparse.csc_matrix | sparse.csr_matrix, path: Path) -> None:
    """Write a sparse matrix (genes x cells) as gzipped MatrixMarket (.mtx.gz)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_suffix(path.suffix + ".tmp")
    with gzip.open(tmp_path, "wb") as gz:
        sp_io.mmwrite(gz, mat_genes_by_cells, symmetry="general")
    tmp_path.replace(path)


def extract_covid_shared_matrix(
    h5ad_path: Path,
    target_row_indices: np.ndarray,
    rna_pos: np.ndarray,
    agg_shared: sparse.csc_matrix,
) -> sparse.csc_matrix:
    """
    Stream /layers/raw CSR chunks from COVID-19 h5ad for target_row_indices (sorted),
    verify nonnegative integer counts, aggregate to shared HGNC genes, and return
    (n_shared_genes x n_selected_cells) int64 CSC matrix ordered matching target_row_indices.
    """
    assert np.all(np.diff(target_row_indices) > 0), "target_row_indices must be strictly sorted"
    blocks: list[sparse.csr_matrix] = []
    with h5py.File(h5ad_path, "r") as f:
        raw_x = f["layers/raw"]
        n_obs, n_vars_raw, _ = get_h5_matrix_shape(raw_x)
        for start, end, chunk in iter_csr_chunks(raw_x, n_obs, n_vars_raw, chunk_size=10000):
            lo = np.searchsorted(target_row_indices, start, side="left")
            hi = np.searchsorted(target_row_indices, end, side="left")
            if hi <= lo:
                continue
            local_rows = target_row_indices[lo:hi] - start
            sub = chunk[local_rows, :][:, rna_pos]
            if sub.data.size > 0:
                assert np.all(np.isfinite(sub.data))
                assert float(sub.data.min()) >= 0.0
                assert float(np.max(np.abs(sub.data - np.rint(sub.data)))) == 0.0
            sub_int = sub.copy()
            sub_int.data = np.rint(sub_int.data).astype(np.int64)
            sub_shared = (sub_int @ agg_shared).tocsr()
            blocks.append(sub_shared)

    cells_by_genes = sparse.vstack(blocks, format="csr")
    assert cells_by_genes.shape[0] == len(target_row_indices)
    return cells_by_genes.T.tocsc()


def locate_unified_mtx_dir(extracted_dir: Path) -> Path:
    for p in sorted(extracted_dir.rglob("matrix.mtx*")):
        if p.is_file():
            return p.parent
    raise FileNotFoundError(f"Could not find matrix.mtx in {extracted_dir}")


def load_ms_csr_and_shared_agg(
    gene_map: pd.DataFrame,
    shared_genes: list[str],
) -> tuple[sparse.csr_matrix, sparse.csc_matrix]:
    extracted_dir = DATA_DIR / "ms" / "extracted"
    mtx_dir = locate_unified_mtx_dir(extracted_dir)
    mtx_file = next(p for p in mtx_dir.iterdir() if p.name.startswith("matrix.mtx"))
    print(f"[m3b_export] Loading MS sparse matrix {mtx_file}...")
    coo = sp_io.mmread(str(mtx_file))
    csr_cells = coo.T.tocsr()
    del coo
    if csr_cells.data.size > 0:
        assert np.all(np.isfinite(csr_cells.data))
        assert float(csr_cells.data.min()) >= 0.0
        assert float(np.max(np.abs(csr_cells.data - np.rint(csr_cells.data)))) == 0.0
    csr_cells.data = np.rint(csr_cells.data).astype(np.int64)

    agg_mat, unique_hgnc, _ = build_hgnc_aggregation_matrix(gene_map["raw_symbol"].to_numpy())
    hgnc_pos = {g: i for i, g in enumerate(unique_hgnc)}
    shared_cols = np.array([hgnc_pos[g] for g in shared_genes], dtype=np.int64)
    agg_shared = agg_mat[:, shared_cols].tocsc()
    return csr_cells, agg_shared


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", type=Path, default=INTERMEDIATES_DIR / "m3b")
    parser.add_argument("--seed", type=int, default=20261202)
    parser.add_argument("--covid-ref-cap", type=int, default=220)
    parser.add_argument("--ms-ref-cap", type=int, default=300)
    parser.add_argument("--ms-query-cap", type=int, default=700)
    parser.add_argument("--covid-query-cap", type=int, default=300)
    args = parser.parse_args()

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    m0_dir = INTERMEDIATES_DIR / "m0"

    # Load M0 verified metadata & feature tables
    covid_meta = pd.read_parquet(m0_dir / "covid_cell_metadata.parquet")
    covid_gene_map = pd.read_csv(m0_dir / "covid_gene_mapping.tsv", sep="\t", dtype=str)
    ms_meta = pd.read_parquet(m0_dir / "ms_cell_metadata.parquet")
    ms_gene_map = pd.read_csv(m0_dir / "ms_gene_mapping.tsv", sep="\t", dtype=str)

    # Shared unique HGNC gene space
    covid_agg, covid_hgnc, _ = build_hgnc_aggregation_matrix(covid_gene_map["raw_symbol"].to_numpy())
    ms_agg_tmp, ms_hgnc, _ = build_hgnc_aggregation_matrix(ms_gene_map["raw_symbol"].to_numpy())
    del ms_agg_tmp
    shared_genes = sorted(set(covid_hgnc) & set(ms_hgnc))
    print(f"[m3b_export] Shared harmonized HGNC genes: {len(shared_genes)}")

    pd.DataFrame({"gene_symbol": shared_genes}).to_csv(
        out_dir / "shared_hgnc_genes.tsv", sep="\t", index=False, header=False
    )

    cov_pos_map = {g: i for i, g in enumerate(covid_hgnc)}
    cov_shared_cols = np.array([cov_pos_map[g] for g in shared_genes], dtype=np.int64)
    cov_agg_shared = covid_agg[:, cov_shared_cols].tocsc()
    cov_rna_pos = covid_gene_map["raw_var_pos"].astype(int).to_numpy()
    h5ad_path = DATA_DIR / "covid" / "covid_portal_210320_with_raw.h5ad"

    # Load MS sparse matrix once
    ms_csr, ms_agg_shared = load_ms_csr_and_shared_agg(ms_gene_map, shared_genes)

    # =========================================================================
    # Subset 1: COVID-19 CTRL Reference (balanced by donor x 6 major cell types)
    # =========================================================================
    covid_meta["orig_row_idx"] = np.arange(len(covid_meta), dtype=np.int64)
    covid_ref_pool = covid_meta.loc[
        covid_meta["is_qualifying_pbmc"].to_numpy(dtype=bool)
        & (covid_meta["group"] == "CTRL")
        & covid_meta["canonical_cell_type"].isin(CANONICAL_MAJOR_POPULATIONS)
    ].reset_index(drop=True)
    cov_ref_pos = sample_reference_balanced(
        covid_ref_pool,
        donor_col="donor_id",
        ct_col="canonical_cell_type",
        cap_per_donor_ct=args.covid_ref_cap,
        seed=args.seed,
    )
    cov_ref_df = covid_ref_pool.iloc[cov_ref_pos].sort_values("orig_row_idx").reset_index(drop=True)
    cov_ref_rows = cov_ref_df["orig_row_idx"].to_numpy(dtype=np.int64)
    cov_ref_mat = extract_covid_shared_matrix(h5ad_path, cov_ref_rows, cov_rna_pos, cov_agg_shared)
    write_mtx_gz(cov_ref_mat, out_dir / "covid_ctrl_ref_counts.mtx.gz")
    cov_ref_meta_out = pd.DataFrame(
        {
            "cell_id": cov_ref_df["barcode"].astype(str),
            "donor_id": cov_ref_df["donor_id"].astype(str),
            "group": cov_ref_df["group"].astype(str),
            "canonical_cell_type": cov_ref_df["canonical_cell_type"].astype(str),
            "author_cell_type": cov_ref_df["author_cell_type"].astype(str),
        }
    )
    atomic_write_tsv(cov_ref_meta_out, out_dir / "covid_ctrl_ref_metadata.tsv")
    print(f"[m3b_export] COVID CTRL reference: {cov_ref_mat.shape} (genes x cells)")

    # =========================================================================
    # Subset 2: MS Query (donor-balanced UNSTRATIFIED random sampling; NO labels)
    # =========================================================================
    ms_qual_mask = ms_meta["is_qualifying_pbmc"].to_numpy(dtype=bool)
    ms_qual_all = ms_meta.loc[ms_qual_mask].reset_index(drop=True)
    # Construct label-blind sampling frame for query
    ms_query_blind = pd.DataFrame(
        {
            "cell_id": ms_qual_all["cell_names"].astype(str),
            "donor_id": ms_qual_all["donor"].astype(str),
            "group": ms_qual_all["group"].astype(str),
            "cohort_subset": np.where(
                ms_qual_all["group"].isin(["MS2", "HI2"]), "MS2_vs_HI2", "MS1_vs_HI1"
            ),
            "mtx_row_idx": ms_qual_all["mtx_row_idx"].to_numpy(dtype=np.int64),
        }
    )
    ms_q_pos = sample_query_unstratified(
        ms_query_blind, donor_col="donor_id", cap_per_donor=args.ms_query_cap, seed=args.seed + 1
    )
    ms_q_blind_sel = ms_query_blind.iloc[ms_q_pos].reset_index(drop=True)
    ms_q_mtx_rows = ms_q_blind_sel["mtx_row_idx"].to_numpy(dtype=np.int64)
    ms_q_mat = (ms_csr[ms_q_mtx_rows, :] @ ms_agg_shared).T.tocsc()
    write_mtx_gz(ms_q_mat, out_dir / "ms_query_counts.mtx.gz")
    atomic_write_tsv(
        ms_q_blind_sel[["cell_id", "donor_id", "group", "cohort_subset"]],
        out_dir / "ms_query_metadata.tsv",
    )

    # Isolate MS query author evaluation labels in separate file (read ONLY post-mapping)
    ms_q_labels = ms_qual_all.iloc[ms_q_pos]
    assert np.array_equal(ms_q_labels["cell_names"].astype(str).to_numpy(), ms_q_blind_sel["cell_id"].to_numpy())
    ms_eval_df = pd.DataFrame(
        {
            "cell_id": ms_q_labels["cell_names"].astype(str),
            "donor_id": ms_q_labels["donor"].astype(str),
            "group": ms_q_labels["group"].astype(str),
            "cohort_subset": ms_q_blind_sel["cohort_subset"].astype(str),
            "true_canonical_cell_type": ms_q_labels["canonical_cell_type"].astype(str),
            "author_cell_type": ms_q_labels["author_cell_type"].astype(str),
        }
    )
    atomic_write_tsv(ms_eval_df, out_dir / "ms_query_eval_labels.tsv")
    print(f"[m3b_export] MS query (unstratified): {ms_q_mat.shape} (genes x cells)")

    # =========================================================================
    # Subset 3: MS HI2 Reference (balanced by donor x 6 major cell types)
    # =========================================================================
    ms_ref_pool = ms_qual_all.loc[
        (ms_qual_all["group"] == "HI2")
        & ms_qual_all["canonical_cell_type"].isin(CANONICAL_MAJOR_POPULATIONS)
    ].reset_index(drop=True)
    ms_ref_pos = sample_reference_balanced(
        ms_ref_pool,
        donor_col="donor",
        ct_col="canonical_cell_type",
        cap_per_donor_ct=args.ms_ref_cap,
        seed=args.seed + 2,
    )
    ms_ref_df = ms_ref_pool.iloc[ms_ref_pos].reset_index(drop=True)
    ms_ref_rows = ms_ref_df["mtx_row_idx"].to_numpy(dtype=np.int64)
    ms_ref_mat = (ms_csr[ms_ref_rows, :] @ ms_agg_shared).T.tocsc()
    write_mtx_gz(ms_ref_mat, out_dir / "ms_hi2_ref_counts.mtx.gz")
    ms_ref_meta_out = pd.DataFrame(
        {
            "cell_id": ms_ref_df["cell_names"].astype(str),
            "donor_id": ms_ref_df["donor"].astype(str),
            "group": ms_ref_df["group"].astype(str),
            "canonical_cell_type": ms_ref_df["canonical_cell_type"].astype(str),
            "author_cell_type": ms_ref_df["author_cell_type"].astype(str),
        }
    )
    atomic_write_tsv(ms_ref_meta_out, out_dir / "ms_hi2_ref_metadata.tsv")
    print(f"[m3b_export] MS HI2 reference: {ms_ref_mat.shape} (genes x cells)")

    # =========================================================================
    # Subset 4: COVID-19 Query (donor-balanced UNSTRATIFIED random sampling; NO labels)
    # =========================================================================
    cov_qual_mask = covid_meta["is_qualifying_pbmc"].to_numpy(dtype=bool)
    cov_qual_all = covid_meta.loc[cov_qual_mask].reset_index(drop=True)
    cov_query_blind = pd.DataFrame(
        {
            "cell_id": cov_qual_all["barcode"].astype(str),
            "donor_id": cov_qual_all["donor_id"].astype(str),
            "group": cov_qual_all["group"].astype(str),
            "cohort_subset": "COVID_vs_CTRL",
            "orig_row_idx": cov_qual_all["orig_row_idx"].to_numpy(dtype=np.int64),
        }
    )
    cov_q_pos = sample_query_unstratified(
        cov_query_blind, donor_col="donor_id", cap_per_donor=args.covid_query_cap, seed=args.seed + 3
    )
    cov_q_blind_sel = (
        cov_query_blind.iloc[cov_q_pos].sort_values("orig_row_idx").reset_index(drop=True)
    )
    cov_q_rows = cov_q_blind_sel["orig_row_idx"].to_numpy(dtype=np.int64)
    cov_q_mat = extract_covid_shared_matrix(h5ad_path, cov_q_rows, cov_rna_pos, cov_agg_shared)
    write_mtx_gz(cov_q_mat, out_dir / "covid_query_counts.mtx.gz")
    atomic_write_tsv(
        cov_q_blind_sel[["cell_id", "donor_id", "group", "cohort_subset"]],
        out_dir / "covid_query_metadata.tsv",
    )

    # Isolate COVID query author evaluation labels in separate file (read ONLY post-mapping)
    cov_q_labels = (
        cov_qual_all.iloc[cov_q_pos].sort_values("orig_row_idx").reset_index(drop=True)
    )
    assert np.array_equal(cov_q_labels["barcode"].astype(str).to_numpy(), cov_q_blind_sel["cell_id"].to_numpy())
    cov_eval_df = pd.DataFrame(
        {
            "cell_id": cov_q_labels["barcode"].astype(str),
            "donor_id": cov_q_labels["donor_id"].astype(str),
            "group": cov_q_labels["group"].astype(str),
            "cohort_subset": "COVID_vs_CTRL",
            "true_canonical_cell_type": cov_q_labels["canonical_cell_type"].astype(str),
            "author_cell_type": cov_q_labels["author_cell_type"].astype(str),
        }
    )
    atomic_write_tsv(cov_eval_df, out_dir / "covid_query_eval_labels.tsv")
    print(f"[m3b_export] COVID query (unstratified): {cov_q_mat.shape} (genes x cells)")

    summary = {
        "n_shared_genes": len(shared_genes),
        "covid_ctrl_ref_cells": int(cov_ref_mat.shape[1]),
        "covid_ctrl_ref_donors": int(cov_ref_meta_out["donor_id"].nunique()),
        "covid_ctrl_ref_counts": cov_ref_meta_out["canonical_cell_type"].value_counts().to_dict(),
        "ms_query_cells": int(ms_q_mat.shape[1]),
        "ms_query_donors": int(ms_q_blind_sel["donor_id"].nunique()),
        "ms_hi2_ref_cells": int(ms_ref_mat.shape[1]),
        "ms_hi2_ref_donors": int(ms_ref_meta_out["donor_id"].nunique()),
        "ms_hi2_ref_counts": ms_ref_meta_out["canonical_cell_type"].value_counts().to_dict(),
        "covid_query_cells": int(cov_q_mat.shape[1]),
        "covid_query_donors": int(cov_q_blind_sel["donor_id"].nunique()),
    }
    with open(out_dir / "m3b_subset_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    print("[m3b_export] Summary:", json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
