"""Prepare shared-HGNC sparse dgCMatrix chunks on scratch for memory-safe UCell scoring.

Reads COVID-19 (/layers/raw via chunked h5py CSR) and MS (10x matrix.mtx CSR)
using verified M0 cell metadata and HGNC mappings, restricts both cohorts to
their exact shared human HGNC gene universe, and writes <=20,000-cell sparse
CSC binary chunks under $SCRATCH_ROOT/intermediates/m3c/chunks/ so R never loads
multi-gigabyte raw archives.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import io as sp_io
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.cell_types import CANONICAL_ALL_PBMC
from python.common.io import (
    DATA_DIR,
    INTERMEDIATES_DIR,
    atomic_write_tsv,
    build_hgnc_aggregation_matrix,
    get_h5_matrix_shape,
    iter_csr_chunks,
    read_h5_dataframe,
)


def write_csc_chunk(
    chunk_dir: Path,
    mat_cells_by_genes: sparse.csr_matrix,
    cells_df: pd.DataFrame,
) -> int:
    """Transpose (cells x genes) -> (genes x cells) CSC and write binary dgCMatrix files."""
    chunk_dir.mkdir(parents=True, exist_ok=True)
    mat_csc = mat_cells_by_genes.T.tocsc()
    mat_csc.eliminate_zeros()
    mat_csc.sort_indices()

    nnz = int(mat_csc.nnz)
    if nnz >= 2_000_000_000:
        raise OverflowError(f"Chunk nnz={nnz} exceeds int32 dgCMatrix limit")

    mat_csc.indptr.astype(np.int32).tofile(chunk_dir / "p.bin")
    mat_csc.indices.astype(np.int32).tofile(chunk_dir / "i.bin")
    mat_csc.data.astype(np.float64).tofile(chunk_dir / "x.bin")
    atomic_write_tsv(cells_df, chunk_dir / "cells.tsv")
    return nnz


def build_shared_aggregator(
    raw_symbols: np.ndarray,
    shared_genes: list[str],
) -> sparse.csc_matrix:
    """Build (n_raw_rna_features x n_shared_genes) aggregator in exact shared_genes order."""
    agg_all, unique_hgnc, _ = build_hgnc_aggregation_matrix(raw_symbols)
    hgnc_idx = {sym: idx for idx, sym in enumerate(unique_hgnc)}
    col_indices = np.array([hgnc_idx[g] for g in shared_genes], dtype=np.int64)
    return agg_all[:, col_indices].tocsc()


def prepare_covid_chunks(
    m0_dir: Path,
    chunks_root: Path,
    shared_genes: list[str],
    chunk_size: int,
) -> list[dict]:
    h5ad_path = DATA_DIR / "covid" / "covid_portal_210320_with_raw.h5ad"
    cell_meta = pd.read_parquet(m0_dir / "covid_cell_metadata.parquet")
    gene_map = pd.read_csv(m0_dir / "covid_gene_mapping.tsv", sep="\t", dtype=str)

    qual_mask = cell_meta["is_qualifying_pbmc"].to_numpy(dtype=bool)
    assert int(qual_mask.sum()) == 553807, f"Expected 553,807 COVID qual cells, got {int(qual_mask.sum())}"
    assert cell_meta.loc[qual_mask, "canonical_cell_type"].isin(CANONICAL_ALL_PBMC).all()

    rna_pos = gene_map["raw_var_pos"].astype(int).to_numpy()
    agg_shared = build_shared_aggregator(gene_map["raw_symbol"].to_numpy(), shared_genes)
    n_genes = len(shared_genes)

    barcodes = cell_meta["barcode"].astype(str).to_numpy()
    donors = cell_meta["donor_id"].astype(str).to_numpy()
    groups = cell_meta["group"].astype(str).to_numpy()
    cell_types = cell_meta["canonical_cell_type"].astype(str).to_numpy()

    manifest_rows: list[dict] = []
    chunk_idx = 0

    with h5py.File(h5ad_path, "r") as f:
        obs_df = read_h5_dataframe(f["obs"])
        assert len(obs_df) == len(cell_meta)
        assert np.array_equal(obs_df.index.astype(str).to_numpy(), barcodes)

        raw_x_group = f["layers/raw"]
        n_obs, n_vars_raw, _ = get_h5_matrix_shape(raw_x_group)

        for start, end, chunk in iter_csr_chunks(raw_x_group, n_obs, n_vars_raw, chunk_size=chunk_size):
            q_local = np.flatnonzero(qual_mask[start:end])
            if q_local.size == 0:
                continue

            sub_rna = chunk[q_local, :][:, rna_pos]
            if sub_rna.data.size > 0:
                assert np.all(np.isfinite(sub_rna.data))
                assert float(sub_rna.data.min()) >= 0.0
                assert float(np.max(np.abs(sub_rna.data - np.rint(sub_rna.data)))) == 0.0
            sub_rna_int = sub_rna.copy()
            sub_rna_int.data = np.rint(sub_rna_int.data).astype(np.int64)

            sub_shared = (sub_rna_int @ agg_shared).tocsr()
            q_global = start + q_local
            cells_df = pd.DataFrame(
                {
                    "barcode": barcodes[q_global],
                    "donor_id": donors[q_global],
                    "group": groups[q_global],
                    "cohort_arm": "primary",
                    "is_primary": "TRUE",
                    "cell_type": cell_types[q_global],
                }
            )

            chunk_id = f"covid_{chunk_idx:04d}"
            cdir = chunks_root / "covid" / chunk_id
            nnz = write_csc_chunk(cdir, sub_shared, cells_df)
            manifest_rows.append(
                {
                    "dataset_key": "covid",
                    "dataset": "COVID19_EMTAB10026",
                    "chunk_id": chunk_id,
                    "n_cells": int(len(cells_df)),
                    "n_genes": int(n_genes),
                    "nnz": int(nnz),
                    "chunk_dir": str(cdir),
                }
            )
            chunk_idx += 1

    print(
        f"[m3c_prepare_ucell:covid] Wrote {len(manifest_rows)} chunks covering "
        f"{sum(r['n_cells'] for r in manifest_rows)} cells x {n_genes} shared genes."
    )
    return manifest_rows


def locate_unified_mtx_dir(extracted_dir: Path) -> Path:
    for p in sorted(extracted_dir.rglob("matrix.mtx*")):
        if p.is_file():
            return p.parent
    raise FileNotFoundError(f"Could not find matrix.mtx in {extracted_dir}")


def prepare_ms_chunks(
    m0_dir: Path,
    chunks_root: Path,
    shared_genes: list[str],
    chunk_size: int,
) -> list[dict]:
    extracted_dir = DATA_DIR / "ms" / "extracted"
    mtx_dir = locate_unified_mtx_dir(extracted_dir)
    mtx_file = next(p for p in mtx_dir.iterdir() if p.name.startswith("matrix.mtx"))
    bc_file = next(p for p in mtx_dir.iterdir() if p.name.startswith("barcodes.tsv"))

    cell_meta = pd.read_parquet(m0_dir / "ms_cell_metadata.parquet")
    gene_map = pd.read_csv(m0_dir / "ms_gene_mapping.tsv", sep="\t", dtype=str)
    barcodes_mtx = pd.read_csv(bc_file, sep="\t", header=None, dtype=str)[0].to_numpy()

    qual_df = cell_meta.loc[cell_meta["is_qualifying_pbmc"].to_numpy(dtype=bool)].copy()
    qual_df = qual_df.sort_values("mtx_row_idx", kind="mergesort").reset_index(drop=True)
    assert qual_df["canonical_cell_type"].isin(CANONICAL_ALL_PBMC).all()
    assert qual_df["group"].isin(["MS2", "HI2", "MS1", "HI1"]).all()

    qual_mtx_rows = qual_df["mtx_row_idx"].to_numpy(dtype=np.int64)
    assert np.array_equal(barcodes_mtx[qual_mtx_rows], qual_df["barcode_orig"].to_numpy())

    print(f"[m3c_prepare_ucell:ms] Reading {mtx_file} as sparse CSR...")
    coo = sp_io.mmread(str(mtx_file))
    csr_cells = coo.T.tocsr()
    del coo
    assert csr_cells.shape[0] == len(barcodes_mtx)
    assert csr_cells.shape[1] == len(gene_map)
    if csr_cells.data.size > 0:
        assert np.all(np.isfinite(csr_cells.data))
        assert float(csr_cells.data.min()) >= 0.0
        assert float(np.max(np.abs(csr_cells.data - np.rint(csr_cells.data)))) == 0.0
    csr_cells.data = np.rint(csr_cells.data).astype(np.int64)

    agg_shared = build_shared_aggregator(gene_map["raw_symbol"].to_numpy(), shared_genes)
    n_genes = len(shared_genes)

    barcodes = qual_df["barcode_orig"].astype(str).to_numpy()
    donors = qual_df["donor"].astype(str).to_numpy()
    groups = qual_df["group"].astype(str).to_numpy()
    is_prim_arr = qual_df["is_primary_ms"].to_numpy(dtype=bool)
    cohort_arms = np.where(is_prim_arr, "primary", "secondary")
    is_prim_str = np.where(is_prim_arr, "TRUE", "FALSE")
    cell_types = qual_df["canonical_cell_type"].astype(str).to_numpy()

    manifest_rows: list[dict] = []
    chunk_idx = 0
    for s in range(0, len(qual_df), chunk_size):
        e = min(s + chunk_size, len(qual_df))
        rows_slice = qual_mtx_rows[s:e]
        sub_shared = (csr_cells[rows_slice, :] @ agg_shared).tocsr()

        cells_df = pd.DataFrame(
            {
                "barcode": barcodes[s:e],
                "donor_id": donors[s:e],
                "group": groups[s:e],
                "cohort_arm": cohort_arms[s:e],
                "is_primary": is_prim_str[s:e],
                "cell_type": cell_types[s:e],
            }
        )
        chunk_id = f"ms_{chunk_idx:04d}"
        cdir = chunks_root / "ms" / chunk_id
        nnz = write_csc_chunk(cdir, sub_shared, cells_df)
        manifest_rows.append(
            {
                "dataset_key": "ms",
                "dataset": "MS_GSE144744",
                "chunk_id": chunk_id,
                "n_cells": int(len(cells_df)),
                "n_genes": int(n_genes),
                "nnz": int(nnz),
                "chunk_dir": str(cdir),
            }
        )
        chunk_idx += 1

    print(
        f"[m3c_prepare_ucell:ms] Wrote {len(manifest_rows)} chunks covering "
        f"{sum(r['n_cells'] for r in manifest_rows)} cells "
        f"(primary={int(is_prim_arr.sum())}, secondary={int((~is_prim_arr).sum())}) x {n_genes} shared genes."
    )
    return manifest_rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--chunk-size", type=int, default=20000)
    parser.add_argument("--out-dir", type=Path, default=INTERMEDIATES_DIR / "m3c")
    args = parser.parse_args()

    m0_dir = INTERMEDIATES_DIR / "m0"
    out_dir = args.out_dir
    chunks_root = out_dir / "chunks"
    out_dir.mkdir(parents=True, exist_ok=True)
    chunks_root.mkdir(parents=True, exist_ok=True)

    cov_gm = pd.read_csv(m0_dir / "covid_gene_mapping.tsv", sep="\t", dtype=str)
    ms_gm = pd.read_csv(m0_dir / "ms_gene_mapping.tsv", sep="\t", dtype=str)

    cov_genes = sorted(set(cov_gm.loc[cov_gm["is_mapped_hgnc"] == "True", "hgnc_symbol"].dropna()))
    ms_genes = sorted(set(ms_gm.loc[ms_gm["is_mapped_hgnc"] == "True", "hgnc_symbol"].dropna()))
    shared_genes = sorted(set(cov_genes) & set(ms_genes))

    print(
        f"[m3c_prepare_ucell] Gene space: COVID={len(cov_genes)}, MS={len(ms_genes)}, "
        f"shared={len(shared_genes)}"
    )
    assert len(shared_genes) >= 1500, "Shared gene space must exceed UCell maxRank=1500"

    (out_dir / "covid_hgnc_genes.txt").write_text("\n".join(cov_genes) + "\n", encoding="utf-8")
    (out_dir / "ms_hgnc_genes.txt").write_text("\n".join(ms_genes) + "\n", encoding="utf-8")
    (out_dir / "shared_hgnc_genes.txt").write_text("\n".join(shared_genes) + "\n", encoding="utf-8")

    rows = []
    rows.extend(prepare_covid_chunks(m0_dir, chunks_root, shared_genes, chunk_size=args.chunk_size))
    rows.extend(prepare_ms_chunks(m0_dir, chunks_root, shared_genes, chunk_size=args.chunk_size))

    manifest_df = pd.DataFrame(rows)
    atomic_write_tsv(manifest_df, out_dir / "chunks_manifest.tsv")
    print(f"[m3c_prepare_ucell] Saved chunk manifest: {manifest_df.shape}")


if __name__ == "__main__":
    main()
