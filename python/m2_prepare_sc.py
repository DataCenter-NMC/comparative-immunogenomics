"""Prepare single-cell canonical marker verification, visualization UMAPs,
donor composition counts (6 pops + Other_PBMC), and donor-by-cell-type raw UMI pseudobulk.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import io as sp_io
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.cell_types import CANONICAL_ALL_PBMC, CANONICAL_MAJOR_POPULATIONS
from python.common.io import (
    DATA_DIR,
    INTERMEDIATES_DIR,
    atomic_write_tsv,
    build_hgnc_aggregation_matrix,
    get_h5_matrix_shape,
    iter_csr_chunks,
    read_h5_dataframe,
)

# Prespecified canonical marker verification panel (23 genes across 6 major populations)
MARKER_SPECS: list[tuple[str, str]] = [
    ("CD4_T", "CD3D"),
    ("CD4_T", "CD3E"),
    ("CD4_T", "CD4"),
    ("CD4_T", "IL7R"),
    ("CD4_T", "CCR7"),
    ("CD8_T", "CD8A"),
    ("CD8_T", "CD8B"),
    ("CD8_T", "GZMK"),
    ("CD8_T", "CCL5"),
    ("B", "MS4A1"),
    ("B", "CD79A"),
    ("B", "CD19"),
    ("NK", "NKG7"),
    ("NK", "GNLY"),
    ("NK", "NCAM1"),
    ("NK", "KLRD1"),
    ("Classical_Mono", "CD14"),
    ("Classical_Mono", "LYZ"),
    ("Classical_Mono", "S100A8"),
    ("Classical_Mono", "S100A9"),
    ("Nonclassical_Mono", "FCGR3A"),
    ("Nonclassical_Mono", "MS4A7"),
    ("Nonclassical_Mono", "LST1"),
]


def stratified_sample_positions(
    df: pd.DataFrame,
    group_cols: list[str],
    n_max: int = 40000,
    seed: int = 20261202,
) -> np.ndarray:
    """
    Deterministically sample up to n_max positional indices (0..len(df)-1) stratified by group_cols.
    Guarantees at least 1 cell from every non-empty stratum when n_strata <= n_max.
    """
    n_total = len(df)
    if n_total <= n_max:
        return np.arange(n_total, dtype=np.int64)

    rng = np.random.default_rng(seed)
    grouped = df.groupby(group_cols, sort=True, observed=True).indices
    strata_keys = sorted(grouped.keys())
    sizes = np.array([len(grouped[k]) for k in strata_keys], dtype=np.int64)
    n_strata = len(strata_keys)

    if n_strata <= n_max:
        base = np.ones(n_strata, dtype=np.int64)
        remaining = n_max - n_strata
        weights = np.maximum(0, sizes - 1).astype(np.float64)
        if weights.sum() > 0 and remaining > 0:
            exact = remaining * (weights / weights.sum())
            add = np.floor(exact).astype(np.int64)
            add = np.minimum(add, sizes - base)
            alloc = base + add
            leftover = n_max - int(alloc.sum())
            if leftover > 0:
                frac = exact - add
                order = np.argsort(-frac, kind="mergesort")
                for idx in order:
                    if leftover <= 0:
                        break
                    if alloc[idx] < sizes[idx]:
                        alloc[idx] += 1
                        leftover -= 1
        else:
            alloc = base
    else:
        exact = n_max * (sizes / float(n_total))
        alloc = np.floor(exact).astype(np.int64)
        leftover = n_max - int(alloc.sum())
        if leftover > 0:
            order = np.argsort(-(exact - alloc), kind="mergesort")
            for idx in order[:leftover]:
                alloc[idx] += 1

    chosen: list[np.ndarray] = []
    for k, take_n in zip(strata_keys, alloc):
        if take_n <= 0:
            continue
        pos_arr = np.sort(np.asarray(grouped[k], dtype=np.int64))
        if take_n >= len(pos_arr):
            chosen.append(pos_arr)
        else:
            sel = rng.choice(pos_arr, size=int(take_n), replace=False)
            chosen.append(np.sort(sel))

    out = np.sort(np.concatenate(chosen))
    assert len(out) <= n_max
    return out


def build_marker_table(
    dataset_name: str,
    ct_counts: dict[str, int],
    sum_log1p: dict[str, np.ndarray],
    n_expr: dict[str, np.ndarray],
    marker_to_idx: dict[str, int],
) -> pd.DataFrame:
    rows: list[dict] = []
    for ct in CANONICAL_ALL_PBMC:
        n_c = int(ct_counts.get(ct, 0))
        for exp_pop, gene in MARKER_SPECS:
            if gene not in marker_to_idx or n_c == 0:
                pct_val = np.nan
                mean_val = np.nan
            else:
                m_idx = marker_to_idx[gene]
                pct_val = round(100.0 * float(n_expr[ct][m_idx]) / float(n_c), 4)
                mean_val = round(float(sum_log1p[ct][m_idx]) / float(n_c), 6)
            rows.append(
                {
                    "dataset": dataset_name,
                    "cell_type": ct,
                    "marker_gene": gene,
                    "expected_population": exp_pop,
                    "n_cells": n_c,
                    "pct_expressing": pct_val,
                    "mean_log1p": mean_val,
                }
            )
    return pd.DataFrame(rows)


def prepare_covid(out_dir: Path, seed: int, max_umap_cells: int) -> None:
    dataset_name = "COVID19_EMTAB10026"
    m0_dir = INTERMEDIATES_DIR / "m0"
    h5ad_path = DATA_DIR / "covid" / "covid_portal_210320_with_raw.h5ad"

    cell_meta = pd.read_parquet(m0_dir / "covid_cell_metadata.parquet")
    donor_meta = pd.read_csv(m0_dir / "covid_donor_metadata.tsv", sep="\t", dtype=str)
    gene_map = pd.read_csv(m0_dir / "covid_gene_mapping.tsv", sep="\t", dtype=str)

    print(f"[m2_prepare_sc:covid] Loaded cell_meta={cell_meta.shape}, donor_meta={donor_meta.shape}")

    qual_mask = cell_meta["is_qualifying_pbmc"].to_numpy(dtype=bool)
    qual_df = cell_meta.loc[qual_mask].reset_index(drop=True)
    assert qual_df["canonical_cell_type"].isin(CANONICAL_ALL_PBMC).all()
    assert set(qual_df["donor_id"]) == set(donor_meta["donor_id"])

    # 1. Donor composition counts across all 7 categories (6 major + Other_PBMC)
    donor_group_map = dict(zip(donor_meta["donor_id"], donor_meta["group"]))
    cnt_series = qual_df.groupby(["donor_id", "canonical_cell_type"], observed=True).size()
    comp_rows: list[dict] = []
    for d in sorted(donor_meta["donor_id"]):
        grp = donor_group_map[d]
        d_counts = [int(cnt_series.get((d, ct), 0)) for ct in CANONICAL_ALL_PBMC]
        tot = sum(d_counts)
        for ct, n_c in zip(CANONICAL_ALL_PBMC, d_counts):
            comp_rows.append(
                {
                    "dataset": dataset_name,
                    "donor_id": d,
                    "group": grp,
                    "cell_type": ct,
                    "n_cells": n_c,
                    "total_qualifying_cells": tot,
                }
            )
    comp_df = pd.DataFrame(comp_rows)
    atomic_write_tsv(comp_df, out_dir / "covid_donor_celltype_counts.tsv")
    print(f"[m2_prepare_sc:covid] Saved donor composition counts: {comp_df.shape}")

    # 2. Downsampled visualization UMAP (<= 40,000 qualifying cells, author UMAP coords)
    pos_umap = stratified_sample_positions(
        qual_df, ["donor_id", "canonical_cell_type"], n_max=max_umap_cells, seed=seed
    )
    umap_cols = [
        "barcode",
        "donor_id",
        "group",
        "canonical_cell_type",
        "author_cell_type",
        "author_umap_1",
        "author_umap_2",
    ]
    umap_df = qual_df.iloc[pos_umap][umap_cols].copy()
    umap_df.to_csv(out_dir / "covid_umap_viz.tsv.gz", sep="\t", index=False, compression="gzip")
    print(f"[m2_prepare_sc:covid] Exported downsampled author UMAP: {umap_df.shape}")

    # 3. Single chunked CSR pass over /layers/raw for markers + cell-type pseudobulk
    rna_pos = gene_map["raw_var_pos"].astype(int).to_numpy()
    raw_symbols = gene_map["raw_symbol"].to_numpy()
    agg_mat, unique_hgnc, mapped_mask = build_hgnc_aggregation_matrix(raw_symbols)
    hgnc_idx = {sym: i for i, sym in enumerate(unique_hgnc)}

    marker_genes_unique = sorted({g for _, g in MARKER_SPECS if g in hgnc_idx})
    marker_hgnc_cols = np.array([hgnc_idx[g] for g in marker_genes_unique], dtype=np.int64)
    marker_to_idx = {g: i for i, g in enumerate(marker_genes_unique)}

    # Spot-check gene at native feature level
    spot_gene = "LYZ" if "LYZ" in hgnc_idx else marker_genes_unique[0]
    spot_native_mask = (gene_map["hgnc_symbol"].to_numpy() == spot_gene)
    spot_hgnc_col = hgnc_idx[spot_gene]

    # Define non-empty (donor, cell_type) pseudobulk columns for the 6 major populations
    major_mask = qual_mask & cell_meta["canonical_cell_type"].isin(CANONICAL_MAJOR_POPULATIONS).to_numpy()
    pb_col_records: list[dict] = []
    pb_pair_to_col: dict[tuple[str, str], int] = {}
    major_counts = (
        cell_meta.loc[major_mask]
        .groupby(["donor_id", "canonical_cell_type"], observed=True)
        .size()
    )
    for d in sorted(donor_meta["donor_id"]):
        grp = donor_group_map[d]
        for ct in CANONICAL_MAJOR_POPULATIONS:
            n_c = int(major_counts.get((d, ct), 0))
            if n_c > 0:
                col_idx = len(pb_col_records)
                col_id = f"{d}__{ct}"
                pb_pair_to_col[(d, ct)] = col_idx
                pb_col_records.append(
                    {
                        "col_id": col_id,
                        "dataset": dataset_name,
                        "donor_id": d,
                        "group": grp,
                        "cell_type": ct,
                        "n_cells": n_c,
                    }
                )
    pb_cols_df = pd.DataFrame(pb_col_records)
    n_pb_cols = len(pb_cols_df)
    n_hgnc = len(unique_hgnc)

    # Map every cell row (0..n_obs-1) to its pseudobulk col index (-1 if not in 6 major qual)
    row_pb_col = np.full(len(cell_meta), -1, dtype=np.int64)
    major_indices = np.flatnonzero(major_mask)
    major_donors = cell_meta["donor_id"].to_numpy()[major_indices]
    major_cts = cell_meta["canonical_cell_type"].to_numpy()[major_indices]
    row_pb_col[major_indices] = np.array(
        [pb_pair_to_col[(d, ct)] for d, ct in zip(major_donors, major_cts)],
        dtype=np.int64,
    )

    cell_cts_all = cell_meta["canonical_cell_type"].to_numpy()
    cell_lib_all = cell_meta["n_umi_rna"].to_numpy(dtype=np.float64)

    ct_counts = {ct: int((qual_df["canonical_cell_type"] == ct).sum()) for ct in CANONICAL_ALL_PBMC}
    sum_log1p = {ct: np.zeros(len(marker_genes_unique), dtype=np.float64) for ct in CANONICAL_ALL_PBMC}
    n_expr = {ct: np.zeros(len(marker_genes_unique), dtype=np.int64) for ct in CANONICAL_ALL_PBMC}

    pb_mat = np.zeros((n_pb_cols, n_hgnc), dtype=np.int64)
    native_mapped_sums = np.zeros(n_pb_cols, dtype=np.int64)
    native_all_rna_sums = np.zeros(n_pb_cols, dtype=np.int64)
    native_spot_sums = np.zeros(n_pb_cols, dtype=np.int64)

    with h5py.File(h5ad_path, "r") as f:
        obs_df = read_h5_dataframe(f["obs"])
        assert len(obs_df) == len(cell_meta), "obs length mismatch"
        assert np.array_equal(obs_df.index.astype(str).to_numpy(), cell_meta["barcode"].to_numpy())

        raw_x_group = f["layers/raw"]
        n_obs, n_vars_raw, _ = get_h5_matrix_shape(raw_x_group)
        raw_var = read_h5_dataframe(f["raw/var"]) if ("raw" in f and "var" in f["raw"]) else read_h5_dataframe(f["var"])
        assert len(raw_var) == n_vars_raw

        for start, end, chunk in iter_csr_chunks(raw_x_group, n_obs, n_vars_raw, chunk_size=10000):
            chunk_rna = chunk[:, rna_pos]
            if chunk_rna.data.size > 0:
                assert np.all(np.isfinite(chunk_rna.data))
                assert float(chunk_rna.data.min()) >= 0.0
                assert float(np.max(np.abs(chunk_rna.data - np.rint(chunk_rna.data)))) == 0.0
            chunk_rna_int = chunk_rna.copy()
            chunk_rna_int.data = np.rint(chunk_rna_int.data).astype(np.int64)

            # Markers on qualifying cells in chunk
            q_local = np.flatnonzero(qual_mask[start:end])
            if q_local.size > 0:
                q_global = start + q_local
                chunk_q_hgnc = (chunk_rna_int[q_local, :] @ agg_mat).tocsr()
                m_dense = chunk_q_hgnc[:, marker_hgnc_cols].toarray().astype(np.float64)
                libs = np.maximum(1.0, cell_lib_all[q_global])
                log1p_vals = np.log1p(m_dense * (10000.0 / libs[:, None]))
                cts_q = cell_cts_all[q_global]
                for ct in CANONICAL_ALL_PBMC:
                    ct_mask = cts_q == ct
                    if np.any(ct_mask):
                        sum_log1p[ct] += log1p_vals[ct_mask].sum(axis=0)
                        n_expr[ct] += (m_dense[ct_mask] > 0.0).sum(axis=0, dtype=np.int64)

            # Pseudobulk on 6 major population cells in chunk
            pb_sub_cols = row_pb_col[start:end]
            pb_local = np.flatnonzero(pb_sub_cols >= 0)
            if pb_local.size > 0:
                pb_targets = pb_sub_cols[pb_local]
                ones = np.ones(pb_local.size, dtype=np.int64)
                g_mat = sparse.csr_matrix(
                    (ones, (np.arange(pb_local.size, dtype=np.int64), pb_targets)),
                    shape=(pb_local.size, n_pb_cols),
                    dtype=np.int64,
                )
                sub_rna = chunk_rna_int[pb_local, :]
                sub_hgnc = (sub_rna @ agg_mat).tocsr()
                pb_mat += (g_mat.T @ sub_hgnc).toarray()

                row_all = np.asarray(sub_rna.sum(axis=1)).ravel().astype(np.int64)
                row_mapped = np.asarray(sub_rna[:, mapped_mask].sum(axis=1)).ravel().astype(np.int64)
                row_spot = np.asarray(sub_rna[:, spot_native_mask].sum(axis=1)).ravel().astype(np.int64)
                native_all_rna_sums += np.asarray(g_mat.T @ row_all).ravel().astype(np.int64)
                native_mapped_sums += np.asarray(g_mat.T @ row_mapped).ravel().astype(np.int64)
                native_spot_sums += np.asarray(g_mat.T @ row_spot).ravel().astype(np.int64)

    # Verify exact sum conservation (diff == 0) per (donor, cell_type)
    pb_hgnc_sums = pb_mat.sum(axis=1, dtype=np.int64)
    pb_spot_sums = pb_mat[:, spot_hgnc_col]
    cons_df = pb_cols_df.copy()
    cons_df["native_all_rna_umi"] = native_all_rna_sums
    cons_df["native_mapped_umi"] = native_mapped_sums
    cons_df["hgnc_pb_umi"] = pb_hgnc_sums
    cons_df["diff_mapped_vs_hgnc"] = pb_hgnc_sums - native_mapped_sums
    cons_df["spot_gene"] = spot_gene
    cons_df["native_spot_umi"] = native_spot_sums
    cons_df["hgnc_spot_umi"] = pb_spot_sums
    cons_df["diff_spot_gene"] = pb_spot_sums - native_spot_sums

    assert int(np.abs(cons_df["diff_mapped_vs_hgnc"]).max()) == 0, "COVID cell-type pseudobulk sum mismatch!"
    assert int(np.abs(cons_df["diff_spot_gene"]).max()) == 0, "COVID spot-gene sum mismatch!"
    atomic_write_tsv(cons_df, out_dir / "covid_celltype_pb_conservation.tsv")

    marker_df = build_marker_table(dataset_name, ct_counts, sum_log1p, n_expr, marker_to_idx)
    atomic_write_tsv(marker_df, out_dir / "covid_marker_verification.tsv")
    atomic_write_tsv(pb_cols_df, out_dir / "covid_celltype_pb_cols.tsv")

    # Save pseudobulk matrix: rows = unique_hgnc, cols = pb_cols_df["col_id"]
    pb_out = pd.DataFrame(pb_mat.T, columns=pb_cols_df["col_id"].tolist())
    pb_out.insert(0, "gene_symbol", unique_hgnc)
    pb_out.to_csv(out_dir / "covid_celltype_pseudobulk.tsv.gz", sep="\t", index=False, compression="gzip")
    print(
        f"[m2_prepare_sc:covid] Completed. Pseudobulk shape={pb_out.shape}, "
        f"max_diff={int(np.abs(cons_df['diff_mapped_vs_hgnc']).max())}"
    )


def locate_unified_mtx_dir(extracted_dir: Path) -> Path:
    for p in sorted(extracted_dir.rglob("matrix.mtx*")):
        if p.is_file():
            return p.parent
    raise FileNotFoundError(f"Could not find matrix.mtx in {extracted_dir}")


def prepare_ms(out_dir: Path, seed: int, max_umap_cells: int) -> None:
    dataset_name = "MS_GSE144744"
    m0_dir = INTERMEDIATES_DIR / "m0"
    extracted_dir = DATA_DIR / "ms" / "extracted"
    mtx_dir = locate_unified_mtx_dir(extracted_dir)
    mtx_file = next(p for p in mtx_dir.iterdir() if p.name.startswith("matrix.mtx"))
    bc_file = next(p for p in mtx_dir.iterdir() if p.name.startswith("barcodes.tsv"))

    cell_meta = pd.read_parquet(m0_dir / "ms_cell_metadata.parquet")
    donor_meta = pd.read_csv(m0_dir / "ms_donor_metadata.tsv", sep="\t", dtype=str)
    gene_map = pd.read_csv(m0_dir / "ms_gene_mapping.tsv", sep="\t", dtype=str)
    barcodes_mtx = pd.read_csv(bc_file, sep="\t", header=None, dtype=str)[0].to_numpy()

    print(f"[m2_prepare_sc:ms] Loaded cell_meta={cell_meta.shape}, donor_meta={donor_meta.shape}")

    # Filter donor_meta to secondary/primary RRMS + HI arms (MS2, HI2, MS1, HI1)
    sec_donors = donor_meta[donor_meta["group"].isin(["MS2", "HI2", "MS1", "HI1"])].copy()
    assert sec_donors["donor"].nunique() == len(sec_donors) == 41

    qual_mask = cell_meta["is_qualifying_pbmc"].to_numpy(dtype=bool)
    qual_df = cell_meta.loc[qual_mask].reset_index(drop=True)
    assert qual_df["canonical_cell_type"].isin(CANONICAL_ALL_PBMC).all()
    assert set(qual_df["donor"]) == set(sec_donors["donor"])

    # 1. Donor composition counts across all 7 categories (primary + secondary tagged cleanly)
    donor_group_map = dict(zip(sec_donors["donor"], sec_donors["group"]))
    cnt_series = qual_df.groupby(["donor", "canonical_cell_type"], observed=True).size()
    comp_rows: list[dict] = []
    for d in sorted(sec_donors["donor"]):
        grp = donor_group_map[d]
        is_prim = grp in ("MS2", "HI2")
        d_counts = [int(cnt_series.get((d, ct), 0)) for ct in CANONICAL_ALL_PBMC]
        tot = sum(d_counts)
        for ct, n_c in zip(CANONICAL_ALL_PBMC, d_counts):
            comp_rows.append(
                {
                    "dataset": dataset_name,
                    "donor_id": d,
                    "group": grp,
                    "is_primary_ms": "TRUE" if is_prim else "FALSE",
                    "cell_type": ct,
                    "n_cells": n_c,
                    "total_qualifying_cells": tot,
                }
            )
    comp_df = pd.DataFrame(comp_rows)
    atomic_write_tsv(comp_df, out_dir / "ms_donor_celltype_counts.tsv")
    print(f"[m2_prepare_sc:ms] Saved donor composition counts: {comp_df.shape}")

    # Load sparse matrix.mtx as CSR (cells x genes)
    print(f"[m2_prepare_sc:ms] Reading {mtx_file} as sparse CSR...")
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

    # Verify barcode alignment via mtx_row_idx
    qual_mtx_rows = qual_df["mtx_row_idx"].to_numpy(dtype=np.int64)
    assert np.array_equal(barcodes_mtx[qual_mtx_rows], qual_df["barcode_orig"].to_numpy())

    raw_symbols = gene_map["raw_symbol"].to_numpy()
    agg_mat, unique_hgnc, mapped_mask = build_hgnc_aggregation_matrix(raw_symbols)
    hgnc_idx = {sym: i for i, sym in enumerate(unique_hgnc)}

    # 2. Downsampled visualization-only Scanpy UMAP (<= 40,000 qualifying cells)
    pos_umap = stratified_sample_positions(
        qual_df, ["donor", "canonical_cell_type"], n_max=max_umap_cells, seed=seed
    )
    umap_sub_df = qual_df.iloc[pos_umap].reset_index(drop=True)
    umap_mtx_rows = umap_sub_df["mtx_row_idx"].to_numpy(dtype=np.int64)
    sub_hgnc_csr = (csr_cells[umap_mtx_rows, :] @ agg_mat).tocsr().astype(np.float32)

    adata = ad.AnnData(
        X=sub_hgnc_csr,
        obs=pd.DataFrame(
            {
                "donor_id": umap_sub_df["donor"].astype(str).to_numpy(),
                "group": umap_sub_df["group"].astype(str).to_numpy(),
                "canonical_cell_type": umap_sub_df["canonical_cell_type"].astype(str).to_numpy(),
            },
            index=umap_sub_df["barcode_orig"].astype(str).to_numpy(),
        ),
        var=pd.DataFrame(index=pd.Index(unique_hgnc, name="gene_symbol")),
    )
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=min(2000, adata.n_vars), flavor="seurat")
    adata_hvg = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata_hvg, max_value=10)
    sc.tl.pca(adata_hvg, n_comps=30, random_state=seed)
    sc.pp.neighbors(adata_hvg, n_neighbors=15, n_pcs=30, random_state=seed)
    sc.tl.umap(adata_hvg, random_state=seed)

    umap_coords = adata_hvg.obsm["X_umap"]
    umap_out = pd.DataFrame(
        {
            "barcode_orig": umap_sub_df["barcode_orig"].astype(str).to_numpy(),
            "donor_id": umap_sub_df["donor"].astype(str).to_numpy(),
            "group": umap_sub_df["group"].astype(str).to_numpy(),
            "is_primary_ms": np.where(umap_sub_df["is_primary_ms"].to_numpy(dtype=bool), "TRUE", "FALSE"),
            "canonical_cell_type": umap_sub_df["canonical_cell_type"].astype(str).to_numpy(),
            "author_cell_type": umap_sub_df["author_cell_type"].astype(str).to_numpy(),
            "umap_1": umap_coords[:, 0],
            "umap_2": umap_coords[:, 1],
        }
    )
    umap_out.to_csv(out_dir / "ms_umap_viz.tsv.gz", sep="\t", index=False, compression="gzip")
    print(f"[m2_prepare_sc:ms] Computed & exported Scanpy viz UMAP: {umap_out.shape}")
    del adata, adata_hvg, sub_hgnc_csr

    # 3. Canonical marker verification across qualifying MS PBMCs (chunked)
    marker_genes_unique = sorted({g for _, g in MARKER_SPECS if g in hgnc_idx})
    marker_hgnc_cols = np.array([hgnc_idx[g] for g in marker_genes_unique], dtype=np.int64)
    marker_to_idx = {g: i for i, g in enumerate(marker_genes_unique)}

    cell_umi_all = np.asarray(csr_cells.sum(axis=1)).ravel().astype(np.int64)
    ct_counts = {ct: int((qual_df["canonical_cell_type"] == ct).sum()) for ct in CANONICAL_ALL_PBMC}
    sum_log1p = {ct: np.zeros(len(marker_genes_unique), dtype=np.float64) for ct in CANONICAL_ALL_PBMC}
    n_expr = {ct: np.zeros(len(marker_genes_unique), dtype=np.int64) for ct in CANONICAL_ALL_PBMC}

    qual_cts = qual_df["canonical_cell_type"].to_numpy()
    qual_libs = np.maximum(1.0, cell_umi_all[qual_mtx_rows].astype(np.float64))
    chunk_sz = 20000
    for s in range(0, len(qual_df), chunk_sz):
        e = min(s + chunk_sz, len(qual_df))
        rows_chunk = qual_mtx_rows[s:e]
        sub_hgnc = (csr_cells[rows_chunk, :] @ agg_mat).tocsr()
        m_dense = sub_hgnc[:, marker_hgnc_cols].toarray().astype(np.float64)
        log1p_vals = np.log1p(m_dense * (10000.0 / qual_libs[s:e, None]))
        cts_c = qual_cts[s:e]
        for ct in CANONICAL_ALL_PBMC:
            ct_mask = cts_c == ct
            if np.any(ct_mask):
                sum_log1p[ct] += log1p_vals[ct_mask].sum(axis=0)
                n_expr[ct] += (m_dense[ct_mask] > 0.0).sum(axis=0, dtype=np.int64)

    marker_df = build_marker_table(dataset_name, ct_counts, sum_log1p, n_expr, marker_to_idx)
    atomic_write_tsv(marker_df, out_dir / "ms_marker_verification.tsv")

    # 4. Donor-by-cell-type raw UMI pseudobulk (6 major pops; MS1+MS2+HI1+HI2 tagged by is_primary_ms)
    major_qual = qual_df[qual_df["canonical_cell_type"].isin(CANONICAL_MAJOR_POPULATIONS)].copy()
    major_counts = major_qual.groupby(["donor", "canonical_cell_type"], observed=True).size()

    pb_col_records: list[dict] = []
    pb_pair_to_col: dict[tuple[str, str], int] = {}
    for d in sorted(sec_donors["donor"]):
        grp = donor_group_map[d]
        is_prim = grp in ("MS2", "HI2")
        for ct in CANONICAL_MAJOR_POPULATIONS:
            n_c = int(major_counts.get((d, ct), 0))
            if n_c > 0:
                col_idx = len(pb_col_records)
                col_id = f"{d}__{ct}"
                pb_pair_to_col[(d, ct)] = col_idx
                pb_col_records.append(
                    {
                        "col_id": col_id,
                        "dataset": dataset_name,
                        "donor_id": d,
                        "group": grp,
                        "is_primary_ms": "TRUE" if is_prim else "FALSE",
                        "cell_type": ct,
                        "n_cells": n_c,
                    }
                )
    pb_cols_df = pd.DataFrame(pb_col_records)
    n_pb_cols = len(pb_cols_df)
    n_hgnc = len(unique_hgnc)

    spot_gene = "LYZ" if "LYZ" in hgnc_idx else marker_genes_unique[0]
    spot_native_mask = (gene_map["hgnc_symbol"].to_numpy() == spot_gene)
    spot_hgnc_col = hgnc_idx[spot_gene]

    pb_mat = np.zeros((n_pb_cols, n_hgnc), dtype=np.int64)
    native_mapped_sums = np.zeros(n_pb_cols, dtype=np.int64)
    native_all_rna_sums = np.zeros(n_pb_cols, dtype=np.int64)
    native_spot_sums = np.zeros(n_pb_cols, dtype=np.int64)

    maj_mtx_rows = major_qual["mtx_row_idx"].to_numpy(dtype=np.int64)
    maj_targets = np.array(
        [pb_pair_to_col[(d, ct)] for d, ct in zip(major_qual["donor"], major_qual["canonical_cell_type"])],
        dtype=np.int64,
    )

    for s in range(0, len(major_qual), chunk_sz):
        e = min(s + chunk_sz, len(major_qual))
        r_idx = maj_mtx_rows[s:e]
        t_idx = maj_targets[s:e]
        ones = np.ones(e - s, dtype=np.int64)
        g_mat = sparse.csr_matrix(
            (ones, (np.arange(e - s, dtype=np.int64), t_idx)),
            shape=(e - s, n_pb_cols),
            dtype=np.int64,
        )
        sub_rna = csr_cells[r_idx, :]
        sub_hgnc = (sub_rna @ agg_mat).tocsr()
        pb_mat += (g_mat.T @ sub_hgnc).toarray()

        row_all = np.asarray(sub_rna.sum(axis=1)).ravel().astype(np.int64)
        row_mapped = np.asarray(sub_rna[:, mapped_mask].sum(axis=1)).ravel().astype(np.int64)
        row_spot = np.asarray(sub_rna[:, spot_native_mask].sum(axis=1)).ravel().astype(np.int64)
        native_all_rna_sums += np.asarray(g_mat.T @ row_all).ravel().astype(np.int64)
        native_mapped_sums += np.asarray(g_mat.T @ row_mapped).ravel().astype(np.int64)
        native_spot_sums += np.asarray(g_mat.T @ row_spot).ravel().astype(np.int64)

    pb_hgnc_sums = pb_mat.sum(axis=1, dtype=np.int64)
    pb_spot_sums = pb_mat[:, spot_hgnc_col]
    cons_df = pb_cols_df.copy()
    cons_df["native_all_rna_umi"] = native_all_rna_sums
    cons_df["native_mapped_umi"] = native_mapped_sums
    cons_df["hgnc_pb_umi"] = pb_hgnc_sums
    cons_df["diff_mapped_vs_hgnc"] = pb_hgnc_sums - native_mapped_sums
    cons_df["spot_gene"] = spot_gene
    cons_df["native_spot_umi"] = native_spot_sums
    cons_df["hgnc_spot_umi"] = pb_spot_sums
    cons_df["diff_spot_gene"] = pb_spot_sums - native_spot_sums

    assert int(np.abs(cons_df["diff_mapped_vs_hgnc"]).max()) == 0, "MS cell-type pseudobulk sum mismatch!"
    assert int(np.abs(cons_df["diff_spot_gene"]).max()) == 0, "MS spot-gene sum mismatch!"
    atomic_write_tsv(cons_df, out_dir / "ms_celltype_pb_conservation.tsv")
    atomic_write_tsv(pb_cols_df, out_dir / "ms_celltype_pb_cols.tsv")

    pb_out = pd.DataFrame(pb_mat.T, columns=pb_cols_df["col_id"].tolist())
    pb_out.insert(0, "gene_symbol", unique_hgnc)
    pb_out.to_csv(out_dir / "ms_celltype_pseudobulk.tsv.gz", sep="\t", index=False, compression="gzip")
    print(
        f"[m2_prepare_sc:ms] Completed. Pseudobulk shape={pb_out.shape}, "
        f"max_diff={int(np.abs(cons_df['diff_mapped_vs_hgnc']).max())}"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", required=True, choices=["covid", "ms"])
    parser.add_argument("--out-dir", type=Path, default=INTERMEDIATES_DIR / "m2")
    parser.add_argument("--seed", type=int, default=20261202)
    parser.add_argument("--max-umap-cells", type=int, default=40000)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    if args.dataset == "covid":
        prepare_covid(args.out_dir, seed=args.seed, max_umap_cells=args.max_umap_cells)
    else:
        prepare_ms(args.out_dir, seed=args.seed, max_umap_cells=args.max_umap_cells)


if __name__ == "__main__":
    main()
