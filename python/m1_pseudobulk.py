"""Whole-PBMC donor-level raw UMI pseudobulk aggregation with exact sum conservation checks."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import io as sp_io
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.io import (
    DATA_DIR,
    INTERMEDIATES_DIR,
    RESULTS_DIR,
    atomic_write_tsv,
    build_hgnc_aggregation_matrix,
    get_h5_matrix_shape,
    iter_csr_chunks,
    read_h5_column,
)


def parse_age_midpoint(val: object) -> float:
    s = str(val).strip()
    try:
        return float(s)
    except Exception:
        pass
    m = re.match(r"[\[(]\s*([0-9.]+)\s*,\s*([0-9.]+)\s*[\])]", s)
    if m:
        return 0.5 * (float(m.group(1)) + float(m.group(2)))
    return float("nan")


def sparse_to_int64_2d(mat: sparse.spmatrix) -> np.ndarray:
    """Convert a small aggregated donor-by-gene sparse matrix to int64 2D array without densifying cell matrices."""
    coo = mat.tocoo()
    out = np.zeros(coo.shape, dtype=np.int64)
    np.add.at(out, (coo.row, coo.col), coo.data.astype(np.int64))
    return out


def write_counts_tsv_gz(
    counts_genes_by_donors: np.ndarray,
    gene_symbols: list[str],
    donor_ids: list[str],
    out_path: Path,
) -> None:
    """Atomically write integer pseudobulk count matrix (genes x donors) to .tsv.gz."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(counts_genes_by_donors, columns=donor_ids)
    df.insert(0, "gene_symbol", gene_symbols)
    tmp_path = out_path.with_name(f"{out_path.name}.tmp.{os.getpid()}")
    df.to_csv(tmp_path, sep="\t", index=False, compression="gzip", encoding="utf-8")
    tmp_path.replace(out_path)


import os  # noqa: E402


def aggregate_covid(
    h5ad_path: Path,
    m0_dir: Path,
    out_dir: Path,
) -> pd.DataFrame:
    print("[m1_pseudobulk] Aggregating COVID-19 (E-MTAB-10026) whole-PBMC pseudobulk...")
    cell_meta = pd.read_parquet(m0_dir / "covid_cell_metadata.parquet")
    donor_meta = pd.read_csv(m0_dir / "covid_donor_metadata.tsv", sep="\t", dtype=str)
    gene_map = pd.read_csv(m0_dir / "covid_gene_mapping.tsv", sep="\t")

    n_obs_total = len(cell_meta)
    qual_mask_all = (
        cell_meta["selected_primary_sample"].astype(bool).to_numpy()
        & cell_meta["is_qualifying_pbmc"].astype(bool).to_numpy()
    )
    qual_cells = cell_meta.loc[qual_mask_all].copy()
    donor_ids = sorted(qual_cells["donor_id"].astype(str).unique().tolist())
    donor_to_idx = {d: i for i, d in enumerate(donor_ids)}
    n_donors = len(donor_ids)
    print(f"[m1_pseudobulk] COVID-19 qualifying cells={len(qual_cells)}, donors={n_donors}")

    # Expected per-donor metadata totals from M0
    meta_donor_umi = (
        qual_cells.groupby("donor_id", observed=True)["n_umi_rna"]
        .agg(n_cells="size", raw_umi="sum")
        .reindex(donor_ids)
    )

    rna_var_pos = gene_map["raw_var_pos"].to_numpy(dtype=np.int64)
    raw_symbols = gene_map["raw_symbol"].astype(str)
    agg_mat, unique_hgnc, mapped_mask = build_hgnc_aggregation_matrix(raw_symbols)
    n_rna = len(rna_var_pos)

    cell_donor_idx_all = np.full(n_obs_total, -1, dtype=np.int64)
    cell_donor_idx_all[qual_mask_all] = (
        qual_cells["donor_id"].astype(str).map(donor_to_idx).to_numpy(dtype=np.int64)
    )
    meta_barcodes = cell_meta["barcode"].astype(str).to_numpy()
    meta_umi_all = cell_meta["n_umi_rna"].to_numpy(dtype=np.int64)

    pb_native = np.zeros((n_donors, n_rna), dtype=np.int64)
    streamed_raw_cell_umi = np.zeros(n_donors, dtype=np.int64)
    streamed_n_cells = np.zeros(n_donors, dtype=np.int64)

    with h5py.File(h5ad_path, "r") as f:
        obs_grp = f["obs"]
        idx_key = obs_grp.attrs.get("_index", "_index")
        if isinstance(idx_key, bytes):
            idx_key = idx_key.decode("utf-8")
        h5_barcodes = np.asarray(read_h5_column(obs_grp, str(idx_key))).astype(str)
        assert len(h5_barcodes) == n_obs_total, "H5AD obs row count mismatch vs M0 metadata"
        assert np.array_equal(h5_barcodes[qual_mask_all], meta_barcodes[qual_mask_all]), (
            "Barcode order mismatch between H5AD /obs and covid_cell_metadata.parquet"
        )

        raw_x_group = f["layers/raw"]
        n_obs, n_vars_raw, _ = get_h5_matrix_shape(raw_x_group)
        assert n_obs == n_obs_total

        for start, end, chunk in iter_csr_chunks(raw_x_group, n_obs, n_vars_raw, chunk_size=10000):
            local_d_idx = cell_donor_idx_all[start:end]
            keep_local = np.flatnonzero(local_d_idx >= 0)
            if keep_local.size == 0:
                continue

            sub_rna = chunk[keep_local, :][:, rna_var_pos]
            data = sub_rna.data
            if data.size > 0:
                if not np.all(np.isfinite(data)):
                    raise ValueError("Non-finite UMI value encountered in COVID /layers/raw")
                if np.any(data < 0):
                    raise ValueError("Negative UMI value encountered in COVID /layers/raw")
                if np.any(data != np.rint(data)):
                    raise ValueError("Non-integer UMI value encountered in COVID /layers/raw")
            sub_rna_int = sub_rna.copy()
            sub_rna_int.data = np.rint(sub_rna_int.data).astype(np.int64)

            # Check per-cell UMI sum matches M0 n_umi_rna
            local_row_sums = np.asarray(sub_rna_int.sum(axis=1), dtype=np.int64).ravel()
            expected_local = meta_umi_all[start:end][keep_local]
            if not np.array_equal(local_row_sums, expected_local):
                raise AssertionError("Per-cell UMI sum mismatch vs M0 n_umi_rna in COVID chunk")

            d_rows = local_d_idx[keep_local]
            n_loc = keep_local.size
            ind_mat = sparse.csr_matrix(
                (np.ones(n_loc, dtype=np.int64), (d_rows, np.arange(n_loc, dtype=np.int64))),
                shape=(n_donors, n_loc),
                dtype=np.int64,
            )
            chunk_pb = sparse_to_int64_2d(ind_mat @ sub_rna_int)
            pb_native += chunk_pb
            np.add.at(streamed_raw_cell_umi, d_rows, local_row_sums)
            np.add.at(streamed_n_cells, d_rows, 1)

    # Native mapped vs HGNC aggregate sum conservation
    pb_native_mapped_sum = pb_native[:, mapped_mask].sum(axis=1, dtype=np.int64)
    pb_native_total_sum = pb_native.sum(axis=1, dtype=np.int64)
    pb_hgnc = sparse_to_int64_2d(sparse.csr_matrix(pb_native, dtype=np.int64) @ agg_mat)
    pb_hgnc_sum = pb_hgnc.sum(axis=1, dtype=np.int64)

    cons_rows = []
    for i, did in enumerate(donor_ids):
        exp_n = int(meta_donor_umi.loc[did, "n_cells"])
        exp_umi = int(meta_donor_umi.loc[did, "raw_umi"])
        raw_sum = int(streamed_raw_cell_umi[i])
        nat_tot = int(pb_native_total_sum[i])
        nat_map = int(pb_native_mapped_sum[i])
        hgnc_tot = int(pb_hgnc_sum[i])
        diff_native = nat_tot - raw_sum
        diff_hgnc = hgnc_tot - nat_map
        diff_meta = raw_sum - exp_umi
        ok = (
            (int(streamed_n_cells[i]) == exp_n)
            and (diff_native == 0)
            and (diff_hgnc == 0)
            and (diff_meta == 0)
        )
        if not ok:
            raise AssertionError(
                f"Conservation failed for COVID donor {did}: "
                f"diff_native={diff_native}, diff_hgnc={diff_hgnc}, diff_meta={diff_meta}"
            )
        cons_rows.append(
            {
                "dataset": "COVID19_EMTAB10026",
                "donor_id": did,
                "n_cells": int(streamed_n_cells[i]),
                "raw_cell_umi_sum": raw_sum,
                "pseudobulk_umi_sum": hgnc_tot,
                "diff": int(hgnc_tot - raw_sum),
                "status": "PASS",
            }
        )

    cons_df = pd.DataFrame(cons_rows)
    atomic_write_tsv(cons_df, out_dir / "covid_pseudobulk_conservation.tsv")

    # Write counts (genes x donors)
    write_counts_tsv_gz(
        pb_hgnc.T,
        unique_hgnc,
        donor_ids,
        out_dir / "covid_whole_pbmc_counts.tsv.gz",
    )

    # Write clean donor covariate table aligned with count columns
    d_meta = donor_meta.set_index("donor_id").loc[donor_ids].reset_index()
    d_meta["age_mid"] = d_meta["age"].map(parse_age_midpoint)
    d_meta["n_cells"] = streamed_n_cells
    d_meta["raw_cell_umi_sum"] = streamed_raw_cell_umi
    d_meta["pseudobulk_umi_sum"] = pb_hgnc_sum
    atomic_write_tsv(d_meta, out_dir / "covid_whole_pbmc_donors.tsv")

    print(
        f"[m1_pseudobulk] COVID-19 complete: {len(unique_hgnc)} genes x {n_donors} donors, "
        f"max |diff|={int(cons_df['diff'].abs().max())}"
    )
    return cons_df


def aggregate_ms(
    ms_dir: Path,
    m0_dir: Path,
    out_dir: Path,
) -> pd.DataFrame:
    print("[m1_pseudobulk] Aggregating MS (GSE144744) whole-PBMC pseudobulk (primary MS2/HI2 + secondary MS1/HI1)...")
    cell_meta = pd.read_parquet(m0_dir / "ms_cell_metadata.parquet")
    donor_meta = pd.read_csv(m0_dir / "ms_donor_metadata.tsv", sep="\t", dtype=str)
    lane_meta = pd.read_csv(m0_dir / "ms_sample_lane_metadata.tsv", sep="\t", dtype=str)
    gene_map = pd.read_csv(m0_dir / "ms_gene_mapping.tsv", sep="\t")

    # Filter to qualifying PBMCs across MS1, MS2, HI1, HI2 (secondary+primary)
    qual_cells = cell_meta[cell_meta["is_qualifying_pbmc"].astype(bool)].copy()
    donor_ids = sorted(qual_cells["donor"].astype(str).unique().tolist())
    donor_to_idx = {d: i for i, d in enumerate(donor_ids)}
    n_donors = len(donor_ids)
    print(f"[m1_pseudobulk] MS qualifying cells={len(qual_cells)}, donors={n_donors}")

    # Verify each donor maps to a unique group in MS1/MS2/HI1/HI2
    donor_grp_counts = qual_cells.groupby("donor", observed=True)["group"].nunique()
    if (donor_grp_counts != 1).any():
        raise AssertionError("Donor mapped to multiple groups within qualifying MS1/MS2/HI1/HI2")

    # Locate matrix.mtx
    extracted_dir = ms_dir / "extracted"
    mtx_file = next(extracted_dir.rglob("matrix.mtx*"))
    bc_file = next(mtx_file.parent.glob("barcodes.tsv*"))
    barcodes_mtx = pd.read_csv(bc_file, sep="\t", header=None, dtype=str)[0].to_numpy()

    coo = sp_io.mmread(str(mtx_file))
    csr_cells = coo.T.tocsr()
    del coo

    qual_row_idx = qual_cells["mtx_row_idx"].to_numpy(dtype=np.int64)
    assert np.array_equal(barcodes_mtx[qual_row_idx], qual_cells["barcode_orig"].astype(str).to_numpy()), (
        "MS barcode order mismatch vs mtx_row_idx"
    )

    qual_csr = csr_cells[qual_row_idx, :]
    del csr_cells

    data = qual_csr.data
    if data.size > 0:
        if not np.all(np.isfinite(data)) or np.any(data < 0) or np.any(data != np.rint(data)):
            raise ValueError("Invalid UMI values detected in MS sparse matrix")
    qual_csr_int = qual_csr.copy()
    qual_csr_int.data = np.rint(qual_csr_int.data).astype(np.int64)

    cell_row_sums = np.asarray(qual_csr_int.sum(axis=1), dtype=np.int64).ravel()
    meta_ncount = pd.to_numeric(qual_cells["nCount_RNA"], errors="raise").to_numpy(dtype=np.int64)
    if not np.array_equal(cell_row_sums, meta_ncount):
        raise AssertionError("MS qualifying cell row sums != nCount_RNA")

    d_rows = qual_cells["donor"].astype(str).map(donor_to_idx).to_numpy(dtype=np.int64)
    n_qual = len(qual_cells)
    ind_mat = sparse.csr_matrix(
        (np.ones(n_qual, dtype=np.int64), (d_rows, np.arange(n_qual, dtype=np.int64))),
        shape=(n_donors, n_qual),
        dtype=np.int64,
    )

    pb_native = sparse_to_int64_2d(ind_mat @ qual_csr_int)

    raw_symbols = gene_map["raw_symbol"].astype(str)
    agg_mat, unique_hgnc, mapped_mask = build_hgnc_aggregation_matrix(raw_symbols)

    pb_native_mapped_sum = pb_native[:, mapped_mask].sum(axis=1, dtype=np.int64)
    pb_native_total_sum = pb_native.sum(axis=1, dtype=np.int64)
    pb_hgnc = sparse_to_int64_2d(sparse.csr_matrix(pb_native, dtype=np.int64) @ agg_mat)
    pb_hgnc_sum = pb_hgnc.sum(axis=1, dtype=np.int64)

    raw_cell_umi = np.zeros(n_donors, dtype=np.int64)
    n_cells_donor = np.zeros(n_donors, dtype=np.int64)
    np.add.at(raw_cell_umi, d_rows, cell_row_sums)
    np.add.at(n_cells_donor, d_rows, 1)

    cons_rows = []
    for i, did in enumerate(donor_ids):
        raw_sum = int(raw_cell_umi[i])
        nat_tot = int(pb_native_total_sum[i])
        nat_map = int(pb_native_mapped_sum[i])
        hgnc_tot = int(pb_hgnc_sum[i])
        if nat_tot != raw_sum or hgnc_tot != nat_map:
            raise AssertionError(f"Conservation failed for MS donor {did}")
        cons_rows.append(
            {
                "dataset": "MS_GSE144744",
                "donor_id": did,
                "n_cells": int(n_cells_donor[i]),
                "raw_cell_umi_sum": raw_sum,
                "pseudobulk_umi_sum": hgnc_tot,
                "diff": int(hgnc_tot - raw_sum),
                "status": "PASS",
            }
        )

    cons_df = pd.DataFrame(cons_rows)
    atomic_write_tsv(cons_df, out_dir / "ms_pseudobulk_conservation.tsv")

    write_counts_tsv_gz(
        pb_hgnc.T,
        unique_hgnc,
        donor_ids,
        out_dir / "ms_whole_pbmc_counts.tsv.gz",
    )

    # Filter donor_meta strictly to qualifying MS1/MS2/HI1/HI2 rows (excludes MS1_nat, PPMS, HI3)
    d_sec = donor_meta[donor_meta["group"].isin(["MS1", "MS2", "HI1", "HI2"])].copy()
    d_sec = d_sec.drop_duplicates(subset=["donor"]).set_index("donor").loc[donor_ids].reset_index()
    d_sec = d_sec.rename(columns={"donor": "donor_id"})

    lane_counts = (
        lane_meta[lane_meta["group"].isin(["MS1", "MS2", "HI1", "HI2"])]
        .groupby("donor", observed=True)["sample_10X"]
        .nunique()
        .reindex(donor_ids)
        .to_numpy(dtype=np.int64)
    )
    d_sec["n_10x_lanes"] = lane_counts
    d_sec["is_primary_ms"] = d_sec["group"].isin(["MS2", "HI2"])
    d_sec["is_secondary_ms"] = d_sec["group"].isin(["MS1", "MS2", "HI1", "HI2"])
    d_sec["n_cells"] = n_cells_donor
    d_sec["raw_cell_umi_sum"] = raw_cell_umi
    d_sec["pseudobulk_umi_sum"] = pb_hgnc_sum
    atomic_write_tsv(d_sec, out_dir / "ms_whole_pbmc_donors.tsv")

    print(
        f"[m1_pseudobulk] MS complete: {len(unique_hgnc)} genes x {n_donors} donors "
        f"(primary={int(d_sec['is_primary_ms'].sum())}), max |diff|={int(cons_df['diff'].abs().max())}"
    )
    return cons_df


def merge_conservation(out_dir: Path, results_dir: Path) -> None:
    parts = []
    for fn in ["covid_pseudobulk_conservation.tsv", "ms_pseudobulk_conservation.tsv"]:
        p = out_dir / fn
        if p.exists():
            parts.append(pd.read_csv(p, sep="\t", dtype=str))
    if not parts:
        raise FileNotFoundError("No conservation files found to merge")
    merged = pd.concat(parts, ignore_index=True)
    atomic_write_tsv(merged, results_dir / "m1_pseudobulk_conservation.tsv")
    print(f"[m1_pseudobulk] Merged {len(merged)} donor conservation rows -> {results_dir / 'm1_pseudobulk_conservation.tsv'}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", choices=["covid", "ms", "both", "merge-only"], default="both")
    parser.add_argument("--m0-dir", type=Path, default=INTERMEDIATES_DIR / "m0")
    parser.add_argument("--out-dir", type=Path, default=INTERMEDIATES_DIR / "m1")
    parser.add_argument("--h5ad", type=Path, default=DATA_DIR / "covid" / "covid_portal_210320_with_raw.h5ad")
    parser.add_argument("--ms-dir", type=Path, default=DATA_DIR / "ms")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    if args.dataset in ("covid", "both"):
        aggregate_covid(args.h5ad, args.m0_dir, args.out_dir)
    if args.dataset in ("ms", "both"):
        aggregate_ms(args.ms_dir, args.m0_dir, args.out_dir)
    if args.dataset in ("both", "merge-only"):
        merge_conservation(args.out_dir, RESULTS_DIR)


if __name__ == "__main__":
    main()
