"""V2-M2 Preparation: Fine-grained MS (GSE144744) marker verification, composition,
raw UMI subcluster pseudobulk aggregation, and UCell subcluster aggregation.

Strictly adheres to V2_PROTOCOL.md §3 and SPEC.md §3.2.2 & §4.3:
- Uses qualifying PBMC cells (194,290 cells across 41 donors: MS2=11, HI2=11, MS1=9, HI1=10; PT01 excluded)
- Verifies all 24 qualifying author cluster_names (T01..T11, M01..M07, NK01..NK02, B01, CDC01, PDC01, PLC01)
- Never densifies full sparse scRNA-seq matrices
- Asserts exact integer UMI sum conservation (diff == 0) per (donor, cluster_name) pseudobulk
- Joins precomputed V1 per-cell UCell scores (ms_cell_ucell.tsv.gz) cleanly by barcode
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import io as sp_io
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.cell_types import MS_CLUSTER_TO_CANONICAL
from python.common.v2_io import (
    DATA_DIR,
    INTERMEDIATES_DIR,
    RESULTS_DIR,
    V2_M2_DIR,
    atomic_write_tsv,
    build_hgnc_aggregation_matrix,
)

# Expanded subcluster-resolving marker panel anchored to canonical PBMC biology
FINE_MARKER_SPECS: list[tuple[str, str]] = [
    ("T_pan", "CD3D"),
    ("T_pan", "CD3E"),
    ("CD4_T", "CD4"),
    ("CD4_naive_CM", "CCR7"),
    ("CD4_naive_CM", "IL7R"),
    ("CD4_naive_CM", "LEF1"),
    ("Treg", "FOXP3"),
    ("Treg", "IL2RA"),
    ("Treg", "TIGIT"),
    ("Treg", "CTLA4"),
    ("CD8_T", "CD8A"),
    ("CD8_T", "CD8B"),
    ("CD8_EM", "GZMK"),
    ("CD8_EM", "CCL5"),
    ("CD8_cytotoxic", "GZMB"),
    ("CD8_cytotoxic", "PRF1"),
    ("MAIT_innate_T", "SLC4A10"),
    ("MAIT_innate_T", "KLRB1"),
    ("gdT", "TRDC"),
    ("NK", "NKG7"),
    ("NK", "GNLY"),
    ("NK_bright", "NCAM1"),
    ("NK_bright", "XCL1"),
    ("NK", "KLRD1"),
    ("B", "MS4A1"),
    ("B", "CD79A"),
    ("B_naive", "TCL1A"),
    ("B_mem", "CD27"),
    ("Plasma", "MZB1"),
    ("Plasma", "JCHAIN"),
    ("Classical_Mono", "CD14"),
    ("Classical_Mono", "LYZ"),
    ("Classical_Mono", "S100A8"),
    ("Classical_Mono", "S100A9"),
    ("Classical_Mono", "VCAN"),
    ("APC_Mono_DC", "HLA-DRA"),
    ("Nonclassical_Mono", "FCGR3A"),
    ("Nonclassical_Mono", "MS4A7"),
    ("Nonclassical_Mono", "LST1"),
    ("cDC", "FCER1A"),
    ("cDC", "CD1C"),
    ("cDC", "CLEC10A"),
    ("pDC", "LILRA4"),
    ("pDC", "IL3RA"),
    ("pDC", "TCF4"),
]

QUALIFYING_CLUSTERS = sorted(
    [k for k, v in MS_CLUSTER_TO_CANONICAL.items() if v != "Excluded_NonPBMC"]
)


def locate_unified_mtx_dir(extracted_dir: Path) -> Path:
    for p in sorted(extracted_dir.rglob("matrix.mtx*")):
        if p.is_file():
            return p.parent
    raise FileNotFoundError(f"Could not find matrix.mtx in {extracted_dir}")


def main() -> None:
    V2_M2_DIR.mkdir(parents=True, exist_ok=True)
    m0_dir = INTERMEDIATES_DIR / "m0"
    m3c_dir = INTERMEDIATES_DIR / "m3c"
    extracted_dir = DATA_DIR / "ms" / "extracted"

    mtx_dir = locate_unified_mtx_dir(extracted_dir)
    mtx_file = next(p for p in mtx_dir.iterdir() if p.name.startswith("matrix.mtx"))
    bc_file = next(p for p in mtx_dir.iterdir() if p.name.startswith("barcodes.tsv"))

    cell_meta = pd.read_parquet(m0_dir / "ms_cell_metadata.parquet")
    donor_meta = pd.read_csv(m0_dir / "ms_donor_metadata.tsv", sep="\t", dtype=str)
    gene_map = pd.read_csv(m0_dir / "ms_gene_mapping.tsv", sep="\t", dtype=str)
    barcodes_mtx = pd.read_csv(bc_file, sep="\t", header=None, dtype=str)[0].to_numpy()

    sec_donors = donor_meta[donor_meta["group"].isin(["MS2", "HI2", "MS1", "HI1"])].copy()
    assert sec_donors["donor"].nunique() == len(sec_donors) == 41

    qual_mask = cell_meta["is_qualifying_pbmc"].to_numpy(dtype=bool)
    qual_df = cell_meta.loc[qual_mask].reset_index(drop=True)
    assert len(qual_df) == 194290, f"Expected 194,290 qualifying cells, got {len(qual_df)}"
    assert set(qual_df["cluster_names"].astype(str).unique()) == set(QUALIFYING_CLUSTERS)

    # Verify cluster_names -> canonical_broad_lineage consistency
    mapped_broad = qual_df["cluster_names"].astype(str).map(MS_CLUSTER_TO_CANONICAL)
    assert (mapped_broad == qual_df["canonical_cell_type"].astype(str)).all(), "Broad lineage mismatch!"

    cluster_to_basic = (
        qual_df.groupby("cluster_names", observed=True)["basictype"]
        .agg(lambda s: s.astype(str).mode().iloc[0])
        .to_dict()
    )

    # 1. Donor-by-subcluster cell counts across all (41 donors x 24 clusters = 984 rows, including zeros)
    donor_group_map = dict(zip(sec_donors["donor"], sec_donors["group"]))
    cnt_series = qual_df.groupby(["donor", "cluster_names"], observed=True).size()
    tot_series = qual_df.groupby("donor", observed=True).size().to_dict()
    lin_series = qual_df.groupby(["donor", "canonical_cell_type"], observed=True).size()

    comp_rows: list[dict[str, Any]] = []
    for d in sorted(sec_donors["donor"]):
        grp = donor_group_map[d]
        is_prim = grp in ("MS2", "HI2")
        tot_q = int(tot_series[d])
        for cl in QUALIFYING_CLUSTERS:
            broad = MS_CLUSTER_TO_CANONICAL[cl]
            n_c = int(cnt_series.get((d, cl), 0))
            parent_n = int(lin_series.get((d, broad), 0))
            comp_rows.append(
                {
                    "donor_id": d,
                    "group": grp,
                    "is_primary_ms": "TRUE" if is_prim else "FALSE",
                    "cluster_name": cl,
                    "basictype": cluster_to_basic[cl],
                    "canonical_broad_lineage": broad,
                    "n_cells": n_c,
                    "total_qualifying_pbmc": tot_q,
                    "parent_lineage_cells": parent_n,
                }
            )
    comp_df = pd.DataFrame(comp_rows)
    atomic_write_tsv(comp_df, V2_M2_DIR / "ms_subcluster_donor_counts.tsv")
    print(f"[v2_m2_prepare] Exported donor subcluster counts: {comp_df.shape}")

    # Cluster-level cell counts summary across arms
    cl_grp_cnt = qual_df.groupby(["cluster_names", "group"], observed=True).size()
    cl_summary_rows = []
    for cl in QUALIFYING_CLUSTERS:
        cl_summary_rows.append(
            {
                "cluster_name": cl,
                "basictype": cluster_to_basic[cl],
                "canonical_broad_lineage": MS_CLUSTER_TO_CANONICAL[cl],
                "n_cells_primary_ms2": int(cl_grp_cnt.get((cl, "MS2"), 0)),
                "n_cells_primary_hi2": int(cl_grp_cnt.get((cl, "HI2"), 0)),
                "n_cells_secondary_ms1": int(cl_grp_cnt.get((cl, "MS1"), 0)),
                "n_cells_secondary_hi1": int(cl_grp_cnt.get((cl, "HI1"), 0)),
            }
        )
    atomic_write_tsv(pd.DataFrame(cl_summary_rows), V2_M2_DIR / "ms_subcluster_summary.tsv")

    # 2. Load sparse matrix.mtx as CSR (cells x genes)
    print(f"[v2_m2_prepare] Reading {mtx_file} as sparse CSR...")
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

    qual_mtx_rows = qual_df["mtx_row_idx"].to_numpy(dtype=np.int64)
    assert np.array_equal(barcodes_mtx[qual_mtx_rows], qual_df["barcode_orig"].to_numpy())

    raw_symbols = gene_map["raw_symbol"].to_numpy()
    agg_mat, unique_hgnc, mapped_mask = build_hgnc_aggregation_matrix(raw_symbols)
    hgnc_idx = {sym: i for i, sym in enumerate(unique_hgnc)}

    # 3. Fine-grained marker verification across all 24 qualifying clusters (chunked, zero full densification)
    marker_genes_unique = sorted({g for _, g in FINE_MARKER_SPECS if g in hgnc_idx})
    marker_hgnc_cols = np.array([hgnc_idx[g] for g in marker_genes_unique], dtype=np.int64)
    marker_to_idx = {g: i for i, g in enumerate(marker_genes_unique)}

    cell_umi_all = np.asarray(csr_cells.sum(axis=1)).ravel().astype(np.int64)
    cl_counts = {cl: int((qual_df["cluster_names"] == cl).sum()) for cl in QUALIFYING_CLUSTERS}
    sum_log1p = {cl: np.zeros(len(marker_genes_unique), dtype=np.float64) for cl in QUALIFYING_CLUSTERS}
    n_expr = {cl: np.zeros(len(marker_genes_unique), dtype=np.int64) for cl in QUALIFYING_CLUSTERS}

    qual_cls = qual_df["cluster_names"].astype(str).to_numpy()
    qual_libs = np.maximum(1.0, cell_umi_all[qual_mtx_rows].astype(np.float64))
    chunk_sz = 20000
    for s in range(0, len(qual_df), chunk_sz):
        e = min(s + chunk_sz, len(qual_df))
        rows_chunk = qual_mtx_rows[s:e]
        sub_hgnc = (csr_cells[rows_chunk, :] @ agg_mat).tocsr()
        m_dense = sub_hgnc[:, marker_hgnc_cols].toarray().astype(np.float64)
        log1p_vals = np.log1p(m_dense * (10000.0 / qual_libs[s:e, None]))
        cls_c = qual_cls[s:e]
        for cl in QUALIFYING_CLUSTERS:
            cl_mask = cls_c == cl
            if np.any(cl_mask):
                sum_log1p[cl] += log1p_vals[cl_mask].sum(axis=0)
                n_expr[cl] += (m_dense[cl_mask] > 0.0).sum(axis=0, dtype=np.int64)

    marker_rows: list[dict[str, Any]] = []
    for cl in QUALIFYING_CLUSTERS:
        broad = MS_CLUSTER_TO_CANONICAL[cl]
        n_c = cl_counts[cl]
        for exp_sub, gene in FINE_MARKER_SPECS:
            if gene not in marker_to_idx or n_c == 0:
                pct_val = np.nan
                mean_val = np.nan
            else:
                m_idx = marker_to_idx[gene]
                pct_val = round(100.0 * float(n_expr[cl][m_idx]) / float(n_c), 4)
                mean_val = round(float(sum_log1p[cl][m_idx]) / float(n_c), 6)
            marker_rows.append(
                {
                    "cluster_name": cl,
                    "canonical_broad_lineage": broad,
                    "marker_gene": gene,
                    "expected_subpopulation": exp_sub,
                    "n_cells": n_c,
                    "pct_expressing": pct_val,
                    "mean_log1p": mean_val,
                }
            )
    marker_df = pd.DataFrame(marker_rows)
    atomic_write_tsv(marker_df, RESULTS_DIR / "v2_m2_ms_subcluster_markers.tsv")
    print(f"[v2_m2_prepare] Wrote results/v2_m2_ms_subcluster_markers.tsv ({len(marker_df)} rows)")

    # 4. Aggregate raw integer UMI pseudobulk per (donor, cluster_name)
    pb_counts = qual_df.groupby(["donor", "cluster_names"], observed=True).size()
    pb_col_records: list[dict[str, Any]] = []
    pb_pair_to_col: dict[tuple[str, str], int] = {}
    for d in sorted(sec_donors["donor"]):
        grp = donor_group_map[d]
        is_prim = grp in ("MS2", "HI2")
        for cl in QUALIFYING_CLUSTERS:
            n_c = int(pb_counts.get((d, cl), 0))
            if n_c > 0:
                col_idx = len(pb_col_records)
                col_id = f"{d}__{cl}"
                pb_pair_to_col[(d, cl)] = col_idx
                pb_col_records.append(
                    {
                        "col_id": col_id,
                        "dataset": "MS_GSE144744",
                        "donor_id": d,
                        "group": grp,
                        "is_primary_ms": "TRUE" if is_prim else "FALSE",
                        "cluster_name": cl,
                        "basictype": cluster_to_basic[cl],
                        "canonical_broad_lineage": MS_CLUSTER_TO_CANONICAL[cl],
                        "n_cells": n_c,
                    }
                )
    pb_cols_df = pd.DataFrame(pb_col_records)
    n_pb_cols = len(pb_cols_df)
    n_hgnc = len(unique_hgnc)

    spot_gene = "LYZ" if "LYZ" in hgnc_idx else marker_genes_unique[0]
    spot_native_mask = gene_map["hgnc_symbol"].to_numpy() == spot_gene
    spot_hgnc_col = hgnc_idx[spot_gene]

    pb_mat = np.zeros((n_pb_cols, n_hgnc), dtype=np.int64)
    native_mapped_sums = np.zeros(n_pb_cols, dtype=np.int64)
    native_all_rna_sums = np.zeros(n_pb_cols, dtype=np.int64)
    native_spot_sums = np.zeros(n_pb_cols, dtype=np.int64)

    pb_targets = np.array(
        [pb_pair_to_col[(d, cl)] for d, cl in zip(qual_df["donor"], qual_df["cluster_names"].astype(str))],
        dtype=np.int64,
    )

    for s in range(0, len(qual_df), chunk_sz):
        e = min(s + chunk_sz, len(qual_df))
        r_idx = qual_mtx_rows[s:e]
        t_idx = pb_targets[s:e]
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

    assert int(np.abs(cons_df["diff_mapped_vs_hgnc"]).max()) == 0, "Subcluster PB sum mismatch!"
    assert int(np.abs(cons_df["diff_spot_gene"]).max()) == 0, "Subcluster spot-gene sum mismatch!"
    atomic_write_tsv(cons_df, V2_M2_DIR / "ms_subcluster_pb_conservation.tsv")
    atomic_write_tsv(pb_cols_df, V2_M2_DIR / "ms_subcluster_pb_cols.tsv")

    pb_out = pd.DataFrame(pb_mat.T, columns=pb_cols_df["col_id"].tolist())
    pb_out.insert(0, "gene_symbol", unique_hgnc)
    pb_out.to_csv(V2_M2_DIR / "ms_subcluster_pseudobulk.tsv.gz", sep="\t", index=False, compression="gzip")
    print(
        f"[v2_m2_prepare] Exported subcluster pseudobulk: {pb_out.shape}, "
        f"max_diff={int(np.abs(cons_df['diff_mapped_vs_hgnc']).max())}"
    )

    # 5. Aggregate V1 per-cell UCell scores by (donor_id, cluster_name) cleanly without re-scoring
    uc_path = m3c_dir / "ms_cell_ucell.tsv.gz"
    uc_df = pd.read_csv(uc_path, sep="\t", compression="gzip")
    assert len(uc_df) == len(qual_df), f"UCell row count {len(uc_df)} != qual_df {len(qual_df)}"

    bc_map = qual_df[["barcode_orig", "cluster_names", "canonical_cell_type"]].rename(
        columns={"barcode_orig": "barcode", "cluster_names": "cluster_name", "canonical_cell_type": "canonical_broad_lineage"}
    )
    uc_joined = uc_df.merge(bc_map, on="barcode", how="inner")
    assert len(uc_joined) == len(qual_df), "UCell barcode join mismatch!"

    sig_cols = [
        "Type_I_IFN",
        "Type_II_IFN",
        "Inflammatory",
        "Antigen_Presentation",
        "Cytotoxicity",
        "Immune_Regulatory",
    ]
    melted = uc_joined.melt(
        id_vars=["donor_id", "group", "cluster_name", "canonical_broad_lineage"],
        value_vars=sig_cols,
        var_name="signature_name",
        value_name="ucell_score",
    )
    uc_agg = (
        melted.groupby(["donor_id", "group", "cluster_name", "canonical_broad_lineage", "signature_name"], observed=True)["ucell_score"]
        .agg(
            n_cells="count",
            mean_ucell="mean",
            median_ucell="median",
            iqr_ucell=lambda s: float(np.percentile(s, 75) - np.percentile(s, 25)),
        )
        .reset_index()
    )
    atomic_write_tsv(uc_agg, V2_M2_DIR / "ms_subcluster_ucell_donor.tsv")
    print(f"[v2_m2_prepare] Exported donor subcluster UCell summaries: {uc_agg.shape}")


if __name__ == "__main__":
    main()
