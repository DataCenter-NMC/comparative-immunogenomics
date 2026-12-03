"""V2-M3 Prepare CellANOVA Batch Audit and Bounded HVG/Marker Sparse Inputs.

Audits E-MTAB-10026 and GSE144744 independently (never constructing a joint
COVID-19 + MS CellANOVA model), writes results/v2_m3_cellanova_batch_audit.tsv,
and builds sparse log1p-normalized AnnData objects restricted to 3,000 batch-wise
HVGs unioned with canonical lineage markers, Type I/II IFN, inflammatory,
antigen presentation, cytotoxicity, and ARHGEF25 panel genes.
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
from python.common.cell_types import CANONICAL_ALL_PBMC, CANONICAL_MARKERS
from python.common.v2_io import (
    DATA_DIR,
    INTERMEDIATES_DIR,
    RESULTS_DIR,
    V2_M3_DIR,
    atomic_write_json,
    atomic_write_tsv,
    build_hgnc_aggregation_matrix,
    get_h5_matrix_shape,
    iter_csr_chunks,
    read_h5_dataframe,
)

# Canonical markers from python/common/cell_types.py + V1 MARKER_SPECS
EXTRA_MARKERS = ["CCL5", "ARHGEF25"]


def stratified_sample_positions(
    df: pd.DataFrame,
    group_cols: list[str],
    n_max: int = 15000,
    seed: int = 20261202,
) -> np.ndarray:
    """Deterministic stratified subsample preserving >=1 cell per non-empty stratum."""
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

    return np.sort(np.concatenate(chosen))


def load_panel_genes(panel_tsv: Path) -> set[str]:
    """Load canonical lineage markers + R-exported V1 IFN/immune panel symbols."""
    genes: set[str] = set()
    for vals in CANONICAL_MARKERS.values():
        genes.update(vals)
    genes.update(EXTRA_MARKERS)
    if panel_tsv.exists():
        df = pd.read_csv(panel_tsv, sep="\t", dtype=str)
        if "gene_symbol" in df.columns:
            genes.update(df["gene_symbol"].dropna().astype(str).str.strip().tolist())
    else:
        raise FileNotFoundError(f"Missing panel gene TSV: {panel_tsv}")
    return {g for g in genes if g and g != "NA"}


def build_batch_audit() -> pd.DataFrame:
    """Audit batch & control-pool coverage independently for E-MTAB-10026 and GSE144744."""
    m0_dir = INTERMEDIATES_DIR / "m0"
    rows: list[dict] = []

    # 1. E-MTAB-10026 (COVID-19)
    c_cell = pd.read_parquet(m0_dir / "covid_cell_metadata.parquet")
    c_don = pd.read_csv(m0_dir / "covid_donor_metadata.tsv", sep="\t", dtype=str)
    c_q = c_cell[c_cell["is_qualifying_pbmc"]].merge(
        c_don[["donor_id", "site", "sex", "age", "status_summary"]],
        on="donor_id",
        how="left",
    )
    assert c_q["site"].notna().all()

    for site in sorted(c_q["site"].unique()):
        sub = c_q[c_q["site"] == site]
        sub_case = sub[sub["group"] == "COVID"]
        sub_ctrl = sub[sub["group"] == "CTRL"]
        n_case = int(sub_case["donor_id"].nunique())
        n_ctrl = int(sub_ctrl["donor_id"].nunique())
        nc_case = int(len(sub_case))
        nc_ctrl = int(len(sub_ctrl))
        has_ctrl = n_ctrl > 0
        eligible = has_ctrl and n_ctrl >= 2
        if site == "Sanger":
            note = (
                "Sanger contains 11 COVID donors and 0 healthy CTRL donors; "
                "cannot participate in CellANOVA control-pool batch estimation without "
                "confounding site with disease. Excluded from Primary Restricted CellANOVA."
            )
        else:
            note = (
                f"{site} contains both COVID ({n_case}) and healthy CTRL ({n_ctrl}) donors; "
                "eligible for Primary Restricted CellANOVA control pool."
            )
        rows.append(
            {
                "dataset": "E-MTAB-10026",
                "batch_factor": "site",
                "level_name": site,
                "n_cases": n_case,
                "n_controls": n_ctrl,
                "n_cells_cases": nc_case,
                "n_cells_controls": nc_ctrl,
                "has_control_pool": "TRUE" if has_ctrl else "FALSE",
                "control_pool_eligible": "TRUE" if eligible else "FALSE",
                "audit_notes": note,
            }
        )

    # Cohort-level summary rows for E-MTAB-10026
    rows.append(
        {
            "dataset": "E-MTAB-10026",
            "batch_factor": "cohort_scope",
            "level_name": "full_cohort_with_sanger",
            "n_cases": int(c_q[c_q["group"] == "COVID"]["donor_id"].nunique()),
            "n_controls": int(c_q[c_q["group"] == "CTRL"]["donor_id"].nunique()),
            "n_cells_cases": int((c_q["group"] == "COVID").sum()),
            "n_cells_controls": int((c_q["group"] == "CTRL").sum()),
            "has_control_pool": "FALSE",
            "control_pool_eligible": "FALSE",
            "audit_notes": (
                "Full-cohort CellANOVA invalid because Sanger (11 COVID, 74,001 cells) has 0 CTRL donors; "
                "evaluated with Uncorrected and Harmony baselines only."
            ),
        }
    )
    c_rest = c_q[c_q["site"].isin(["Cambridge", "Ncl"])]
    rows.append(
        {
            "dataset": "E-MTAB-10026",
            "batch_factor": "cohort_scope",
            "level_name": "restricted_cambridge_ncl",
            "n_cases": int(c_rest[c_rest["group"] == "COVID"]["donor_id"].nunique()),
            "n_controls": int(c_rest[c_rest["group"] == "CTRL"]["donor_id"].nunique()),
            "n_cells_cases": int((c_rest["group"] == "COVID").sum()),
            "n_cells_controls": int((c_rest["group"] == "CTRL").sum()),
            "has_control_pool": "TRUE",
            "control_pool_eligible": "TRUE",
            "audit_notes": (
                "Primary Restricted CellANOVA scope (Cambridge + Ncl: 70 COVID vs 23 CTRL, "
                "479,806 qualifying PBMCs); both sites contain balanced control pools."
            ),
        }
    )

    # 2. GSE144744 (MS)
    m_cell = pd.read_parquet(m0_dir / "ms_cell_metadata.parquet")
    m_q = m_cell[m_cell["is_qualifying_pbmc"]].copy()

    def _audit_ms_scope(df_scope: pd.DataFrame, scope_tag: str, case_groups: list[str], ctrl_groups: list[str], extra_note: str) -> None:
        for factor_col, factor_label in [("exp_name", f"exp_name_{scope_tag}"), ("V_10X", f"V_10X_{scope_tag}")]:
            for lvl in sorted(df_scope[factor_col].unique()):
                sub = df_scope[df_scope[factor_col] == lvl]
                sub_case = sub[sub["group"].isin(case_groups)]
                sub_ctrl = sub[sub["group"].isin(ctrl_groups)]
                n_case = int(sub_case["donor"].nunique())
                n_ctrl = int(sub_ctrl["donor"].nunique())
                nc_case = int(len(sub_case))
                nc_ctrl = int(len(sub_ctrl))
                has_ctrl = n_ctrl > 0
                eligible = has_ctrl and n_case > 0
                small_pool_note = (
                    "Single healthy control donor in batch; relies on pooled cross-batch HI reference."
                    if n_ctrl == 1
                    else f"{n_ctrl} healthy control donor(s) in stratum."
                )
                rows.append(
                    {
                        "dataset": "GSE144744",
                        "batch_factor": factor_label,
                        "level_name": str(lvl),
                        "n_cases": n_case,
                        "n_controls": n_ctrl,
                        "n_cells_cases": nc_case,
                        "n_cells_controls": nc_ctrl,
                        "has_control_pool": "TRUE" if has_ctrl else "FALSE",
                        "control_pool_eligible": "TRUE" if eligible else "FALSE",
                        "audit_notes": f"{small_pool_note} {extra_note}".strip(),
                    }
                )

    m_prim = m_q[m_q["group"].isin(["MS2", "HI2"])]
    _audit_ms_scope(
        m_prim,
        "primary_MS2_vs_HI2",
        ["MS2"],
        ["HI2"],
        "Primary treatment-naive female RRMS (MS2) vs matched female controls (HI2); V3 includes 2 matched pairs from HE-MK-007.",
    )
    _audit_ms_scope(
        m_q,
        "secondary_MS1_MS2_vs_HI1_HI2",
        ["MS1", "MS2"],
        ["HI1", "HI2"],
        "Secondary sensitivity adding 9 previously treated MS1 + 10 HI1 (mixed sex, 10x V3 only in HE-MK-008/011/013/014).",
    )

    audit_df = pd.DataFrame(rows)
    return audit_df


def _select_hvgs_and_slice_sparse(
    x_csr: sparse.csr_matrix,
    obs_df: pd.DataFrame,
    unique_hgnc: list[str],
    batch_key: str,
    panel_genes: set[str],
    n_hvgs: int = 3000,
) -> tuple[ad.AnnData, dict]:
    """Normalize (target_sum=1e5) + log1p on sparse CSR, compute batch-wise HVGs, and slice to HVGs U panel."""
    # Convert to float32 CSR for normalize_total + log1p without densification
    adata_tmp = ad.AnnData(
        X=x_csr.astype(np.float32),
        obs=obs_df,
        var=pd.DataFrame(index=pd.Index(unique_hgnc, name="gene_symbol")),
    )
    sc.pp.normalize_total(adata_tmp, target_sum=1e5)
    sc.pp.log1p(adata_tmp)
    sc.pp.highly_variable_genes(
        adata_tmp,
        n_top_genes=n_hvgs,
        batch_key=batch_key,
        flavor="seurat",
    )
    hvg_mask = adata_tmp.var["highly_variable"].to_numpy(dtype=bool)
    panel_mask = np.array([g in panel_genes for g in unique_hgnc], dtype=bool)
    keep_mask = hvg_mask | panel_mask

    adata_sub = adata_tmp[:, keep_mask].copy()
    adata_sub.var["highly_variable"] = hvg_mask[keep_mask]
    adata_sub.var["is_panel_gene"] = panel_mask[keep_mask]
    adata_sub.X = adata_sub.X.tocsr().astype(np.float32)

    meta = {
        "n_cells": int(adata_sub.n_obs),
        "n_genes_total_hgnc": int(len(unique_hgnc)),
        "n_hvgs": int(adata_sub.var["highly_variable"].sum()),
        "n_panel_genes_present": int(adata_sub.var["is_panel_gene"].sum()),
        "n_genes_input": int(adata_sub.n_vars),
    }
    return adata_sub, meta


def prepare_covid(out_dir: Path, panel_genes: set[str], n_hvgs: int, seed: int) -> dict:
    m0_dir = INTERMEDIATES_DIR / "m0"
    m1_dir = INTERMEDIATES_DIR / "m1"
    h5ad_path = DATA_DIR / "covid" / "covid_portal_210320_with_raw.h5ad"

    c_cell = pd.read_parquet(m0_dir / "covid_cell_metadata.parquet")
    c_don = pd.read_csv(m1_dir / "covid_whole_pbmc_donors.tsv", sep="\t", dtype=str)
    gene_map = pd.read_csv(m0_dir / "covid_gene_mapping.tsv", sep="\t", dtype=str)

    qual_mask = c_cell["is_qualifying_pbmc"].to_numpy(dtype=bool)
    qual_df = c_cell.loc[qual_mask].reset_index(drop=True)
    qual_df = qual_df.merge(
        c_don[["donor_id", "site", "sex", "age", "age_mid", "status_summary"]],
        on="donor_id",
        how="left",
    )
    assert qual_df["site"].notna().all()
    assert qual_df["canonical_cell_type"].isin(CANONICAL_ALL_PBMC).all()

    rna_pos = gene_map["raw_var_pos"].astype(int).to_numpy()
    agg_mat, unique_hgnc, _ = build_hgnc_aggregation_matrix(gene_map["raw_symbol"].to_numpy())

    # Stream raw counts for qualifying cells only -> aggregate to HGNC sparse float32
    chunks: list[sparse.csr_matrix] = []
    with h5py.File(h5ad_path, "r") as f:
        obs_df = read_h5_dataframe(f["obs"])
        assert np.array_equal(obs_df.index.astype(str).to_numpy(), c_cell["barcode"].to_numpy())
        raw_x = f["layers/raw"]
        n_obs, n_vars_raw, _ = get_h5_matrix_shape(raw_x)
        for start, end, chunk in iter_csr_chunks(raw_x, n_obs, n_vars_raw, chunk_size=15000):
            q_local = np.flatnonzero(qual_mask[start:end])
            if q_local.size == 0:
                continue
            sub_rna = chunk[q_local, :][:, rna_pos]
            sub_hgnc = (sub_rna @ agg_mat).tocsr().astype(np.float32)
            chunks.append(sub_hgnc)

    x_qual = sparse.vstack(chunks, format="csr")
    del chunks
    assert x_qual.shape == (len(qual_df), len(unique_hgnc))

    obs_full = pd.DataFrame(
        {
            "barcode": qual_df["barcode"].astype(str).to_numpy(),
            "donor_id": qual_df["donor_id"].astype(str).to_numpy(),
            "integrate_unit": qual_df["donor_id"].astype(str).to_numpy(),
            "group": qual_df["group"].astype(str).to_numpy(),
            "site": qual_df["site"].astype(str).to_numpy(),
            "sex": qual_df["sex"].astype(str).to_numpy(),
            "age_mid": qual_df["age_mid"].astype(float).to_numpy(),
            "status_summary": qual_df["status_summary"].astype(str).to_numpy(),
            "canonical_cell_type": qual_df["canonical_cell_type"].astype(str).to_numpy(),
            "author_cell_type": qual_df["author_cell_type"].astype(str).to_numpy(),
            "author_umap_1": qual_df["author_umap_1"].astype(float).to_numpy(),
            "author_umap_2": qual_df["author_umap_2"].astype(float).to_numpy(),
        },
        index=pd.Index(qual_df["barcode"].astype(str).to_numpy(), name="barcode"),
    )

    # 1. Full cohort (81 COVID vs 23 CTRL, 553,807 cells; Uncorrected + Harmony only)
    adata_full, meta_full = _select_hvgs_and_slice_sparse(
        x_qual, obs_full.copy(), unique_hgnc, batch_key="site", panel_genes=panel_genes, n_hvgs=n_hvgs
    )
    adata_full.write_h5ad(out_dir / "covid_full_uncorrected.h5ad")
    del adata_full

    # 2. Primary Restricted Cambridge + Ncl (70 COVID vs 23 CTRL, 479,806 cells)
    rest_mask = qual_df["site"].isin(["Cambridge", "Ncl"]).to_numpy()
    x_rest = x_qual[rest_mask, :].copy()
    del x_qual
    obs_rest = obs_full.loc[rest_mask].copy()
    adata_rest, meta_rest = _select_hvgs_and_slice_sparse(
        x_rest, obs_rest, unique_hgnc, batch_key="site", panel_genes=panel_genes, n_hvgs=n_hvgs
    )
    adata_rest.write_h5ad(out_dir / "covid_restricted_cambridge_ncl.h5ad")

    # 3. Feasibility balanced subsample (~15,000 cells from Cambridge + Ncl)
    rest_df = qual_df.loc[rest_mask].reset_index(drop=True)
    feas_pos = stratified_sample_positions(rest_df, ["donor_id", "canonical_cell_type"], n_max=15000, seed=seed)
    adata_feas = adata_rest[feas_pos, :].copy()
    adata_feas.write_h5ad(out_dir / "covid_feasibility.h5ad")
    meta_feas = {
        "n_cells": int(adata_feas.n_obs),
        "n_genes_input": int(adata_feas.n_vars),
        "n_hvgs": int(adata_feas.var["highly_variable"].sum()),
        "n_donors": int(adata_feas.obs["donor_id"].nunique()),
        "n_ctrl_donors": int(adata_feas.obs.loc[adata_feas.obs["group"] == "CTRL", "donor_id"].nunique()),
    }
    del adata_rest, adata_feas, x_rest

    return {
        "full_cohort": meta_full,
        "restricted_cambridge_ncl": meta_rest,
        "feasibility": meta_feas,
    }


def locate_unified_mtx_dir(extracted_dir: Path) -> Path:
    for p in sorted(extracted_dir.rglob("matrix.mtx*")):
        if p.is_file():
            return p.parent
    raise FileNotFoundError(f"Could not find matrix.mtx in {extracted_dir}")


def prepare_ms(out_dir: Path, panel_genes: set[str], n_hvgs: int, seed: int) -> dict:
    m0_dir = INTERMEDIATES_DIR / "m0"
    m1_dir = INTERMEDIATES_DIR / "m1"
    extracted_dir = DATA_DIR / "ms" / "extracted"
    mtx_dir = locate_unified_mtx_dir(extracted_dir)
    mtx_file = next(p for p in mtx_dir.iterdir() if p.name.startswith("matrix.mtx"))
    bc_file = next(p for p in mtx_dir.iterdir() if p.name.startswith("barcodes.tsv"))

    m_cell = pd.read_parquet(m0_dir / "ms_cell_metadata.parquet")
    gene_map = pd.read_csv(m0_dir / "ms_gene_mapping.tsv", sep="\t", dtype=str)
    m_don = pd.read_csv(m1_dir / "ms_whole_pbmc_donors.tsv", sep="\t", dtype=str)
    barcodes_mtx = pd.read_csv(bc_file, sep="\t", header=None, dtype=str)[0].to_numpy()

    qual_mask = m_cell["is_qualifying_pbmc"].to_numpy(dtype=bool)
    qual_df = m_cell.loc[qual_mask].reset_index(drop=True)
    assert qual_df["canonical_cell_type"].isin(CANONICAL_ALL_PBMC).all()

    coo = sp_io.mmread(str(mtx_file))
    csr_cells = coo.T.tocsr()
    del coo
    assert csr_cells.shape[0] == len(barcodes_mtx)
    assert csr_cells.shape[1] == len(gene_map)

    qual_mtx_rows = qual_df["mtx_row_idx"].to_numpy(dtype=np.int64)
    assert np.array_equal(barcodes_mtx[qual_mtx_rows], qual_df["barcode_orig"].to_numpy())

    agg_mat, unique_hgnc, _ = build_hgnc_aggregation_matrix(gene_map["raw_symbol"].to_numpy())
    x_qual = (csr_cells[qual_mtx_rows, :] @ agg_mat).tocsr().astype(np.float32)
    del csr_cells

    qual_df = qual_df.merge(
        m_don[["donor_id", "age_sampling", "sex"]].rename(columns={"donor_id": "donor", "age_sampling": "age_don", "sex": "sex_don"}),
        on="donor",
        how="left",
    )
    qual_df["binary_group"] = np.where(qual_df["group"].isin(["MS1", "MS2"]), "MS", "HI")
    qual_df["donor_chem_unit"] = qual_df["donor"].astype(str) + "__" + qual_df["V_10X"].astype(str)

    obs_all = pd.DataFrame(
        {
            "barcode": qual_df["barcode_orig"].astype(str).to_numpy(),
            "donor_id": qual_df["donor"].astype(str).to_numpy(),
            "integrate_unit": qual_df["donor_chem_unit"].astype(str).to_numpy(),
            "group": qual_df["binary_group"].astype(str).to_numpy(),
            "arm_group": qual_df["group"].astype(str).to_numpy(),
            "exp_name": qual_df["exp_name"].astype(str).to_numpy(),
            "V_10X": qual_df["V_10X"].astype(str).to_numpy(),
            "sex": qual_df["sex_don"].astype(str).to_numpy(),
            "age_mid": qual_df["age_don"].astype(float).to_numpy(),
            "is_primary_ms": qual_df["is_primary_ms"].astype(bool).to_numpy(),
            "canonical_cell_type": qual_df["canonical_cell_type"].astype(str).to_numpy(),
            "author_cell_type": qual_df["cluster_names"].astype(str).to_numpy(),
        },
        index=pd.Index(qual_df["barcode_orig"].astype(str).to_numpy(), name="barcode"),
    )

    # 1. Primary MS2 vs HI2 (122,806 cells)
    prim_mask = qual_df["group"].isin(["MS2", "HI2"]).to_numpy()
    adata_prim, meta_prim = _select_hvgs_and_slice_sparse(
        x_qual[prim_mask, :].copy(),
        obs_all.loc[prim_mask].copy(),
        unique_hgnc,
        batch_key="exp_name",
        panel_genes=panel_genes,
        n_hvgs=n_hvgs,
    )
    adata_prim.write_h5ad(out_dir / "ms_primary_ms2_hi2.h5ad")
    del adata_prim

    # 2. Secondary MS1+MS2 vs HI1+HI2 (194,290 cells)
    adata_sec, meta_sec = _select_hvgs_and_slice_sparse(
        x_qual,
        obs_all.copy(),
        unique_hgnc,
        batch_key="exp_name",
        panel_genes=panel_genes,
        n_hvgs=n_hvgs,
    )
    del x_qual
    adata_sec.write_h5ad(out_dir / "ms_secondary_all.h5ad")

    # 3. Feasibility balanced subsample (~15,000 cells from secondary MS1+MS2+HI1+HI2)
    feas_pos = stratified_sample_positions(qual_df, ["donor_chem_unit", "canonical_cell_type"], n_max=15000, seed=seed)
    adata_feas = adata_sec[feas_pos, :].copy()
    adata_feas.write_h5ad(out_dir / "ms_feasibility.h5ad")
    meta_feas = {
        "n_cells": int(adata_feas.n_obs),
        "n_genes_input": int(adata_feas.n_vars),
        "n_hvgs": int(adata_feas.var["highly_variable"].sum()),
        "n_donors": int(adata_feas.obs["donor_id"].nunique()),
        "n_ctrl_donors": int(adata_feas.obs.loc[adata_feas.obs["group"] == "HI", "donor_id"].nunique()),
    }
    del adata_sec, adata_feas

    return {
        "primary_MS2_vs_HI2": meta_prim,
        "secondary_MS1_MS2_vs_HI1_HI2": meta_sec,
        "feasibility": meta_feas,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", type=Path, default=V2_M3_DIR)
    parser.add_argument("--panel-tsv", type=Path, default=V2_M3_DIR / "v2_m3_panel_genes.tsv")
    parser.add_argument("--n-hvgs", type=int, default=3000)
    parser.add_argument("--seed", type=int, default=20261202)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    audit_df = build_batch_audit()
    atomic_write_tsv(audit_df, RESULTS_DIR / "v2_m3_cellanova_batch_audit.tsv")
    print(f"[v2_m3_prepare] Wrote batch audit: {audit_df.shape}")

    panel_genes = load_panel_genes(args.panel_tsv)
    print(f"[v2_m3_prepare] Loaded {len(panel_genes)} prioritized canonical/IFN/immune panel genes.")

    covid_meta = prepare_covid(args.out_dir, panel_genes=panel_genes, n_hvgs=args.n_hvgs, seed=args.seed)
    print(f"[v2_m3_prepare] COVID prepared: {covid_meta}")

    ms_meta = prepare_ms(args.out_dir, panel_genes=panel_genes, n_hvgs=args.n_hvgs, seed=args.seed)
    print(f"[v2_m3_prepare] MS prepared: {ms_meta}")

    atomic_write_json({"covid": covid_meta, "ms": ms_meta}, args.out_dir / "prepare_summary.json")


if __name__ == "__main__":
    main()
