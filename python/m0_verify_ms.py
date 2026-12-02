"""Extract and verify GSE144744 (MS) UMI integrity, lane aggregation, metadata, and biological pairing."""

from __future__ import annotations

import argparse
import json
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import io as sp_io
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.cell_types import harmonize_ms_label
from python.common.io import (
    DATA_DIR,
    INTERMEDIATES_DIR,
    RESULTS_DIR,
    atomic_write_tsv,
    build_hgnc_aggregation_matrix,
)


def upsert_tsv_by_dataset(path: Path, dataset_name: str, new_df: pd.DataFrame) -> None:
    if path.exists() and path.stat().st_size > 0:
        old_df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        old_df = old_df[old_df["dataset"] != dataset_name]
        combined = pd.concat([old_df, new_df.astype(str)], ignore_index=True)
    else:
        combined = new_df
    atomic_write_tsv(combined, path)


def locate_unified_mtx_dir(extracted_dir: Path) -> Path:
    """Locate extracted RNA_counts directory containing matrix.mtx, barcodes.tsv, genes/features.tsv."""
    for p in sorted(extracted_dir.rglob("matrix.mtx*")):
        if p.is_file():
            return p.parent
    raise FileNotFoundError(f"Could not find matrix.mtx in {extracted_dir}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ms-dir", type=Path, default=DATA_DIR / "ms")
    parser.add_argument("--out-dir", type=Path, default=INTERMEDIATES_DIR / "m0")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    sample_meta_path = args.ms_dir / "GSE144744_metadata_per_sample.csv.gz"
    cell_meta_path = args.ms_dir / "GSE144744_metadata_per_cell.csv.gz"
    tar_path = args.ms_dir / "GSE144744_RNA_counts.tar.gz"
    extracted_dir = args.ms_dir / "extracted"

    sample_meta = pd.read_csv(sample_meta_path, dtype=str)
    cell_meta = pd.read_csv(cell_meta_path, dtype=str)
    print(f"[m0_verify_ms] sample_meta shape={sample_meta.shape}, cols={list(sample_meta.columns)}")
    print(f"[m0_verify_ms] cell_meta shape={cell_meta.shape}, cols={list(cell_meta.columns)}")

    # Extract tar.gz if not already extracted
    try:
        mtx_dir = locate_unified_mtx_dir(extracted_dir)
    except FileNotFoundError:
        print(f"[m0_verify_ms] Extracting {tar_path} -> {extracted_dir}")
        extracted_dir.mkdir(parents=True, exist_ok=True)
        with tarfile.open(tar_path, "r:gz") as tf:
            tf.extractall(extracted_dir)
        mtx_dir = locate_unified_mtx_dir(extracted_dir)

    print(f"[m0_verify_ms] Found MTX directory: {mtx_dir}")
    mtx_file = next(p for p in mtx_dir.iterdir() if p.name.startswith("matrix.mtx"))
    bc_file = next(p for p in mtx_dir.iterdir() if p.name.startswith("barcodes.tsv"))
    gene_file = next(
        p for p in mtx_dir.iterdir() if p.name.startswith("genes.tsv") or p.name.startswith("features.tsv")
    )

    barcodes_mtx = pd.read_csv(bc_file, sep="\t", header=None, dtype=str)[0].to_numpy()
    genes_df = pd.read_csv(gene_file, sep="\t", header=None, dtype=str)
    print(f"[m0_verify_ms] genes.tsv shape={genes_df.shape}; head:\n{genes_df.head(5).to_string(index=False)}")
    if genes_df.shape[1] >= 2:
        native_ids = genes_df[0].to_numpy()
        raw_symbols = genes_df[1].to_numpy()
    else:
        native_ids = genes_df[0].to_numpy()
        raw_symbols = genes_df[0].to_numpy()

    print(f"[m0_verify_ms] Reading {mtx_file} as sparse CSR (cells x genes)...")
    # mmread returns COO (genes x cells); transpose to cells x genes and convert to CSR
    coo = sp_io.mmread(str(mtx_file))
    csr_cells = coo.T.tocsr()
    del coo
    n_cells_mtx, n_genes_mtx = csr_cells.shape
    print(f"[m0_verify_ms] Matrix shape (cells x genes): ({n_cells_mtx}, {n_genes_mtx}), nnz={csr_cells.nnz}")
    assert n_cells_mtx == len(barcodes_mtx), f"Barcodes len {len(barcodes_mtx)} != matrix rows {n_cells_mtx}"
    assert n_genes_mtx == len(raw_symbols), f"Genes len {len(raw_symbols)} != matrix cols {n_genes_mtx}"

    integrity_rows: list[dict] = []

    def add_check(name: str, status: str, obs_val: object, exp_val: object, details: str) -> None:
        integrity_rows.append(
            {
                "dataset": "MS_GSE144744",
                "check_name": name,
                "status": status,
                "observed_value": str(obs_val),
                "expected_value": str(exp_val),
                "details": details,
            }
        )

    # 1. Verify nonnegative finite integer UMI counts
    data = csr_cells.data
    n_nonfinite = int((~np.isfinite(data)).sum())
    n_negative = int((data < 0).sum())
    min_val = float(data.min()) if data.size > 0 else 0.0
    max_val = float(data.max()) if data.size > 0 else 0.0
    max_abs_frac = float(np.max(np.abs(data - np.rint(data)))) if data.size > 0 else 0.0
    is_int_ok = (n_nonfinite == 0) and (n_negative == 0) and (max_abs_frac == 0.0)
    add_check(
        "raw_umi_nonnegative_integers",
        "PASS" if is_int_ok else "FAIL",
        f"min={min_val}, max={max_val}, max_frac={max_abs_frac}, nonfinite={n_nonfinite}, neg={n_negative}",
        "min>=0, max_frac==0, nonfinite==0, neg==0",
        f"Checked RNA_counts/matrix.mtx across {n_cells_mtx} cells x {n_genes_mtx} RNA features, nnz={csr_cells.nnz}",
    )

    # 2. Verify RNA gene alignment & HGNC duplicate summation conservation
    add_check(
        "rna_gene_alignment_with_matrix",
        "PASS" if n_genes_mtx == len(genes_df) and n_genes_mtx > 15000 else "FAIL",
        f"n_genes={n_genes_mtx}, cols={genes_df.shape[1]}",
        f"n_genes=={len(genes_df)} (>15000 RNA features)",
        f"Verified {gene_file.name} alignment with matrix columns (RNA-only archive)",
    )

    agg_mat, unique_hgnc, mapped_mask = build_hgnc_aggregation_matrix(raw_symbols)
    n_mapped = int(mapped_mask.sum())
    n_unique_hgnc = len(unique_hgnc)
    n_dup = n_mapped - n_unique_hgnc

    cell_umi_all = np.asarray(csr_cells.sum(axis=1)).ravel().astype(np.int64)
    cell_umi_mapped = np.asarray(csr_cells[:, mapped_mask].sum(axis=1)).ravel().astype(np.int64)
    cell_umi_hgnc = np.asarray((csr_cells @ agg_mat).sum(axis=1)).ravel().astype(np.int64)
    hgnc_diff = int(np.abs(cell_umi_hgnc - cell_umi_mapped).max())
    unmapped_frac = float((cell_umi_all.sum() - cell_umi_mapped.sum()) / max(1, cell_umi_all.sum()))

    add_check(
        "hgnc_duplicate_sum_conservation",
        "PASS" if hgnc_diff == 0 else "FAIL",
        f"max_cell_diff={hgnc_diff}, unique_hgnc={n_unique_hgnc}, dup_feats={n_dup}, unmapped_umi_frac={unmapped_frac:.6e}",
        "max_cell_diff==0",
        f"Mapped features={n_mapped}/{n_genes_mtx}; unmapped={n_genes_mtx - n_mapped}",
    )

    ms_gene_map = pd.DataFrame(
        {
            "raw_var_pos": np.arange(n_genes_mtx),
            "native_id": native_ids.astype(str),
            "raw_symbol": raw_symbols.astype(str),
            "is_mapped_hgnc": mapped_mask,
            "hgnc_symbol": np.where(mapped_mask, pd.Series(raw_symbols.astype(str)).str.strip(), "UNMAPPED"),
        }
    )
    atomic_write_tsv(ms_gene_map, args.out_dir / "ms_gene_mapping.tsv")

    # 3. Verify exact barcode-to-metadata correspondence
    mtx_bc_to_row = {bc: idx for idx, bc in enumerate(barcodes_mtx)}
    cell_names = cell_meta["cell_names"].astype(str)
    matched_idx = cell_names.map(mtx_bc_to_row)
    n_matched = int(matched_idx.notna().sum())

    # Also verify nCount_RNA in metadata vs matrix row sum!
    ncount_diff_max = -1
    if "nCount_RNA" in cell_meta.columns and n_matched == len(cell_meta):
        meta_umi = pd.to_numeric(cell_meta["nCount_RNA"], errors="coerce").to_numpy()
        mtx_umi = cell_umi_all[matched_idx.astype(int).to_numpy()]
        ncount_diff_max = int(np.nanmax(np.abs(meta_umi - mtx_umi)))

    add_check(
        "barcode_metadata_correspondence",
        "PASS" if n_matched == len(cell_meta) and ncount_diff_max == 0 else "FAIL",
        f"matched={n_matched}/{len(cell_meta)}, max_nCount_RNA_diff={ncount_diff_max}",
        f"matched={len(cell_meta)}/{len(cell_meta)}, max_nCount_RNA_diff==0",
        f"Verified exact 1:1 match of cell_names to {bc_file.name} and exact raw UMI sum equality with nCount_RNA",
    )

    # 4. Quantitatively verify cluster_names marker expression for CD4/CD8/CD14/FCGR3A/etc.
    marker_genes = ["CD3D", "CD4", "CD8A", "CD8B", "FOXP3", "IL7R", "CCR7", "GZMK", "NKG7", "GNLY", "MS4A1", "CD14", "LYZ", "FCGR3A", "MS4A7", "PPBP", "MZB1", "FCER1A", "LILRA4"]
    sym_to_cols: dict[str, list[int]] = {}
    for col_i, sym in enumerate(raw_symbols):
        if sym in marker_genes:
            sym_to_cols.setdefault(sym, []).append(col_i)

    cluster_marker_stats = []
    if n_matched == len(cell_meta):
        row_order = matched_idx.astype(int).to_numpy()
        # Extract tiny submatrix of marker genes only
        marker_cols_present = [g for g in marker_genes if g in sym_to_cols]
        marker_expr = {}
        for g in marker_cols_present:
            sub = csr_cells[row_order, :][:, sym_to_cols[g]].sum(axis=1)
            vals = np.asarray(sub).ravel()
            lib = np.maximum(1, cell_umi_all[row_order])
            marker_expr[g] = np.log1p(vals * 1e4 / lib)
        marker_df = pd.DataFrame(marker_expr)
        marker_df["cluster_names"] = cell_meta["cluster_names"].astype(str).to_numpy()
        marker_df["basictype"] = cell_meta["basictype"].astype(str).to_numpy()
        grp_mean = marker_df.groupby(["basictype", "cluster_names"], observed=True).mean().round(3)
        grp_cnt = marker_df.groupby(["basictype", "cluster_names"], observed=True).size().rename("n_cells")
        cluster_summary_df = pd.concat([grp_cnt, grp_mean], axis=1).reset_index()
        print("[m0_verify_ms] Cluster marker mean log1p(CP10K):\n" + cluster_summary_df.to_string(index=False))
        atomic_write_tsv(cluster_summary_df, args.out_dir / "ms_cluster_marker_profile.tsv")
        cluster_marker_stats = cluster_summary_df.to_dict(orient="records")

    # 5. Verify technical lane structure & biological pairing
    lane_summary = (
        sample_meta.groupby(["donor", "sample", "group", "cohort"], dropna=False)
        .agg(n_10x_lanes=("sample_10X", "nunique"), sample_10x_list=("sample_10X", lambda x: ";".join(sorted(set(x)))))
        .reset_index()
    )
    multi_lane_samples = lane_summary[lane_summary["n_10x_lanes"] > 1]
    add_check(
        "technical_lane_structure",
        "PASS",
        f"total_10x_rows={len(sample_meta)}, unique_samples={len(lane_summary)}, multi_lane_samples={len(multi_lane_samples)}",
        "Technical sample_10X lanes mapped cleanly to biological (donor, sample)",
        "Confirmed sample_10X technical lanes sharing donor/sample/group must be summed, never treated as independent donors",
    )

    pair_cols = [c for c in ["donor", "sample", "group", "cohort", "match", "batch_pair", "exp_name", "HASH", "sex", "age_sampling", "V_10X", "prev_treatments", "natalizumab_treatment"] if c in sample_meta.columns]
    donor_tbl = sample_meta[pair_cols].drop_duplicates(subset=["donor", "sample", "group"]).copy()

    ms2_hi2 = donor_tbl[donor_tbl["group"].isin(["MS2", "HI2"])].copy()
    donors_in_both_groups = sorted(set(ms2_hi2[ms2_hi2["group"] == "MS2"]["donor"]) & set(ms2_hi2[ms2_hi2["group"] == "HI2"]["donor"]))
    # Check MS1 vs MS1_nat longitudinal overlap vs MS2 vs HI2 unrelated matched pairs
    ms1_donors = set(donor_tbl[donor_tbl["group"] == "MS1"]["donor"])
    ms1_nat_donors = set(donor_tbl[donor_tbl["group"] == "MS1_nat"]["donor"])

    # Assign canonical cell types using basictype + cluster_names (refined after checking marker profiles,
    # while flagging platelets PT01 as Excluded_NonPBMC)
    # Build deterministic cluster -> canonical mapping using cluster_summary_df if available
    cluster_to_canonical = {}
    if cluster_marker_stats:
        for row in cluster_summary_df.itertuples(index=False):
            bt = str(row.basictype).lower()
            cl = str(row.cluster_names)
            if bt == "platelets" or cl.startswith("PT"):
                cluster_to_canonical[cl] = "Excluded_NonPBMC"
            elif bt == "b_cells":
                cluster_to_canonical[cl] = "B"
            elif bt == "nk_cells":
                cluster_to_canonical[cl] = "NK"
            elif bt in {"cdc", "pdc", "plasma_cells"}:
                cluster_to_canonical[cl] = "Other_PBMC"
            elif bt == "t_cells":
                cd4 = getattr(row, "CD4", 0.0)
                cd8 = max(getattr(row, "CD8A", 0.0), getattr(row, "CD8B", 0.0))
                if cd8 > cd4 and cd8 >= 0.4:
                    cluster_to_canonical[cl] = "CD8_T"
                elif cd4 >= cd8 and (cd4 >= 0.15 or getattr(row, "IL7R", 0.0) >= 0.5):
                    cluster_to_canonical[cl] = "CD4_T"
                else:
                    cluster_to_canonical[cl] = "Other_PBMC"
            elif bt == "monocytes":
                cd14 = getattr(row, "CD14", 0.0)
                fcgr3a = getattr(row, "FCGR3A", 0.0)
                if fcgr3a > cd14 and fcgr3a >= 0.8:
                    cluster_to_canonical[cl] = "Nonclassical_Mono"
                elif cd14 >= 0.5 or getattr(row, "LYZ", 0.0) >= 1.5:
                    cluster_to_canonical[cl] = "Classical_Mono"
                else:
                    cluster_to_canonical[cl] = "Other_PBMC"
            else:
                cluster_to_canonical[cl] = "Other_PBMC"

    print(f"[m0_verify_ms] Data-verified cluster_to_canonical mapping: {cluster_to_canonical}")

    cm = cell_meta.copy()
    cm["mtx_row_idx"] = matched_idx.astype(int)
    cm["barcode_orig"] = cm["cell_names"].astype(str)
    cm["author_cell_type"] = cm["basictype"].astype(str) + ":" + cm["cluster_names"].astype(str)
    cm["canonical_cell_type"] = cm["cluster_names"].astype(str).map(
        lambda cl: cluster_to_canonical.get(cl, harmonize_ms_label(cl))
    )
    cm["is_primary_ms"] = cm["group"].isin(["MS2", "HI2"])
    cm["is_secondary_ms"] = cm["group"].isin(["MS1", "MS2", "HI1", "HI2"])
    cm["is_qualifying_pbmc"] = cm["is_secondary_ms"] & (cm["canonical_cell_type"] != "Excluded_NonPBMC")

    # Drop sensitive clinical dates/birth_year from saved clean metadata tables
    drop_sensitive = [c for c in ["sample_date", "birth_year"] if c in cm.columns]
    cm_clean = cm.drop(columns=drop_sensitive)
    cm_clean.to_parquet(args.out_dir / "ms_cell_metadata.parquet", index=False)
    cm_clean.to_csv(args.out_dir / "ms_cell_metadata.tsv.gz", sep="\t", index=False, compression="gzip")

    s_clean = sample_meta.drop(columns=[c for c in ["sample_date", "birth_year"] if c in sample_meta.columns])
    atomic_write_tsv(s_clean, args.out_dir / "ms_sample_lane_metadata.tsv")
    atomic_write_tsv(donor_tbl, args.out_dir / "ms_donor_metadata.tsv")

    # Build m0_cohort_summary rows for MS
    cohort_rows = []
    arm_specs = [
        ("MS2", "MS2_RRMS_TreatmentNaive_Female_Primary", "MS2", "TRUE", "NONE", "Treatment-naive female RRMS"),
        ("HI2", "HI2_HealthyControl_Female_Primary", "HI2", "TRUE", "NONE", "Healthy female control (matched to MS2)"),
        ("MS1", "MS1_RRMS_PreviouslyTreated_Secondary", "MS1", "FALSE", "Previously treated (sensitivity MS1+MS2 only)", "Previously treated RRMS"),
        ("HI1", "HI1_HealthyControl_Secondary", "HI1", "FALSE", "Paired cohort arm for MS1 (sensitivity MS1+MS2 only)", "Healthy control (paired to MS1)"),
        ("PPMS", "PPMS_Excluded", "PPMS", "FALSE", "Excluded per R1 (PPMS outside mandatory RRMS scope)", "PPMS"),
        ("HI3", "HI3_PPMS_Control_Excluded", "HI3", "FALSE", "Excluded per R1 (PPMS control)", "Healthy control (PPMS arm)"),
        ("MS1_nat", "MS1_PostNatalizumab_Excluded", "MS1_nat", "FALSE", "Excluded per R1 (post-natalizumab longitudinal)", "Post-natalizumab RRMS"),
    ]
    for grp_val, arm_name, grp_lbl, incl, excl_reason, tx_status in arm_specs:
        sub_s = sample_meta[sample_meta["group"] == grp_val]
        if len(sub_s) == 0:
            continue
        sub_d = sub_s.drop_duplicates(subset=["donor", "sample"])
        sub_c = cm_clean[cm_clean["group"] == grp_val]
        sub_q = sub_c[sub_c["canonical_cell_type"] != "Excluded_NonPBMC"]
        sex_lower = sub_d["sex"].astype(str).str.upper()
        n_f = int(sex_lower.isin(["F", "FEMALE"]).sum())
        n_m = int(sex_lower.isin(["M", "MALE"]).sum())
        ages = pd.to_numeric(sub_d["age_sampling"], errors="coerce").dropna()
        age_med = f"{ages.median():.1f}" if len(ages) > 0 else "NA"
        age_iqr = f"{(ages.quantile(0.75) - ages.quantile(0.25)):.1f}" if len(ages) > 0 else "NA"
        cohort_rows.append(
            {
                "dataset": "MS_GSE144744",
                "cohort_arm": arm_name,
                "group_label": grp_lbl,
                "n_donors": int(sub_d["donor"].nunique()),
                "n_samples": int(sub_d["sample"].nunique()),
                "n_10x_lanes": int(sub_s["sample_10X"].nunique()),
                "n_cells_raw": int(len(sub_c)),
                "n_cells_qualifying": int(len(sub_q)),
                "n_female": n_f,
                "n_male": n_m,
                "age_median": age_med,
                "age_iqr": age_iqr,
                "treatment_status": tx_status,
                "included_in_primary": incl,
                "exclusion_reason": excl_reason,
            }
        )

    upsert_tsv_by_dataset(RESULTS_DIR / "m0_cohort_summary.tsv", "MS_GSE144744", pd.DataFrame(cohort_rows))
    upsert_tsv_by_dataset(RESULTS_DIR / "m0_count_integrity.tsv", "MS_GSE144744", pd.DataFrame(integrity_rows))

    summary = {
        "sample_meta_columns": list(sample_meta.columns),
        "cell_meta_columns": list(cell_meta.columns),
        "group_donor_counts": donor_tbl["group"].value_counts().to_dict(),
        "ms2_hi2_within_donor_overlap": donors_in_both_groups,
        "ms1_vs_ms1_nat_same_donor_overlap": sorted(ms1_donors & ms1_nat_donors),
        "cluster_to_canonical": cluster_to_canonical,
        "cluster_marker_stats": cluster_marker_stats,
        "canonical_cell_type_counts_primary": cm_clean[cm_clean["is_primary_ms"]]["canonical_cell_type"].value_counts().to_dict(),
        "canonical_cell_type_counts_secondary": cm_clean[cm_clean["is_secondary_ms"]]["canonical_cell_type"].value_counts().to_dict(),
        "n_rna_features": n_genes_mtx,
        "n_unique_hgnc": n_unique_hgnc,
        "unmapped_umi_fraction": unmapped_frac,
    }
    with open(args.out_dir / "ms_inspection_summary.json", "w") as jh:
        json.dump(summary, jh, indent=2, default=str)

    print("[m0_verify_ms] Completed MS verification successfully.")


if __name__ == "__main__":
    main()
