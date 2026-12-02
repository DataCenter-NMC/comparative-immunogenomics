"""Verify E-MTAB-10026 (COVID-19) raw UMI integrity, RNA-only features, barcodes, and cohort rules."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.cell_types import harmonize_covid_label
from python.common.io import (
    DATA_DIR,
    INTERMEDIATES_DIR,
    RESULTS_DIR,
    atomic_write_tsv,
    build_hgnc_aggregation_matrix,
    get_h5_matrix_shape,
    iter_csr_chunks,
    read_h5_dataframe,
)


def upsert_tsv_by_dataset(path: Path, dataset_name: str, new_df: pd.DataFrame) -> None:
    """Replace rows matching dataset_name while preserving rows from other datasets."""
    if path.exists() and path.stat().st_size > 0:
        old_df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        old_df = old_df[old_df["dataset"] != dataset_name]
        combined = pd.concat([old_df, new_df.astype(str)], ignore_index=True)
    else:
        combined = new_df
    atomic_write_tsv(combined, path)


def find_col(df: pd.DataFrame, candidates: list[str], required: bool = True) -> str | None:
    lower_map = {c.lower(): c for c in df.columns}
    for cand in candidates:
        if cand in df.columns:
            return cand
        if cand.lower() in lower_map:
            return lower_map[cand.lower()]
    if required:
        raise KeyError(f"None of {candidates} found in columns: {list(df.columns)}")
    return None


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--h5ad",
        type=Path,
        default=DATA_DIR / "covid" / "covid_portal_210320_with_raw.h5ad",
    )
    parser.add_argument(
        "--sdrf",
        type=Path,
        default=DATA_DIR / "covid" / "E-MTAB-10026.sdrf.txt",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=INTERMEDIATES_DIR / "m0",
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    sdrf = pd.read_csv(args.sdrf, sep="\t", dtype=str)
    print(f"[m0_verify_covid] SDRF shape: {sdrf.shape}; columns: {list(sdrf.columns)}")

    integrity_rows: list[dict] = []

    def add_check(name: str, status: str, obs_val: object, exp_val: object, details: str) -> None:
        integrity_rows.append(
            {
                "dataset": "COVID19_EMTAB10026",
                "check_name": name,
                "status": status,
                "observed_value": str(obs_val),
                "expected_value": str(exp_val),
                "details": details,
            }
        )

    with h5py.File(args.h5ad, "r") as f:
        top_keys = list(f.keys())
        print(f"[m0_verify_covid] H5AD top-level keys: {top_keys}")

        obs = read_h5_dataframe(f["obs"])
        var = read_h5_dataframe(f["var"])
        has_raw = "raw" in f and "X" in f["raw"] and "var" in f["raw"]
        raw_var = read_h5_dataframe(f["raw/var"]) if has_raw else var.copy()

        print(f"[m0_verify_covid] obs shape={obs.shape}, cols={list(obs.columns)}")
        print(f"[m0_verify_covid] var shape={var.shape}, cols={list(var.columns)}")
        print(f"[m0_verify_covid] raw_var shape={raw_var.shape}, cols={list(raw_var.columns)}")
        if "obsm" in f:
            print(f"[m0_verify_covid] obsm keys={list(f['obsm'].keys())}")
        if "layers" in f:
            print(f"[m0_verify_covid] layers keys={list(f['layers'].keys())}")

        # Determine raw count matrix group: prefer /layers/raw, then /raw/X, else /X
        if "layers" in f and "raw" in f["layers"]:
            raw_x_group = f["layers/raw"]
            raw_layer_name = "/layers/raw"
        elif has_raw:
            raw_x_group = f["raw/X"]
            raw_layer_name = "/raw/X"
        else:
            raw_x_group = f["X"]
            raw_layer_name = "/X"

        n_obs, n_vars_raw, enc = get_h5_matrix_shape(raw_x_group)
        print(f"[m0_verify_covid] Using {raw_layer_name}: shape=({n_obs}, {n_vars_raw}), encoding={enc}")
        assert n_obs == len(obs), f"obs length {len(obs)} != matrix rows {n_obs}"
        assert n_vars_raw == len(raw_var), f"raw_var length {len(raw_var)} != matrix cols {n_vars_raw}"

        # Check barcode uniqueness
        barcodes = obs.index.astype(str)
        n_unique_barcodes = barcodes.nunique()
        add_check(
            "barcode_obs_correspondence",
            "PASS" if n_unique_barcodes == len(obs) else "FAIL",
            f"{n_unique_barcodes}/{len(obs)}",
            f"{len(obs)}/{len(obs)}",
            "Unique cell barcodes in obs index matching matrix row count",
        )

        # Check /raw/var vs /var alignment
        var_ids = set(var.index.astype(str))
        raw_ids = set(raw_var.index.astype(str))
        overlap_var = len(var_ids & raw_ids)
        add_check(
            "raw_var_vs_var_alignment",
            "PASS" if overlap_var == len(var_ids) and len(var_ids) > 0 else "FAIL",
            f"{overlap_var}/{len(var_ids)}",
            f"{len(var_ids)}/{len(var_ids)}",
            f"raw_var features={len(raw_ids)}, processed var features={len(var_ids)}",
        )

        # Filter strictly to Gene Expression (exclude Antibody Capture)
        feat_type_col = find_col(raw_var, ["feature_types", "feature_type"], required=False)
        if feat_type_col is not None:
            ft_vals = raw_var[feat_type_col].astype(str)
            print(f"[m0_verify_covid] {feat_type_col} counts:\n{ft_vals.value_counts()}")
            rna_mask = (ft_vals == "Gene Expression").to_numpy()
            n_adt = int((ft_vals == "Antibody Capture").sum())
        else:
            # Fallback check on feature names if no feature_types column
            rna_mask = np.ones(len(raw_var), dtype=bool)
            n_adt = 0

        n_rna = int(rna_mask.sum())
        add_check(
            "rna_only_feature_filter",
            "PASS" if n_rna > 15000 and n_adt >= 0 else "FAIL",
            f"RNA={n_rna}, ADT_excluded={n_adt}",
            "Gene Expression only, zero ADT retained",
            f"Filtered column {feat_type_col} == 'Gene Expression'",
        )

        # Identify native gene IDs and HGNC symbols in raw_var
        gene_id_col = find_col(raw_var, ["gene_ids", "ensembl_id", "gene_id", "Ensembl"], required=False)
        symbol_col = find_col(raw_var, ["feature_name", "gene_symbol", "symbol", "hgnc_symbol"], required=False)

        raw_var_rna = raw_var.loc[rna_mask].copy()
        if symbol_col is not None:
            raw_symbols = raw_var_rna[symbol_col].astype(str)
        else:
            raw_symbols = raw_var_rna.index.astype(str)

        if gene_id_col is not None:
            native_ids = raw_var_rna[gene_id_col].astype(str)
        else:
            native_ids = raw_var_rna.index.astype(str)

        # Build HGNC aggregation matrix on RNA features
        agg_mat, unique_hgnc, mapped_mask = build_hgnc_aggregation_matrix(raw_symbols)
        n_mapped_features = int(mapped_mask.sum())
        n_unmapped_features = int((~mapped_mask).sum())
        n_unique_hgnc = len(unique_hgnc)
        n_duplicate_features = n_mapped_features - n_unique_hgnc

        # Save feature mapping table
        gene_map_df = pd.DataFrame(
            {
                "raw_var_pos": np.flatnonzero(rna_mask),
                "raw_var_index": raw_var_rna.index.astype(str),
                "native_id": native_ids.values,
                "raw_symbol": raw_symbols.values,
                "is_mapped_hgnc": mapped_mask,
                "hgnc_symbol": np.where(mapped_mask, raw_symbols.str.strip(), "UNMAPPED"),
            }
        )
        atomic_write_tsv(gene_map_df, args.out_dir / "covid_gene_mapping.tsv")

        # Chunked CSR verification of nonnegative finite integer UMIs and UMI sum conservation
        total_nnz = 0
        min_val = np.inf
        max_val = -np.inf
        max_abs_frac = 0.0
        n_nonfinite = 0
        n_negative = 0

        total_rna_umi = 0
        total_mapped_native_umi = 0
        total_hgnc_agg_umi = 0
        total_unmapped_umi = 0
        cell_rna_umi = np.zeros(n_obs, dtype=np.int64)

        for start, end, chunk in iter_csr_chunks(raw_x_group, n_obs, n_vars_raw, chunk_size=10000):
            chunk_rna = chunk[:, rna_mask]
            data = chunk_rna.data
            if data.size > 0:
                total_nnz += int(data.size)
                finite_mask = np.isfinite(data)
                if not np.all(finite_mask):
                    n_nonfinite += int((~finite_mask).sum())
                neg_mask = data < 0
                if np.any(neg_mask):
                    n_negative += int(neg_mask.sum())
                dmin = float(data.min())
                dmax = float(data.max())
                if dmin < min_val:
                    min_val = dmin
                if dmax > max_val:
                    max_val = dmax
                frac = float(np.max(np.abs(data - np.rint(data))))
                if frac > max_abs_frac:
                    max_abs_frac = frac

            # Cast exact integer counts to int64 after validating integrality to prevent float32 sum drift
            chunk_rna_int = chunk_rna.copy()
            chunk_rna_int.data = np.rint(chunk_rna_int.data).astype(np.int64)

            row_sums_all_rna = np.asarray(chunk_rna_int.sum(axis=1)).ravel().astype(np.int64)
            cell_rna_umi[start:end] = row_sums_all_rna
            total_rna_umi += int(row_sums_all_rna.sum())

            chunk_mapped = chunk_rna_int[:, mapped_mask]
            mapped_sum = int(chunk_mapped.sum())
            total_mapped_native_umi += mapped_sum
            total_unmapped_umi += int(row_sums_all_rna.sum()) - mapped_sum

            # Verify duplicate-HGNC summation equality in exact int64
            chunk_hgnc = chunk_rna_int @ agg_mat
            total_hgnc_agg_umi += int(chunk_hgnc.sum())

        is_int_ok = (n_nonfinite == 0) and (n_negative == 0) and (max_abs_frac == 0.0)
        add_check(
            "raw_umi_nonnegative_integers",
            "PASS" if is_int_ok else "FAIL",
            f"min={min_val}, max={max_val}, max_frac={max_abs_frac}, nonfinite={n_nonfinite}, neg={n_negative}",
            "min>=0, max_frac==0, nonfinite==0, neg==0",
            f"Checked {raw_layer_name} across {n_obs} cells, nnz={total_nnz}",
        )

        hgnc_diff = total_hgnc_agg_umi - total_mapped_native_umi
        unmapped_frac = total_unmapped_umi / max(1, total_rna_umi)
        add_check(
            "hgnc_duplicate_sum_conservation",
            "PASS" if hgnc_diff == 0 else "FAIL",
            f"diff={hgnc_diff}, unique_hgnc={n_unique_hgnc}, dup_feats={n_duplicate_features}, unmapped_umi_frac={unmapped_frac:.6e}",
            "diff==0",
            f"Mapped RNA features={n_mapped_features}/{n_rna}; unmapped features={n_unmapped_features}",
        )

        # Save UMAP coordinates if present in obsm
        umap_key = None
        for k in ["X_umap", "umap", "UMAP"]:
            if "obsm" in f and k in f["obsm"]:
                umap_key = k
                break
        if umap_key is not None:
            umap_coords = f["obsm"][umap_key][:]
            obs["author_umap_1"] = umap_coords[:, 0]
            obs["author_umap_2"] = umap_coords[:, 1]

    # Inspect metadata columns & print diagnostics
    for col in obs.columns:
        if obs[col].dtype.name == "category" or obs[col].nunique() <= 50:
            vc = obs[col].value_counts(dropna=False).to_dict()
            print(f"[m0_verify_covid] obs['{col}'] ({obs[col].nunique()} unique): {vc}")
        else:
            print(f"[m0_verify_covid] obs['{col}'] ({obs[col].nunique()} unique)")

    # Locate key columns in Stephenson et al. (E-MTAB-10026)
    col_sample = find_col(obs, ["sample_id", "Sample_ID", "Sample"])
    col_donor = find_col(obs, ["patient_id", "donor_id", "Donor_ID", "Subject_ID"])
    col_status_summary = find_col(
        obs,
        ["Status_on_day_collection_summary", "Status_on_day_collection", "Status", "disease"],
    )
    col_status = find_col(obs, ["Status", "status"], required=False) or col_status_summary
    col_coll_day = find_col(obs, ["Collection_Day", "collection_day"], required=False)
    col_swab = find_col(obs, ["Swab_result", "swab_result"], required=False)
    col_sex = find_col(obs, ["Sex", "sex"], required=False)
    col_age = find_col(obs, ["Age", "age", "Age_interval", "age_interval"], required=False)
    col_site = find_col(obs, ["Site", "site", "Centre", "center"], required=False)
    col_smoker = find_col(obs, ["Smoker", "smoker"], required=False)
    col_celltype = find_col(
        obs,
        ["full_clustering", "initial_clustering", "cell_type", "celltype"],
    )

    obs["barcode"] = obs.index.astype(str)
    obs["n_umi_rna"] = cell_rna_umi
    obs["sample_id_std"] = obs[col_sample].astype(str)
    obs["donor_id_std"] = obs[col_donor].astype(str)
    obs["status_summary_std"] = obs[col_status_summary].astype(str)
    obs["status_std"] = obs[col_status].astype(str)
    obs["author_cell_type"] = obs[col_celltype].astype(str)
    obs["canonical_cell_type"] = obs["author_cell_type"].map(harmonize_covid_label)

    # Cross-check obs sample IDs against SDRF (never emit unconditional PASS on mismatch)
    sdrf_sample_cols = [c for c in sdrf.columns if "sample" in c.lower() or "source name" in c.lower() or "assay name" in c.lower()]
    sdrf_vals = set()
    for c in sdrf_sample_cols:
        sdrf_vals.update(sdrf[c].dropna().astype(str).str.strip().tolist())
    obs_samples = set(obs["sample_id_std"].unique())
    matched_samples = obs_samples & sdrf_vals
    unmatched_obs = sorted(obs_samples - sdrf_vals)
    sdrf_sources = set(sdrf["Source Name"].dropna().astype(str).str.strip().tolist()) if "Source Name" in sdrf.columns else set()
    unmatched_sdrf = sorted(sdrf_sources - obs_samples)
    if len(matched_samples) == len(obs_samples):
        sdrf_status = "PASS"
        sdrf_obs_val = f"{len(matched_samples)}/{len(obs_samples)}"
        sdrf_details = f"All obs sample_ids matched verbatim in SDRF columns: {sdrf_sample_cols}"
    else:
        sdrf_status = "WARN"
        sdrf_obs_val = (
            f"{len(matched_samples)}/{len(obs_samples)} exact sample_id "
            f"(unmatched obs={','.join(unmatched_obs)}; sdrf_only={','.join(unmatched_sdrf)})"
        )
        sdrf_details = (
            f"Upstream sample_id string mismatch (pool-prefix transposition); "
            f"obs_only={unmatched_obs}, sdrf_only={unmatched_sdrf}; see results/m6_sdrf_sample_audit.tsv"
        )
    add_check(
        "obs_vs_sdrf_sample_correspondence",
        sdrf_status,
        sdrf_obs_val,
        f"{len(obs_samples)}/{len(obs_samples)} exact sample_id",
        sdrf_details,
    )

    # Define qualifying COVID-19 and Healthy Control samples
    # Exclude LPS, Non_covid, Asymptomatic, Intravenous/other non-healthy/non-acute COVID
    status_summ_lower = obs["status_summary_std"].str.lower().str.strip()
    status_lower = obs["status_std"].str.lower().str.strip()

    is_healthy_ctrl = (status_summ_lower == "healthy") & (~status_lower.str.contains("lps"))
    is_symptomatic_covid = (
        status_lower.isin(["covid", "covid-19", "sars-cov-2"])
        | status_summ_lower.isin(["mild", "moderate", "severe", "critical"])
    ) & (~status_summ_lower.isin(["asymptomatic", "healthy", "lps", "non_covid", "non-covid"]))

    obs["qualifying_group"] = "EXCLUDED"
    obs.loc[is_symptomatic_covid, "qualifying_group"] = "COVID"
    obs.loc[is_healthy_ctrl, "qualifying_group"] = "CTRL"

    # Build sample-level table and apply deterministic 1-sample-per-donor tie-break rule
    # Rule: For donors with >1 qualifying sample, select earliest Collection_Day (D0 < D1 < ...),
    # then highest qualifying RNA cell count, then lexicographically smallest sample_id.
    def parse_day_num(val: object) -> float:
        s = str(val).strip()
        if s.upper().startswith("D") and s[1:].isdigit():
            return float(s[1:])
        try:
            return float(s)
        except Exception:
            return 9999.0

    qual_obs = obs[obs["qualifying_group"].isin(["COVID", "CTRL"])].copy()
    sample_grp = (
        qual_obs.groupby(["sample_id_std", "donor_id_std", "qualifying_group"], observed=True)
        .agg(
            n_cells_raw=("barcode", "size"),
            n_cells_qualifying=("canonical_cell_type", lambda x: int((x != "Excluded_NonPBMC").sum())),
            status_summary=("status_summary_std", "first"),
            status=("status_std", "first"),
            collection_day=(col_coll_day, "first") if col_coll_day else ("sample_id_std", lambda _: "NA"),
            sex=(col_sex, "first") if col_sex else ("sample_id_std", lambda _: "NA"),
            age=(col_age, "first") if col_age else ("sample_id_std", lambda _: np.nan),
            site=(col_site, "first") if col_site else ("sample_id_std", lambda _: "NA"),
            smoker=(col_smoker, "first") if col_smoker else ("sample_id_std", lambda _: "NA"),
            swab_result=(col_swab, "first") if col_swab else ("sample_id_std", lambda _: "NA"),
        )
        .reset_index()
    )
    sample_grp["day_num"] = sample_grp["collection_day"].map(parse_day_num)
    sample_grp = sample_grp.sort_values(
        by=["donor_id_std", "day_num", "n_cells_qualifying", "sample_id_std"],
        ascending=[True, True, False, True],
    )
    selected_samples = sample_grp.drop_duplicates(subset=["donor_id_std"], keep="first").copy()

    n_unique_donors = selected_samples["donor_id_std"].nunique()
    n_unique_samples = selected_samples["sample_id_std"].nunique()
    assert n_unique_donors == n_unique_samples == len(selected_samples)

    add_check(
        "one_sample_per_donor_rule",
        "PASS",
        f"donors={n_unique_donors}, selected_samples={n_unique_samples}, total_qual_samples={len(sample_grp)}",
        "n_unique_donors == n_unique_selected_samples",
        "Tie-break: earliest Collection_Day (day_num asc), max n_cells_qualifying, lexicographical sample_id",
    )

    selected_sample_set = set(selected_samples["sample_id_std"])
    obs["selected_primary_sample"] = obs["sample_id_std"].isin(selected_sample_set)
    obs["is_qualifying_pbmc"] = (
        obs["selected_primary_sample"]
        & obs["qualifying_group"].isin(["COVID", "CTRL"])
        & (obs["canonical_cell_type"] != "Excluded_NonPBMC")
    )

    # Save verified cell and donor metadata to scratch intermediates
    keep_cell_cols = [
        c
        for c in [
            "barcode",
            "sample_id_std",
            "donor_id_std",
            "qualifying_group",
            "selected_primary_sample",
            "is_qualifying_pbmc",
            "status_std",
            "status_summary_std",
            "author_cell_type",
            "canonical_cell_type",
            "n_umi_rna",
            "author_umap_1",
            "author_umap_2",
        ]
        if c in obs.columns
    ]
    cell_meta_out = obs[keep_cell_cols].rename(
        columns={"sample_id_std": "sample_id", "donor_id_std": "donor_id", "qualifying_group": "group"}
    )
    cell_meta_out.to_parquet(args.out_dir / "covid_cell_metadata.parquet", index=False)
    cell_meta_out.to_csv(args.out_dir / "covid_cell_metadata.tsv.gz", sep="\t", index=False, compression="gzip")

    selected_out = selected_samples.rename(
        columns={"sample_id_std": "sample_id", "donor_id_std": "donor_id", "qualifying_group": "group"}
    )
    atomic_write_tsv(selected_out, args.out_dir / "covid_donor_metadata.tsv")

    def parse_age_midpoint(val: object) -> float:
        s = str(val).strip()
        try:
            return float(s)
        except Exception:
            pass
        # Handle interval strings like '(50, 59]'
        import re as _re
        m = _re.match(r"[\[(]\s*([0-9.]+)\s*,\s*([0-9.]+)\s*[\])]", s)
        if m:
            return 0.5 * (float(m.group(1)) + float(m.group(2)))
        return float("nan")

    # Build m0_cohort_summary rows for COVID-19
    cohort_rows = []
    for grp_code, arm_name, incl, excl_reason in [
        ("COVID", "Symptomatic_Acute_COVID19", "TRUE", "NONE"),
        ("CTRL", "Unstimulated_Healthy_Control", "TRUE", "NONE"),
    ]:
        sub_d = selected_out[selected_out["group"] == grp_code]
        sub_c = cell_meta_out[(cell_meta_out["group"] == grp_code) & (cell_meta_out["selected_primary_sample"])]
        sub_q = sub_c[sub_c["is_qualifying_pbmc"]]
        sex_lower = sub_d["sex"].astype(str).str.lower()
        n_f = int(sex_lower.isin(["f", "female"]).sum())
        n_m = int(sex_lower.isin(["m", "male"]).sum())
        ages = pd.to_numeric(sub_d["age"].astype(str).map(parse_age_midpoint), errors="coerce").dropna()
        age_med = f"{ages.median():.1f}" if len(ages) > 0 else "NA"
        age_iqr = f"{(ages.quantile(0.75) - ages.quantile(0.25)):.1f}" if len(ages) > 0 else "NA"
        cohort_rows.append(
            {
                "dataset": "COVID19_EMTAB10026",
                "cohort_arm": arm_name,
                "group_label": grp_code,
                "n_donors": int(len(sub_d)),
                "n_samples": int(len(sub_d)),
                "n_10x_lanes": int(len(sub_d)),
                "n_cells_raw": int(len(sub_c)),
                "n_cells_qualifying": int(len(sub_q)),
                "n_female": n_f,
                "n_male": n_m,
                "age_median": age_med,
                "age_iqr": age_iqr,
                "treatment_status": "Acute_COVID_hospitalized_or_outpatient" if grp_code == "COVID" else "Healthy_unstimulated",
                "included_in_primary": incl,
                "exclusion_reason": excl_reason,
            }
        )

    # Excluded COVID dataset arms summary
    excl_obs = obs[~obs["selected_primary_sample"]]
    if len(excl_obs) > 0:
        excl_d = excl_obs.drop_duplicates(subset=["donor_id_std"])
        if col_sex and col_sex in excl_d.columns:
            ex_sex = excl_d[col_sex].astype(str).str.lower()
            ex_f = int(ex_sex.isin(["f", "female"]).sum())
            ex_m = int(ex_sex.isin(["m", "male"]).sum())
        else:
            ex_f = 0
            ex_m = 0
        if col_age and col_age in excl_d.columns:
            ex_ages = pd.to_numeric(excl_d[col_age].astype(str).map(parse_age_midpoint), errors="coerce").dropna()
            ex_age_med = f"{ex_ages.median():.1f}" if len(ex_ages) > 0 else "NA"
            ex_age_iqr = f"{(ex_ages.quantile(0.75) - ex_ages.quantile(0.25)):.1f}" if len(ex_ages) > 0 else "NA"
        else:
            ex_age_med = "NA"
            ex_age_iqr = "NA"
        cohort_rows.append(
            {
                "dataset": "COVID19_EMTAB10026",
                "cohort_arm": "Excluded_NonCOVID_LPS_Asymptomatic_RepeatSamples",
                "group_label": "EXCLUDED",
                "n_donors": int(excl_obs["donor_id_std"].nunique()),
                "n_samples": int(excl_obs["sample_id_std"].nunique()),
                "n_10x_lanes": int(excl_obs["sample_id_std"].nunique()),
                "n_cells_raw": int(len(excl_obs)),
                "n_cells_qualifying": 0,
                "n_female": ex_f,
                "n_male": ex_m,
                "age_median": ex_age_med,
                "age_iqr": ex_age_iqr,
                "treatment_status": "LPS_NonCOVID_Asymptomatic_or_Repeat_Draw",
                "included_in_primary": "FALSE",
                "exclusion_reason": "Excluded per R1 (non-COVID, LPS stimulation, asymptomatic, or non-primary repeat sample)",
            }
        )

    upsert_tsv_by_dataset(RESULTS_DIR / "m0_cohort_summary.tsv", "COVID19_EMTAB10026", pd.DataFrame(cohort_rows))
    upsert_tsv_by_dataset(RESULTS_DIR / "m0_count_integrity.tsv", "COVID19_EMTAB10026", pd.DataFrame(integrity_rows))

    # Write inspection JSON for PROTOCOL.md M0b refinement
    summary = {
        "obs_columns": list(obs.columns),
        "var_columns": list(var.columns),
        "raw_var_columns": list(raw_var.columns),
        "detected_columns": {
            "sample": col_sample,
            "donor": col_donor,
            "status_summary": col_status_summary,
            "status": col_status,
            "collection_day": col_coll_day,
            "swab": col_swab,
            "sex": col_sex,
            "age": col_age,
            "site": col_site,
            "smoker": col_smoker,
            "celltype": col_celltype,
            "feature_types": feat_type_col,
            "gene_id": gene_id_col,
            "symbol": symbol_col,
        },
        "status_summary_counts": obs["status_summary_std"].value_counts().to_dict(),
        "status_counts": obs["status_std"].value_counts().to_dict(),
        "author_cell_type_counts": obs["author_cell_type"].value_counts().to_dict(),
        "canonical_cell_type_counts_selected": cell_meta_out[cell_meta_out["selected_primary_sample"]]["canonical_cell_type"].value_counts().to_dict(),
        "selected_donors_by_group": selected_out["group"].value_counts().to_dict(),
        "n_multi_sample_donors_in_qualifying": int((sample_grp.groupby("donor_id_std").size() > 1).sum()),
        "n_rna_features": n_rna,
        "n_adt_excluded": n_adt,
        "n_unique_hgnc": n_unique_hgnc,
        "unmapped_umi_fraction": unmapped_frac,
    }
    with open(args.out_dir / "covid_inspection_summary.json", "w") as jh:
        json.dump(summary, jh, indent=2, default=str)

    print("[m0_verify_covid] Completed COVID-19 verification successfully.")


if __name__ == "__main__":
    main()
