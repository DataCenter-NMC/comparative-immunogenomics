"""V2-M1 Preparation: GSE137143 sample audit, HGNC count aggregation, and RSEM sensitivity export.

Strictly implements frozen rules in V2_PROTOCOL.md §2 and SPEC.md §4.2:
- Primary matrix: GSE137143_raw_counts_GRCh38.p13_NCBI.tsv.gz mapped via Human.GRCh38.p13.annot.tsv.gz
- Exact nonnegative integer verification & duplicate HGNC sum conservation (diff == 0)
- Retains *rep sole profiles (GSM4071577, GSM4071578, GSM4071589) directly (1 profile/donor/cell_type)
- Excludes 9 marker-discordant/monocyte-contaminated GSMs, 8 missing-NCBI GSMs, and non-RR subtypes
- Exports independent CD4, CD8, CD14 NCBI and RSEM round(expected_count) matrices + metadata to
  $SCRATCH_ROOT/intermediates/v2/m1/ (never combining compartments from the same donor).
"""

from __future__ import annotations

import gzip
import io
import json
import re
import sys
import tarfile
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.v2_io import (
    GSE137143_ANNOT_DIR,
    GSE137143_RAW_DIR,
    RESULTS_DIR,
    V2_M0_DIR,
    V2_M1_DIR,
    atomic_write_tsv,
    is_valid_hgnc_symbol,
)

CELLTYPE_CONFIG = [
    ("CD4+ T cells", "CD4_T", "cd4"),
    ("CD8+ T cells", "CD8_T", "cd8"),
    ("CD14+ monocytes", "CD14_Mono", "cd14"),
]

EXPECTED_PRIMARY_COUNTS = {
    "CD4+ T cells": {"RR": 63, "HC": 18, "RR_age": 62, "HC_age": 17},
    "CD8+ T cells": {"RR": 62, "HC": 20, "RR_age": 61, "HC_age": 19},
    "CD14+ monocytes": {"RR": 64, "HC": 20, "RR_age": 63, "HC_age": 18},
}


def load_ncbi_annotation(annot_path: Path) -> tuple[dict[str, str], pd.DataFrame, dict[str, str]]:
    """Load Human.GRCh38.p13.annot.tsv.gz and build Entrez->Symbol and Ensembl->Symbol maps."""
    annot = pd.read_csv(annot_path, sep="\t", compression="gzip", dtype=str, low_memory=False)
    annot["GeneID"] = annot["GeneID"].astype(str).str.strip()
    annot["Symbol"] = annot["Symbol"].fillna("").astype(str).str.strip()
    annot["GeneType"] = annot["GeneType"].fillna("unknown").astype(str).str.strip()
    annot["EnsemblGeneID"] = annot["EnsemblGeneID"].fillna("").astype(str).str.strip()

    entrez_to_sym: dict[str, str] = {}
    sym_to_entrez: dict[str, list[str]] = defaultdict(list)
    sym_to_types: dict[str, list[str]] = defaultdict(list)
    ensg_to_syms: dict[str, set[str]] = defaultdict(set)

    for gid, sym, gtype, ensg in zip(
        annot["GeneID"], annot["Symbol"], annot["GeneType"], annot["EnsemblGeneID"]
    ):
        if is_valid_hgnc_symbol(sym):
            entrez_to_sym[gid] = sym
            sym_to_entrez[sym].append(gid)
            if gtype and gtype not in sym_to_types[sym]:
                sym_to_types[sym].append(gtype)
            if ensg and ensg.lower() not in {"na", "nan", "none"}:
                ensg_clean = ensg.split(".")[0].strip()
                if ensg_clean:
                    ensg_to_syms[ensg_clean].add(sym)

    # Keep only unambiguous Ensembl -> HGNC mappings from NCBI annot
    ensg_unique_to_sym = {
        k: next(iter(v)) for k, v in ensg_to_syms.items() if len(v) == 1
    }

    gene_annot_rows = []
    for sym in sorted(sym_to_entrez.keys()):
        gtypes = sym_to_types[sym]
        is_pc = "protein-coding" in gtypes
        gene_annot_rows.append(
            {
                "gene_symbol": sym,
                "entrez_ids": ";".join(sorted(sym_to_entrez[sym])),
                "gene_types": ";".join(gtypes),
                "is_protein_coding": "TRUE" if is_pc else "FALSE",
            }
        )
    gene_annot_df = pd.DataFrame(gene_annot_rows)
    return entrez_to_sym, gene_annot_df, ensg_unique_to_sym


def load_and_aggregate_ncbi_counts(
    counts_path: Path, entrez_to_sym: dict[str, str]
) -> tuple[pd.DataFrame, dict[str, int], int, int]:
    """Load GSE137143_raw_counts_GRCh38.p13_NCBI.tsv.gz, verify nonnegative integers, sum duplicates."""
    raw_df = pd.read_csv(counts_path, sep="\t", compression="gzip", dtype=str, low_memory=False)
    gene_ids = raw_df.iloc[:, 0].astype(str).str.strip().to_numpy()
    gsm_cols = list(raw_df.columns[1:])

    mat = raw_df.iloc[:, 1:].apply(pd.to_numeric, errors="raise").to_numpy()
    if not np.all(np.isfinite(mat)):
        raise ValueError("Non-finite values in NCBI raw count matrix.")
    if float(mat.min()) < 0.0:
        raise ValueError("Negative values in NCBI raw count matrix.")
    if not np.all(mat == np.floor(mat)):
        raise ValueError("Non-integer values in NCBI raw count matrix.")
    mat_int = mat.astype(np.int64)

    syms = np.array([entrez_to_sym.get(gid, "") for gid in gene_ids], dtype=object)
    mapped_mask = np.array([bool(s) for s in syms], dtype=bool)
    n_total_entrez = len(gene_ids)
    n_mapped_entrez = int(mapped_mask.sum())

    mapped_df = pd.DataFrame(mat_int[mapped_mask, :], columns=gsm_cols)
    mapped_df.insert(0, "gene_symbol", syms[mapped_mask])

    before_sums = mat_int[mapped_mask, :].sum(axis=0, dtype=np.int64)
    agg_df = mapped_df.groupby("gene_symbol", sort=True, as_index=False)[gsm_cols].sum()
    after_sums = agg_df[gsm_cols].to_numpy(dtype=np.int64).sum(axis=0, dtype=np.int64)

    max_diff = int(np.max(np.abs(after_sums - before_sums)))
    if max_diff != 0:
        raise AssertionError(f"NCBI HGNC count conservation failed: max_diff={max_diff}")

    sample_totals = {gsm: int(tot) for gsm, tot in zip(gsm_cols, after_sums)}
    print(
        f"[v2_m1_prepare] NCBI matrix: {n_total_entrez} Entrez -> {n_mapped_entrez} mapped -> "
        f"{len(agg_df)} unique HGNC x {len(gsm_cols)} GSMs (max_conservation_diff={max_diff})"
    )
    return agg_df, sample_totals, n_total_entrez, n_mapped_entrez


def parse_rsem_tar(
    tar_path: Path,
    ensg_unique_to_sym: dict[str, str],
    target_gsms: set[str],
) -> tuple[dict[str, float], pd.DataFrame, int]:
    """Stream GSE137143_RAW.tar once to get RSEM sums for all 427 GSMs and integer rounded counts for target GSMs."""
    rsem_sums: dict[str, float] = {}
    rsem_cols: dict[str, np.ndarray] = {}
    unique_rsem_syms: list[str] = []
    inv_idx: np.ndarray | None = None
    mapped_mask_rsem: np.ndarray | None = None
    max_rsem_diff = 0

    with tarfile.open(tar_path, "r") as tf:
        members = [m for m in tf.getmembers() if m.isfile()]
        for m in members:
            fname = Path(m.name).name
            m_gsm = re.match(r"^(GSM\d+)_", fname)
            if not m_gsm:
                continue
            gsm_id = m_gsm.group(1)
            fobj = tf.extractfile(m)
            if fobj is None:
                continue
            with gzip.open(io.BytesIO(fobj.read()), "rt", encoding="utf-8", errors="replace") as gzf:
                df = pd.read_csv(gzf, sep="\t", usecols=["gene_id", "expected_count"])

            exp_cnt = pd.to_numeric(df["expected_count"], errors="raise").to_numpy(dtype=np.float64)
            if np.any(~np.isfinite(exp_cnt)) or np.any(exp_cnt < 0):
                raise ValueError(f"Invalid RSEM expected_count in {fname}")
            rsem_sums[gsm_id] = float(exp_cnt.sum())

            if inv_idx is None:
                # Build deterministic gene_id -> HGNC symbol map from first RSEM file
                gids = df["gene_id"].astype(str).tolist()
                mapped_syms = []
                for gid in gids:
                    parts = gid.split("_", 1)
                    ensg_clean = parts[0].split(".")[0].strip()
                    sym = ensg_unique_to_sym.get(ensg_clean, "")
                    if not sym and len(parts) == 2 and is_valid_hgnc_symbol(parts[1]):
                        sym = parts[1].strip()
                    mapped_syms.append(sym if is_valid_hgnc_symbol(sym) else "")
                mapped_mask_rsem = np.array([bool(s) for s in mapped_syms], dtype=bool)
                valid_syms = np.array([s for s in mapped_syms if s], dtype=object)
                uniq, inv = np.unique(valid_syms, return_inverse=True)
                unique_rsem_syms = uniq.tolist()
                inv_idx = inv

            if gsm_id in target_gsms:
                assert mapped_mask_rsem is not None and inv_idx is not None
                rounded = np.rint(exp_cnt[mapped_mask_rsem]).astype(np.int64)
                summed = np.bincount(inv_idx, weights=rounded, minlength=len(unique_rsem_syms)).astype(np.int64)
                diff = int(abs(int(summed.sum()) - int(rounded.sum())))
                if diff > max_rsem_diff:
                    max_rsem_diff = diff
                if diff != 0:
                    raise AssertionError(f"RSEM conservation failed for {gsm_id}: diff={diff}")
                rsem_cols[gsm_id] = summed

    rsem_mat_df = pd.DataFrame(rsem_cols)
    rsem_mat_df.insert(0, "gene_symbol", unique_rsem_syms)
    print(
        f"[v2_m1_prepare] RSEM tar: {len(rsem_sums)} GSM sums parsed; "
        f"RSEM matrix={len(unique_rsem_syms)} HGNC x {len(rsem_cols)} GSMs (max_diff={max_rsem_diff})"
    )
    return rsem_sums, rsem_mat_df, max_rsem_diff


def check_rsem_marker_purity(rsem_mat_df: pd.DataFrame, meta_df: pd.DataFrame) -> set[str]:
    """Identify any marker-discordant/contaminated GSMs among RSEM profiles."""
    markers = ["CD3E", "CD4", "CD8A", "CD14"]
    sub = rsem_mat_df[rsem_mat_df["gene_symbol"].isin(markers)].set_index("gene_symbol")
    failed_gsms: set[str] = set()
    for _, row in meta_df.iterrows():
        gsm = row["gsm_id"]
        if gsm not in sub.columns:
            continue
        ann = row["cell_type_norm"]
        cd3e = int(sub.loc["CD3E", gsm])
        cd4 = int(sub.loc["CD4", gsm])
        cd8a = int(sub.loc["CD8A", gsm])
        cd14 = int(sub.loc["CD14", gsm])
        if cd14 > 5000 and cd3e < 5000:
            inferred = "CD14+ monocytes"
        elif cd3e > 5000 and cd8a > 5000 and cd4 < 5000:
            inferred = "CD8+ T cells"
        elif cd3e > 5000 and cd4 > 5000 and cd8a < 5000:
            inferred = "CD4+ T cells"
        else:
            inferred = "MIXED_OR_AMBIGUOUS"
        if inferred != ann or (ann in ("CD4+ T cells", "CD8+ T cells") and (cd14 / max(cd3e, 1)) > 1.0):
            failed_gsms.add(gsm)
    return failed_gsms


def main() -> None:
    V2_M1_DIR.mkdir(parents=True, exist_ok=True)

    series_path = V2_M0_DIR / "gse137143_series_matrix_parsed.tsv"
    audit_json_path = V2_M0_DIR / "gse137143_pre_de_audit.json"
    ncbi_counts_path = GSE137143_RAW_DIR / "GSE137143_raw_counts_GRCh38.p13_NCBI.tsv.gz"
    annot_path = GSE137143_ANNOT_DIR / "Human.GRCh38.p13.annot.tsv.gz"
    tar_path = GSE137143_RAW_DIR / "GSE137143_RAW.tar"

    with open(audit_json_path, "r", encoding="utf-8") as fh:
        pre_audit = json.load(fh)

    sm_df = pd.read_csv(series_path, sep="\t", dtype=str, keep_default_na=False)
    assert len(sm_df) == 427, f"Expected 427 GSMs in series_matrix, got {len(sm_df)}"

    entrez_to_sym, gene_annot_df, ensg_unique_to_sym = load_ncbi_annotation(annot_path)
    atomic_write_tsv(gene_annot_df, V2_M1_DIR / "gse137143_gene_annotation.tsv")

    ncbi_df, ncbi_totals, n_total_entrez, n_mapped_entrez = load_and_aggregate_ncbi_counts(
        ncbi_counts_path, entrez_to_sym
    )

    # Identify all candidate RR naive & HC GSMs for RSEM matrix extraction
    is_rr_naive = (
        (sm_df["disease_state_norm"] == "Multiple sclerosis (MS)")
        & (sm_df["disease_subtype_norm"] == "RR")
        & (sm_df["treatment_naive_norm"] == "Yes")
    )
    is_hc = sm_df["disease_state_norm"] == "Healthy control"
    rsem_candidate_gsms = set(sm_df.loc[is_rr_naive | is_hc, "gsm_id"].tolist())

    rsem_sums, rsem_mat_df, _ = parse_rsem_tar(tar_path, ensg_unique_to_sym, rsem_candidate_gsms)
    rsem_failed_markers = check_rsem_marker_purity(rsem_mat_df, sm_df)
    print(f"[v2_m1_prepare] RSEM marker-purity failures among RR/HC candidates: {sorted(rsem_failed_markers)}")

    # Build strict sample audit table (427 GSMs)
    audit_rows: list[dict[str, Any]] = []
    for _, r in sm_df.iterrows():
        gsm = r["gsm_id"]
        in_ncbi = r["in_ncbi_counts"].lower() == "true"
        mp_pass = r["marker_purity_pass"].lower() == "true"
        is_rep = r["is_technical_replicate"].lower() == "true"
        rep_action = "RETAINED_SOLE_PROFILE" if is_rep else "NONE"

        ds_state = r["disease_state_norm"]
        ds_sub = r["disease_subtype_norm"]
        trt_naive = r["treatment_naive_norm"]
        diag_ok = ((ds_state == "Multiple sclerosis (MS)") and (ds_sub == "RR") and (trt_naive == "Yes")) or (
            ds_state == "Healthy control"
        )

        reasons: list[str] = []
        if not diag_ok:
            if ds_state == "Multiple sclerosis (MS)" and ds_sub != "RR":
                reasons.append(f"NON_RR_SUBTYPE:{ds_sub}")
            elif trt_naive != "Yes" and ds_state != "Healthy control":
                reasons.append(f"NON_NAIVE:{trt_naive}")
            else:
                reasons.append("INELIGIBLE_DIAGNOSIS")
        if not in_ncbi:
            reasons.append("MISSING_FROM_NCBI_COUNTS")
        if in_ncbi and not mp_pass:
            reasons.append(f"MARKER_PURITY_FAIL:{r['marker_purity_note']}")

        included = diag_ok and in_ncbi and mp_pass
        excl_reason = "NONE" if included else ";".join(reasons)

        audit_rows.append(
            {
                "gsm_id": gsm,
                "sample_title": r["sample_title"],
                "donor_id": r["donor_id"],
                "cell_type": r["cell_type_norm"],
                "disease_state": ds_state,
                "disease_subtype": ds_sub if ds_sub else "NA",
                "treatment_naive": trt_naive if trt_naive else "NA",
                "sex": r["gender"],
                "age_at_exam": r["age_at_exam"] if r["age_at_exam"] else "NA",
                "disease_duration": r["disease_duration"] if r["disease_duration"] else "NA",
                "edss": r["edss"] if r["edss"] else "NA",
                "instrument_model": r["instrument_model"],
                "is_technical_replicate": "TRUE" if is_rep else "FALSE",
                "replicate_action": rep_action,
                "included_primary_rrms_vs_hc": "TRUE" if included else "FALSE",
                "exclusion_reason": excl_reason,
                "ncbi_total_counts": str(ncbi_totals[gsm]) if gsm in ncbi_totals else "NA",
                "rsem_expected_count_sum": f"{rsem_sums[gsm]:.2f}" if gsm in rsem_sums else "NA",
            }
        )

    audit_df = pd.DataFrame(audit_rows)
    atomic_write_tsv(audit_df, RESULTS_DIR / "v2_m1_gse137143_sample_audit.tsv")
    print(
        f"[v2_m1_prepare] Wrote results/v2_m1_gse137143_sample_audit.tsv "
        f"({len(audit_df)} rows, primary_included={(audit_df['included_primary_rrms_vs_hc']=='TRUE').sum()})"
    )

    # Verify frozen counts & export per-cell-type NCBI and RSEM matrices + eligibility QC
    qc_rows: list[dict[str, Any]] = []
    hgnc_map_rate = float(n_mapped_entrez) / float(n_total_entrez)

    for ct_long, ct_short, ct_file in CELLTYPE_CONFIG:
        ct_audit = audit_df[audit_df["cell_type"] == ct_long].copy()
        prim = ct_audit[ct_audit["included_primary_rrms_vs_hc"] == "TRUE"].copy()

        # Guarantee 1 GSM per donor per compartment
        if prim["donor_id"].nunique() != len(prim):
            raise AssertionError(f"Duplicate donor detected in primary {ct_long}!")

        prim["group"] = np.where(prim["disease_state"] == "Healthy control", "HC", "RR")
        prim["age_num"] = pd.to_numeric(prim["age_at_exam"].replace("NA", np.nan), errors="coerce")

        n_rr = int((prim["group"] == "RR").sum())
        n_hc = int((prim["group"] == "HC").sum())
        n_rr_age = int(prim.loc[prim["group"] == "RR", "age_num"].notna().sum())
        n_hc_age = int(prim.loc[prim["group"] == "HC", "age_num"].notna().sum())

        exp = EXPECTED_PRIMARY_COUNTS[ct_long]
        assert n_rr == exp["RR"], f"{ct_long} RR count {n_rr} != {exp['RR']}"
        assert n_hc == exp["HC"], f"{ct_long} HC count {n_hc} != {exp['HC']}"
        assert n_rr_age == exp["RR_age"], f"{ct_long} RR age count {n_rr_age} != {exp['RR_age']}"
        assert n_hc_age == exp["HC_age"], f"{ct_long} HC age count {n_hc_age} != {exp['HC_age']}"

        # Eligibility QC rows per diagnosis_arm
        arms = [
            ("RR_Primary", prim[prim["group"] == "RR"], "Treatment-naive RRMS primary arm"),
            ("HC_Primary", prim[prim["group"] == "HC"], "Healthy control primary arm"),
            (
                "Excluded_NonRR_or_QC",
                ct_audit[ct_audit["included_primary_rrms_vs_hc"] == "FALSE"],
                "CIS/PP/RIS/SP/Unknown, missing NCBI counts, or marker-purity failure",
            ),
        ]
        for arm_name, sub_df, arm_note in arms:
            libs = pd.to_numeric(sub_df["ncbi_total_counts"].replace("NA", np.nan), errors="coerce").dropna()
            ages = pd.to_numeric(sub_df["age_at_exam"].replace("NA", np.nan), errors="coerce")
            qc_rows.append(
                {
                    "cell_type": ct_long,
                    "diagnosis_arm": arm_name,
                    "n_gsm_samples": int(len(sub_df)),
                    "n_unique_donors": int(sub_df["donor_id"].nunique()),
                    "n_technical_replicates_resolved": int((sub_df["is_technical_replicate"] == "TRUE").sum()),
                    "n_eligible_primary_profiles": int(len(sub_df)) if "Primary" in arm_name else 0,
                    "n_female": int((sub_df["sex"] == "F").sum()),
                    "n_male": int((sub_df["sex"] == "M").sum()),
                    "n_age_nonmissing": int(ages.notna().sum()),
                    "median_library_size": f"{float(libs.median()):.1f}" if len(libs) > 0 else "NA",
                    "min_library_size": str(int(libs.min())) if len(libs) > 0 else "NA",
                    "hgnc_mapping_rate": f"{hgnc_map_rate:.6f}",
                    "count_conservation_diff": 0,
                    "notes": arm_note,
                }
            )

        # Export primary NCBI counts & metadata
        prim = prim.sort_values(["group", "donor_id"]).reset_index(drop=True)
        prim_gsms = prim["gsm_id"].tolist()
        meta_out = prim[
            [
                "gsm_id", "donor_id", "group", "cell_type", "sex", "age_at_exam",
                "disease_duration", "edss", "instrument_model", "is_technical_replicate",
                "replicate_action", "ncbi_total_counts",
            ]
        ].copy()
        meta_out["cell_type_short"] = ct_short
        atomic_write_tsv(meta_out, V2_M1_DIR / f"gse137143_{ct_file}_metadata.tsv")

        ct_ncbi = ncbi_df[["gene_symbol"] + prim_gsms].copy()
        ct_ncbi.to_csv(
            V2_M1_DIR / f"gse137143_{ct_file}_ncbi_counts.tsv.gz",
            sep="\t",
            index=False,
            compression="gzip",
        )

        # Export RSEM sensitivity counts & metadata (clean RR naive + HC GSMs in RSEM, excluding marker-purity fails)
        rsem_elig = ct_audit[
            (
                ((ct_audit["disease_state"] == "Multiple sclerosis (MS)")
                 & (ct_audit["disease_subtype"] == "RR")
                 & (ct_audit["treatment_naive"] == "Yes"))
                | (ct_audit["disease_state"] == "Healthy control")
            )
            & (ct_audit["gsm_id"].isin(rsem_mat_df.columns))
            & (~ct_audit["gsm_id"].isin(rsem_failed_markers))
        ].copy()
        # Exclude any NCBI-flagged sample too just in case
        ncbi_failed = set(
            ct_audit.loc[ct_audit["exclusion_reason"].str.startswith("MARKER_PURITY_FAIL"), "gsm_id"].tolist()
        )
        rsem_elig = rsem_elig[~rsem_elig["gsm_id"].isin(ncbi_failed)].copy()
        if rsem_elig["donor_id"].nunique() != len(rsem_elig):
            raise AssertionError(f"Duplicate donor in RSEM {ct_long}!")
        rsem_elig["group"] = np.where(rsem_elig["disease_state"] == "Healthy control", "HC", "RR")
        rsem_elig = rsem_elig.sort_values(["group", "donor_id"]).reset_index(drop=True)
        rsem_gsms = rsem_elig["gsm_id"].tolist()

        rsem_meta_out = rsem_elig[
            ["gsm_id", "donor_id", "group", "cell_type", "sex", "age_at_exam", "is_technical_replicate"]
        ].copy()
        rsem_meta_out["cell_type_short"] = ct_short
        atomic_write_tsv(rsem_meta_out, V2_M1_DIR / f"gse137143_{ct_file}_rsem_metadata.tsv")

        ct_rsem = rsem_mat_df[["gene_symbol"] + rsem_gsms].copy()
        ct_rsem.to_csv(
            V2_M1_DIR / f"gse137143_{ct_file}_rsem_counts.tsv.gz",
            sep="\t",
            index=False,
            compression="gzip",
        )
        print(
            f"[v2_m1_prepare] {ct_short}: NCBI ({n_rr} RR vs {n_hc} HC), "
            f"RSEM ({sum(rsem_elig['group']=='RR')} RR vs {sum(rsem_elig['group']=='HC')} HC)"
        )

    qc_df = pd.DataFrame(qc_rows)
    atomic_write_tsv(qc_df, RESULTS_DIR / "v2_m1_gse137143_eligibility_qc.tsv")
    print(f"[v2_m1_prepare] Wrote results/v2_m1_gse137143_eligibility_qc.tsv ({len(qc_df)} rows)")


if __name__ == "__main__":
    main()
