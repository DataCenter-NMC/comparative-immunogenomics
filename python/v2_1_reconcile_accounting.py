#!/usr/bin/env python3
"""V2.1-M1: Reconcile unique donor, biological sample, technical library/lane,
and sorted compartment profile accounting across all three approved human cohorts:
  1. E-MTAB-10026 (COVID-19 PBMC scRNA-seq)
  2. GSE144744 (MS PBMC scRNA-seq)
  3. GSE137143 (MS sorted-cell bulk RNA-seq)

Reconciles Figure 1b double-counting / omission discrepancies (140->130, 71->62,
141->144) directly from donor-level metadata and sample audit tables, and writes:
  results/v2_donor_accounting_reconciled.tsv
"""

from __future__ import annotations

import os
from pathlib import Path
import pandas as pd


def resolve_repo_root() -> Path:
    env_repo = os.environ.get("REPO_ROOT", "").strip()
    if env_repo:
        return Path(env_repo).resolve()
    return Path(__file__).resolve().parent.parent


def resolve_scratch_root(repo_root: Path) -> Path:
    env_scratch = os.environ.get("SCRATCH_ROOT", "").strip()
    if env_scratch:
        return Path(env_scratch).resolve()
    user = os.environ.get("USER", "")
    cand = Path(f"/dartfs-hpc/scratch/{user}/comparative-immunogenomics")
    if cand.exists():
        return cand
    return repo_root / "work"


def reconcile_covid(m0_dir: Path, cohort_summary: pd.DataFrame) -> dict[str, object]:
    cov_path = m0_dir / "covid_cell_metadata.parquet"
    cov = pd.read_parquet(
        cov_path,
        columns=["donor_id", "sample_id", "group", "selected_primary_sample", "is_qualifying_pbmc"],
    )

    total_unique = int(cov["donor_id"].nunique())
    total_bio_samples = int(cov["sample_id"].nunique())
    # In E-MTAB-10026, each 10x library corresponds 1:1 to a biological sample_id
    tech_libs = total_bio_samples

    prim_mask = cov["selected_primary_sample"].astype(bool)
    prim_donors = set(cov.loc[prim_mask, "donor_id"].astype(str).unique())
    excl_donors = set(cov.loc[~prim_mask, "donor_id"].astype(str).unique())

    overlap_donors = prim_donors & excl_donors
    purely_excl_donors = excl_donors - prim_donors
    secondary_only_donors = set()

    # Cross-arm repeat longitudinal draws by primary donors (causing +10 in Fig 1b)
    repeat_from_primary_samples = int(
        cov.loc[(~prim_mask) & (cov["donor_id"].astype(str).isin(prim_donors)), "sample_id"].nunique()
    )
    within_excl_extra_samples = int(
        cov.loc[(~prim_mask) & (cov["donor_id"].astype(str).isin(purely_excl_donors)), "sample_id"].nunique()
    ) - len(purely_excl_donors)

    # Verify Fig 1b naive sum from v2_cohort_summary.tsv (81 + 23 + 36 = 140)
    cs_cov = cohort_summary[cohort_summary["dataset"] == "COVID19_EMTAB10026"]
    fig1b_naive_sum = int(cs_cov["n_donors"].sum())
    assert fig1b_naive_sum == 140, f"Expected Fig 1b COVID naive sum 140, got {fig1b_naive_sum}"

    n_prim = len(prim_donors)
    n_sec_only = len(secondary_only_donors)
    n_pure_excl = len(purely_excl_donors)
    assert n_prim + n_sec_only + n_pure_excl == total_unique == 130
    assert n_prim == 104
    assert n_sec_only == 0
    assert n_pure_excl == 26
    assert repeat_from_primary_samples == 10
    assert total_bio_samples == 143
    assert tech_libs == 143

    overlap_list = ", ".join(sorted(overlap_donors))
    note = (
        f"Reconciles Fig 1b 140->130: cohort summary summed 81 COVID + 23 CTRL + 36 EXCLUDED = 140, "
        f"double-counting {repeat_from_primary_samples} primary donors ({overlap_list}) who also contributed "
        f"{repeat_from_primary_samples} excluded repeat longitudinal draws (plus {within_excl_extra_samples} repeat draws "
        f"among {n_pure_excl} purely excluded donors = 143 total biological samples/libraries). "
        f"UK multi-center cohort (Cambridge, Newcastle, Sanger; CV*/MH*/BGCV* IDs): strong institutional, "
        f"geographic, and identifier-format support for cross-study independence vs GSE144744/GSE137143, "
        f"though de-identified public cohorts lack cryptographic or globally linked participant identity keys."
    )

    return {
        "dataset": "COVID19_EMTAB10026",
        "cohort_label": "COVID-19 PBMC scRNA-seq (E-MTAB-10026)",
        "total_unique_donors_audited": total_unique,
        "primary_unique_donors": n_prim,
        "secondary_only_unique_donors": n_sec_only,
        "purely_excluded_unique_donors": n_pure_excl,
        "repeat_biological_samples": repeat_from_primary_samples,
        "total_biological_samples": total_bio_samples,
        "technical_libraries_or_lanes": tech_libs,
        "compartment_profiles_eligible": "NA",
        "multi_compartment_donors_3_2_1": "NA",
        "cross_study_independence_note": note,
        "_donor_ids": set(cov["donor_id"].astype(str).unique()),
    }


def reconcile_ms_scrna(m0_dir: Path, cohort_summary: pd.DataFrame) -> dict[str, object]:
    donor_meta = pd.read_csv(m0_dir / "ms_donor_metadata.tsv", sep="\t")
    cell_meta = pd.read_parquet(
        m0_dir / "ms_cell_metadata.parquet",
        columns=["donor", "sample", "sample_10X", "group", "is_primary_ms", "is_secondary_ms"],
    )

    total_unique = int(donor_meta["donor"].nunique())
    assert total_unique == int(cell_meta["donor"].nunique()) == 62
    total_bio_samples = int(donor_meta["sample"].nunique())
    assert total_bio_samples == int(cell_meta["sample"].nunique()) == 71
    tech_libs = int(cell_meta["sample_10X"].nunique())
    assert tech_libs == 204

    prim_donors = set(donor_meta.loc[donor_meta["group"].isin(["MS2", "HI2"]), "donor"].astype(str))
    sec_all_donors = set(donor_meta.loc[donor_meta["group"].isin(["MS1", "HI1"]), "donor"].astype(str))
    sec_only_donors = sec_all_donors - prim_donors
    excl_arm_donors = set(
        donor_meta.loc[~donor_meta["group"].isin(["MS2", "HI2", "MS1", "HI1"]), "donor"].astype(str)
    )

    repeat_donors = excl_arm_donors & (prim_donors | sec_only_donors)
    purely_excl_donors = excl_arm_donors - (prim_donors | sec_only_donors)

    repeat_samples = int(
        donor_meta.loc[
            (donor_meta["group"] == "MS1_nat") & (donor_meta["donor"].astype(str).isin(repeat_donors)),
            "sample",
        ].nunique()
    )

    cs_ms = cohort_summary[cohort_summary["dataset"] == "MS_GSE144744"]
    fig1b_naive_sum = int(cs_ms["n_donors"].sum())
    assert fig1b_naive_sum == 71, f"Expected Fig 1b MS scRNA naive sum 71, got {fig1b_naive_sum}"

    n_prim = len(prim_donors)
    n_sec_only = len(sec_only_donors)
    n_pure_excl = len(purely_excl_donors)
    assert n_prim + n_sec_only + n_pure_excl == total_unique == 62
    assert n_prim == 22
    assert n_sec_only == 19
    assert n_pure_excl == 21
    assert repeat_samples == 9

    pure_nat_only = sorted(
        set(donor_meta.loc[donor_meta["group"] == "MS1_nat", "donor"].astype(str)) - repeat_donors
    )
    note = (
        f"Reconciles Fig 1b 71->62: cohort summary summed 7 arm rows (11+11+9+10+10+10+10 = 71 biological samples "
        f"across 204 10x libraries/lanes), double-counting {repeat_samples} MS1 donors "
        f"({', '.join(sorted(repeat_donors))}) with post-natalizumab *B repeat longitudinal draws in MS1_nat "
        f"(plus 1 MS1_nat-only donor {', '.join(pure_nat_only)}, 10 PPMS, and 10 HI3 = {n_pure_excl} purely excluded donors; "
        f"combined secondary RRMS arm embeds the 22 primary donors + 19 secondary-only donors = 41). "
        f"European cohorts (Oxford/Muenster; HH-OX-*/HH-MU-* IDs): strong institutional, geographic, and "
        f"identifier-format support for independence vs UCSF GSE137143 and UK E-MTAB-10026, without cryptographic "
        f"or globally linked participant identity proof across de-identified public cohorts."
    )

    return {
        "dataset": "MS_GSE144744",
        "cohort_label": "MS PBMC scRNA-seq (GSE144744)",
        "total_unique_donors_audited": total_unique,
        "primary_unique_donors": n_prim,
        "secondary_only_unique_donors": n_sec_only,
        "purely_excluded_unique_donors": n_pure_excl,
        "repeat_biological_samples": repeat_samples,
        "total_biological_samples": total_bio_samples,
        "technical_libraries_or_lanes": tech_libs,
        "compartment_profiles_eligible": "NA",
        "multi_compartment_donors_3_2_1": "NA",
        "cross_study_independence_note": note,
        "_donor_ids": set(donor_meta["donor"].astype(str).unique()),
    }


def reconcile_ms_bulk(repo_root: Path, cohort_summary: pd.DataFrame) -> dict[str, object]:
    audit_path = repo_root / "results" / "v2_m1_gse137143_sample_audit.tsv"
    sa = pd.read_csv(audit_path, sep="\t")

    total_unique = int(sa["donor_id"].nunique())
    assert total_unique == 144
    total_gsm = int(len(sa))
    assert total_gsm == 427

    elig_mask = sa["included_primary_rrms_vs_hc"].astype(str).str.upper().isin(["TRUE", "T", "1", "YES"])
    elig = sa[elig_mask].copy()
    prim_donors = set(elig["donor_id"].astype(str).unique())
    purely_excl_donors = set(sa["donor_id"].astype(str).unique()) - prim_donors

    n_prim = len(prim_donors)
    n_sec_only = 0
    n_pure_excl = len(purely_excl_donors)
    assert n_prim + n_sec_only + n_pure_excl == total_unique == 144
    assert n_prim == 89
    assert n_pure_excl == 55

    n_profiles_elig = int(len(elig))
    assert n_profiles_elig == 247

    comp_counts = elig.groupby("donor_id")["cell_type"].nunique().value_counts().to_dict()
    n_3 = int(comp_counts.get(3, 0))
    n_2 = int(comp_counts.get(2, 0))
    n_1 = int(comp_counts.get(1, 0))
    assert (n_3, n_2, n_1) == (76, 6, 7)
    assert 3 * n_3 + 2 * n_2 + 1 * n_1 == n_profiles_elig

    # Verify Fig 1b CD4-only filter count (63 + 18 + 60 = 141)
    cs_137 = cohort_summary[
        (cohort_summary["dataset"] == "MS_GSE137143")
        & (~cohort_summary["cohort_arm"].str.contains("CD8|CD14", regex=True))
    ]
    fig1b_cd4_sum = int(cs_137["n_donors"].sum())
    assert fig1b_cd4_sum == 141, f"Expected Fig 1b CD4-only sum 141, got {fig1b_cd4_sum}"

    # Verify zero repeat biological samples among eligible donor+compartment profiles
    # (3 *rep GSMs are retained sole profiles; 69016a-CD8-/CD8plus are both excluded)
    assert int(elig.groupby(["donor_id", "cell_type"]).size().max()) == 1
    repeat_samples = 0

    ct_elig_counts = elig["cell_type"].value_counts().to_dict()
    note = (
        f"Reconciles Fig 1b 141->144: Fig 1b previously kept only CD4+ T rows (63+18+60 = 141), omitting 3 donors "
        f"lacking CD4+ GEO profiles but contributing CD8+/CD14+ profiles. Auditing all 427 GSMs yields 144 unique donors: "
        f"89 primary (67 treatment-naive RRMS + 22 HC contributing {n_profiles_elig} eligible profiles: "
        f"CD4+ T={ct_elig_counts.get('CD4+ T cells', 0)}, CD8+ T={ct_elig_counts.get('CD8+ T cells', 0)}, "
        f"CD14+ Mono={ct_elig_counts.get('CD14+ monocytes', 0)}; 3/2/1 compartments = {n_3}/{n_2}/{n_1} donors) "
        f"and 55 purely excluded (39 CIS, 12 PP, 2 RIS, 1 SP, 1 Unknown; 3 *rep technical replicates retained as sole profiles). "
        f"US UCSF EPIC/ORIGINS cohort (numeric+letter IDs): zero exact ID overlap and strong geographic/institutional "
        f"separation vs European GSE144744 and UK E-MTAB-10026, without cryptographic cross-study identity linkage."
    )

    return {
        "dataset": "MS_GSE137143",
        "cohort_label": "MS Sorted-Cell Bulk RNA-seq (GSE137143)",
        "total_unique_donors_audited": total_unique,
        "primary_unique_donors": n_prim,
        "secondary_only_unique_donors": n_sec_only,
        "purely_excluded_unique_donors": n_pure_excl,
        "repeat_biological_samples": repeat_samples,
        "total_biological_samples": total_gsm,
        "technical_libraries_or_lanes": total_gsm,
        "compartment_profiles_eligible": n_profiles_elig,
        "multi_compartment_donors_3_2_1": f"3:{n_3}; 2:{n_2}; 1:{n_1}",
        "cross_study_independence_note": note,
        "_donor_ids": set(sa["donor_id"].astype(str).unique()),
    }


def main() -> None:
    repo_root = resolve_repo_root()
    scratch_root = resolve_scratch_root(repo_root)
    m0_dir = scratch_root / "intermediates" / "m0"
    cohort_summary = pd.read_csv(repo_root / "results" / "v2_cohort_summary.tsv", sep="\t")

    rows = [
        reconcile_covid(m0_dir, cohort_summary),
        reconcile_ms_scrna(m0_dir, cohort_summary),
        reconcile_ms_bulk(repo_root, cohort_summary),
    ]

    # Verify zero exact donor ID overlap across the 3 public cohorts
    cov_ids = rows[0].pop("_donor_ids")
    ms_sc_ids = rows[1].pop("_donor_ids")
    ms_bulk_ids = rows[2].pop("_donor_ids")
    assert len(cov_ids & ms_sc_ids) == 0
    assert len(cov_ids & ms_bulk_ids) == 0
    assert len(ms_sc_ids & ms_bulk_ids) == 0

    cols = [
        "dataset",
        "cohort_label",
        "total_unique_donors_audited",
        "primary_unique_donors",
        "secondary_only_unique_donors",
        "purely_excluded_unique_donors",
        "repeat_biological_samples",
        "total_biological_samples",
        "technical_libraries_or_lanes",
        "compartment_profiles_eligible",
        "multi_compartment_donors_3_2_1",
        "cross_study_independence_note",
    ]
    out_df = pd.DataFrame(rows, columns=cols)

    # Global invariants
    assert int(out_df["total_unique_donors_audited"].sum()) == 336
    assert int(out_df["primary_unique_donors"].sum()) == 215
    assert int(out_df["secondary_only_unique_donors"].sum()) == 19
    assert int(out_df["purely_excluded_unique_donors"].sum()) == 102
    assert (
        out_df["primary_unique_donors"]
        + out_df["secondary_only_unique_donors"]
        + out_df["purely_excluded_unique_donors"]
        == out_df["total_unique_donors_audited"]
    ).all()

    out_path = repo_root / "results" / "v2_donor_accounting_reconciled.tsv"
    out_df.to_csv(out_path, sep="\t", index=False, encoding="utf-8")
    print(f"[v2_1_reconcile_accounting] Wrote {out_path} ({len(out_df)} cohorts; "
          f"215 primary, 19 secondary-only, 102 purely excluded, 336 total unique audited).")


if __name__ == "__main__":
    main()
