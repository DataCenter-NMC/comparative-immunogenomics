"""Audit the 2 obs-vs-SDRF sample_id mismatches in COVID-19 (E-MTAB-10026) and update m0_count_integrity.tsv."""

from __future__ import annotations

import sys
from pathlib import Path

import h5py
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.io import (
    DATA_DIR,
    INTERMEDIATES_DIR,
    RESULTS_DIR,
    atomic_write_tsv,
    read_h5_dataframe,
)


def main() -> None:
    sdrf_path = DATA_DIR / "covid" / "E-MTAB-10026.sdrf.txt"
    h5ad_path = DATA_DIR / "covid" / "covid_portal_210320_with_raw.h5ad"
    cells_path = INTERMEDIATES_DIR / "m0" / "covid_cell_metadata.parquet"
    donors_path = INTERMEDIATES_DIR / "m0" / "covid_donor_metadata.tsv"

    sdrf = pd.read_csv(sdrf_path, sep="\t", dtype=str)
    cells = pd.read_parquet(cells_path)
    donors = pd.read_csv(donors_path, sep="\t", dtype=str)

    # Read Site / Collection_Day / Resample from h5ad obs directly (metadata only, fast)
    with h5py.File(h5ad_path, "r") as f:
        raw_obs = read_h5_dataframe(f["obs"])

    obs_samples = set(cells["sample_id"].astype(str).unique())
    sdrf_sources = set(sdrf["Source Name"].dropna().astype(str).str.strip().unique())
    unmatched_obs = sorted(obs_samples - sdrf_sources)
    unmatched_sdrf = sorted(sdrf_sources - obs_samples)

    # Check downstream inclusion tables
    m1_donors = pd.read_csv(INTERMEDIATES_DIR / "m1" / "covid_whole_pbmc_donors.tsv", sep="\t", dtype=str)
    m2_comp = pd.read_csv(RESULTS_DIR / "m2_composition_donor.tsv", sep="\t", dtype=str)
    m3b_don = pd.read_csv(RESULTS_DIR / "m3b_donor_performance.tsv", sep="\t", dtype=str)
    m3c_don = pd.read_csv(RESULTS_DIR / "m3c_ucell_donor_celltype.tsv", sep="\t", dtype=str)

    m1_sample_set = set(m1_donors["sample_id"].astype(str))
    m1_donor_set = set(m1_donors["donor_id"].astype(str))
    m2_donor_set = set(m2_comp[m2_comp["dataset"] == "COVID19_EMTAB10026"]["donor_id"].astype(str))
    m3b_donor_set = set(m3b_don[m3b_don["direction"] == "ms_ref_to_covid"]["donor_id"].astype(str))
    m3c_donor_set = set(m3c_don[m3c_don["dataset"] == "COVID19_EMTAB10026"]["donor_id"].astype(str))

    audit_rows: list[dict] = []
    for sid in unmatched_obs:
        sub_c = cells[cells["sample_id"].astype(str) == sid]
        sub_raw = raw_obs[raw_obs["sample_id"].astype(str) == sid]
        donor_id = str(sub_c["donor_id"].iloc[0])
        status_sum = str(sub_c["status_summary_std"].iloc[0])
        coll_day = str(sub_raw["Collection_Day"].iloc[0]) if "Collection_Day" in sub_raw.columns else "NA"
        resample = str(sub_raw["Resample"].iloc[0]) if "Resample" in sub_raw.columns else "NA"
        site = str(sub_raw["Site"].iloc[0]) if "Site" in sub_raw.columns else "NA"
        n_raw = int(len(sub_c))
        n_qual = int(sub_c["is_qualifying_pbmc"].sum())
        selected_primary = bool(sub_c["selected_primary_sample"].any())

        # Find SDRF counterpart sharing the same individual ID among unmatched SDRF entries
        sdrf_matches = sdrf[sdrf["Characteristics[individual]"].astype(str).str.strip() == donor_id]
        sdrf_unmatched_for_donor = sorted(
            set(sdrf_matches["Source Name"].astype(str).str.strip()) & set(unmatched_sdrf)
        )
        counterpart = ";".join(sdrf_unmatched_for_donor) if sdrf_unmatched_for_donor else "NONE"
        sdrf_all_for_donor = sorted(set(sdrf_matches["Source Name"].astype(str).str.strip()))

        # Check downstream presence of this specific sample_id (vs another sample from same donor)
        in_m1_sample = sid in m1_sample_set
        donor_selected_samples = sorted(
            donors.loc[donors["donor_id"].astype(str) == donor_id, "sample_id"].astype(str).unique()
        )
        modules: list[str] = []
        if in_m1_sample:
            modules.append("M1_whole_PBMC")
            if donor_id in m2_donor_set:
                modules.append("M2_composition_and_celltype")
            if donor_id in m3b_donor_set:
                modules.append("M3B_mapping")
            if donor_id in m3c_donor_set:
                modules.append("M3C_UCell")
            modules.append("M4_sensitivities")
            modules.append("M6_remediation")

        if not selected_primary:
            assessment = (
                f"Excluded by deterministic 1-sample-per-donor tie-break ({coll_day}/{resample}); "
                f"donor {donor_id} entered via D0 sample {','.join(donor_selected_samples)} (which matches SDRF verbatim). "
                f"Zero contribution to any primary or secondary analysis."
            )
        else:
            assessment = (
                f"Included as sole D0 sample for donor {donor_id} from author-curated portal h5ad obs "
                f"(Site={site}; both BGCV06 and BGCV13 are Cambridge pools in obs and SDRF; "
                f"SDRF lists {counterpart} with disease=COVID-19). Sequence-pool prefix is never a model covariate, "
                f"so covariates and expression matrices are unaffected."
            )

        audit_rows.append(
            {
                "obs_sample_id": sid,
                "donor_id": donor_id,
                "sdrf_matched_counterpart": counterpart,
                "sdrf_all_samples_for_donor": ";".join(sdrf_all_for_donor),
                "discrepancy_type": "upstream_sequence_pool_prefix_transposition_BGCV06_vs_BGCV13",
                "obs_status_summary": status_sum,
                "obs_collection_day": coll_day,
                "obs_resample": resample,
                "obs_site": site,
                "obs_n_cells_raw": n_raw,
                "obs_n_cells_qualifying": n_qual,
                "eligible_primary": "TRUE" if selected_primary else "FALSE",
                "included_in_primary_or_secondary": "TRUE" if in_m1_sample else "FALSE",
                "downstream_modules": ";".join(modules) if modules else "NONE",
                "remediation_assessment": assessment,
            }
        )

    audit_df = pd.DataFrame(audit_rows)
    atomic_write_tsv(audit_df, RESULTS_DIR / "m6_sdrf_sample_audit.tsv")

    # Update results/m0_count_integrity.tsv cleanly (replace PASS with WARN on obs_vs_sdrf_sample_correspondence)
    integ_path = RESULTS_DIR / "m0_count_integrity.tsv"
    integ = pd.read_csv(integ_path, sep="\t", dtype=str, keep_default_na=False)
    mask = (integ["dataset"] == "COVID19_EMTAB10026") & (
        integ["check_name"] == "obs_vs_sdrf_sample_correspondence"
    )
    assert mask.sum() == 1, f"Expected exactly 1 obs_vs_sdrf_sample_correspondence row, found {mask.sum()}"

    integ.loc[mask, "status"] = "WARN"
    integ.loc[mask, "observed_value"] = (
        f"{len(obs_samples) - len(unmatched_obs)}/{len(obs_samples)} exact sample_id "
        "(2 upstream BGCV06<->BGCV13 pool-prefix swaps)"
    )
    integ.loc[mask, "expected_value"] = f"{len(obs_samples)}/{len(obs_samples)} exact sample_id"
    integ.loc[mask, "details"] = (
        "Upstream pool-prefix transposition between h5ad obs (BGCV06_CV0201, BGCV13_CV0326) and SDRF "
        "(BGCV13_CV0201, BGCV06_CV0326). BGCV06_CV0201 (D28 repeat) was excluded (0 downstream impact); "
        "BGCV13_CV0326 (D0 Mild, Cambridge) was retained from author h5ad obs (pool ID unused in models). "
        "Full audit in results/m6_sdrf_sample_audit.tsv."
    )
    atomic_write_tsv(integ, integ_path)

    print(
        f"[m6_sdrf_audit] Audited {len(audit_df)} unmatched obs sample_ids: {unmatched_obs} <-> {unmatched_sdrf}; "
        "updated results/m0_count_integrity.tsv status -> WARN."
    )


if __name__ == "__main__":
    main()
