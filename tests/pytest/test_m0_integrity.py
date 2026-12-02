import re
from conftest import (
    assert_required_columns,
    parse_bool_str,
    read_tsv,
    require_repo_file,
)


PROVENANCE_COLS = [
    "dataset",
    "filename",
    "source_url",
    "fallback_used",
    "version_or_release",
    "download_date_utc",
    "bytes",
    "sha256",
    "published_checksum_or_etag",
    "role",
    "local_scratch_path",
]

COHORT_SUMMARY_COLS = [
    "dataset",
    "cohort_arm",
    "group_label",
    "n_donors",
    "n_samples",
    "n_10x_lanes",
    "n_cells_raw",
    "n_cells_qualifying",
    "n_female",
    "n_male",
    "age_median",
    "age_iqr",
    "treatment_status",
    "included_in_primary",
    "exclusion_reason",
]

COUNT_INTEGRITY_COLS = [
    "dataset",
    "check_name",
    "status",
    "observed_value",
    "expected_value",
    "details",
]


def test_provenance_manifest_complete():
    path = require_repo_file("results/provenance_manifest.tsv", "M0")
    cols, rows = read_tsv(path)
    assert_required_columns(cols, PROVENANCE_COLS, "provenance_manifest.tsv")
    assert len(rows) >= 5, "Expected provenance rows for both COVID-19 and MS downloads"

    datasets = set()
    filenames = set()
    sha256_re = re.compile(r"^[0-9a-fA-F]{64}$")
    utc_re = re.compile(r"^\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}:\d{2}")

    for row in rows:
        for col in PROVENANCE_COLS:
            assert row[col].strip() not in ("", "NA"), (
                "Empty/NA '{}' in provenance row for {}".format(col, row.get("filename"))
            )
        assert row["source_url"].startswith(("http://", "https://", "ftp://")), (
            "Invalid source_url: {}".format(row["source_url"])
        )
        size_bytes = int(row["bytes"])
        assert size_bytes > 0, "Non-positive byte size for {}".format(row["filename"])
        assert sha256_re.match(row["sha256"].strip()), (
            "Invalid SHA-256 checksum for {}: {}".format(row["filename"], row["sha256"])
        )
        assert utc_re.match(row["download_date_utc"].strip()), (
            "Invalid UTC timestamp for {}: {}".format(
                row["filename"], row["download_date_utc"]
            )
        )
        datasets.add(row["dataset"].strip().lower())
        filenames.add(row["filename"].strip())

    assert any("covid" in d for d in datasets), "Missing COVID-19 provenance entries"
    assert any("ms" in d for d in datasets), "Missing MS provenance entries"
    assert any(f.endswith(".h5ad") for f in filenames), "Missing COVID-19 h5ad provenance"
    assert "GSE144744_RNA_counts.tar.gz" in filenames, "Missing MS counts archive provenance"
    assert "GSE144744_metadata_per_cell.csv.gz" in filenames, "Missing MS cell metadata provenance"
    assert "GSE144744_metadata_per_sample.csv.gz" in filenames, "Missing MS sample metadata provenance"


def test_count_integrity_report_all_pass():
    path = require_repo_file("results/m0_count_integrity.tsv", "M0")
    cols, rows = read_tsv(path)
    assert_required_columns(cols, COUNT_INTEGRITY_COLS, "m0_count_integrity.tsv")
    assert len(rows) >= 6, "Expected multiple count integrity checks across COVID-19 and MS"

    failed = [r for r in rows if r["status"].strip().upper() == "FAIL"]
    assert not failed, "Count integrity checks contain FAIL status: {}".format(failed)

    allowed_warn_checks = {"obs_vs_sdrf_sample_correspondence"}
    for r in rows:
        st = r["status"].strip().upper()
        chk = r["check_name"].strip()
        assert st in ("PASS", "WARN"), "Unexpected integrity status {} for {}".format(st, chk)
        if st == "WARN":
            assert chk in allowed_warn_checks, "Unexpected WARN status on {}".format(chk)
            assert "m6_sdrf_sample_audit.tsv" in r["details"], (
                "WARN check {} must reference reconciled audit table".format(chk)
            )
            audit_p = require_repo_file("results/m6_sdrf_sample_audit.tsv", "M5")
            _, audit_rows = read_tsv(audit_p)
            assert len(audit_rows) == 2, "Expected 2 audited unmatched SDRF samples"
        else:
            # Never allow unconditional PASS for an unexplained X/Y vs Y/Y ratio mismatch
            obs_m = re.match(r"^(\d+)/(\d+)$", r["observed_value"].strip())
            exp_m = re.match(r"^(\d+)/(\d+)$", r["expected_value"].strip())
            if obs_m and exp_m:
                assert obs_m.groups() == exp_m.groups(), (
                    "Check {} reported PASS despite observed {} != expected {}".format(
                        chk, r["observed_value"], r["expected_value"]
                    )
                )

    by_dataset = {}
    for row in rows:
        ds = row["dataset"].strip().lower()
        by_dataset.setdefault(ds, []).append(row["check_name"].strip().lower())

    covid_checks = " ".join(
        chk for ds, chks in by_dataset.items() if "covid" in ds for chk in chks
    )
    ms_checks = " ".join(
        chk for ds, chks in by_dataset.items() if "ms" in ds for chk in chks
    )
    assert covid_checks, "Missing COVID-19 count integrity checks"
    assert ms_checks, "Missing MS count integrity checks"

    # Required domain-specific integrity themes from R2 / SPEC 6.1
    assert any(k in covid_checks for k in ("integer", "nonneg")), (
        "COVID-19 checks must verify nonnegative integer counts"
    )
    assert any(k in covid_checks for k in ("gene_expression", "adt", "rna", "feature")), (
        "COVID-19 checks must verify Gene Expression RNA-only filtering (zero ADT)"
    )
    assert any(k in covid_checks for k in ("barcode", "metadata")), (
        "COVID-19 checks must verify barcode-to-metadata correspondence"
    )
    assert any(k in ms_checks for k in ("integer", "nonneg")), (
        "MS checks must verify nonnegative integer counts"
    )
    assert any(k in ms_checks for k in ("lane", "sample_10x", "aggregat")), (
        "MS checks must verify technical lane aggregation"
    )
    assert any(k in ms_checks for k in ("barcode", "metadata")), (
        "MS checks must verify barcode-to-metadata correspondence"
    )


def test_cohort_summary_rules():
    path = require_repo_file("results/m0_cohort_summary.tsv", "M0")
    cols, rows = read_tsv(path)
    assert_required_columns(cols, COHORT_SUMMARY_COLS, "m0_cohort_summary.tsv")
    assert len(rows) >= 4, "Expected cohort summary rows for COVID-19 and MS arms"

    primary_covid = []
    primary_ms = []
    for row in rows:
        ds = row["dataset"].strip().lower()
        arm = row["cohort_arm"].strip().upper()
        grp = row["group_label"].strip().upper()
        included = parse_bool_str(row["included_in_primary"])
        n_donors = int(row["n_donors"])
        n_samples = int(row["n_samples"])
        n_female = int(row["n_female"])
        n_male = int(row["n_male"])
        n_cells_raw = int(row["n_cells_raw"])
        n_cells_qual = int(row["n_cells_qualifying"])
        treatment = row["treatment_status"].strip().lower()

        assert n_cells_qual <= n_cells_raw, (
            "Qualifying cells exceed raw cells in {}:{}".format(ds, arm)
        )

        if "covid" in ds and included:
            primary_covid.append(row)
            assert n_donors == n_samples, (
                "COVID-19 primary must enforce 1 sample per donor ({}: {} donors vs {} samples)".format(
                    grp, n_donors, n_samples
                )
            )
            assert "lps" not in grp.lower() and "non_covid" not in grp.lower(), (
                "Excluded COVID arm marked included_in_primary=TRUE: {}".format(row)
            )

        if "ms" in ds:
            if included:
                primary_ms.append(row)
                assert n_male == 0, (
                    "Primary MS cohort must be female-only, found n_male={} in {}".format(
                        n_male, row
                    )
                )
                assert n_female == n_donors, (
                    "Primary MS female count mismatch in {}".format(row)
                )
                assert "naive" in treatment or "control" in treatment or "healthy" in treatment, (
                    "Primary MS treatment_status invalid: {}".format(treatment)
                )
                assert "ms1" not in grp and "ppms" not in grp and "nat" not in grp, (
                    "Non-primary MS group included in primary: {}".format(row)
                )
            else:
                if "MS1" in arm or "MS1" in grp:
                    if "NAT" not in arm and "NAT" not in grp:
                        # MS1 previously treated patients must never be called treatment-naive
                        assert "treatment-naive" not in treatment and "treatment_naive" not in treatment, (
                            "Previously treated MS1 row mislabeled as treatment-naive: {}".format(row)
                        )
                if "PPMS" in arm or "PPMS" in grp or "NAT" in arm or "NAT" in grp:
                    assert not included

    assert len(primary_covid) >= 2, "Expected primary COVID-19 case and control rows"
    assert len(primary_ms) >= 2, "Expected primary MS (MS2 and HI2) rows"
    ms_primary_cases = sum(
        int(r["n_donors"])
        for r in primary_ms
        if "MS2" in r["group_label"].upper() or "CASE" in r["group_label"].upper() or "RRMS" in r["group_label"].upper()
    )
    ms_primary_ctrls = sum(
        int(r["n_donors"])
        for r in primary_ms
        if "HI2" in r["group_label"].upper() or "CTRL" in r["group_label"].upper() or "CONTROL" in r["group_label"].upper() or "HEALTHY" in r["group_label"].upper()
    )
    assert ms_primary_cases == 11, "Expected 11 primary MS2 cases, got {}".format(ms_primary_cases)
    assert ms_primary_ctrls == 11, "Expected 11 primary HI2 controls, got {}".format(ms_primary_ctrls)
