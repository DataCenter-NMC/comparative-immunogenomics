"""Resumable downloader and provenance manifest generator for E-MTAB-10026 and GSE144744."""

from __future__ import annotations

import argparse
import datetime as dt
import os
import sys
import time
from pathlib import Path

import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.io import DATA_DIR, RESULTS_DIR, atomic_write_tsv, sha256_file

DOWNLOAD_SPECS = [
    {
        "dataset": "COVID19_EMTAB10026",
        "filename": "E-MTAB-10026.idf.txt",
        "primary_url": "https://www.ebi.ac.uk/biostudies/files/E-MTAB-10026/E-MTAB-10026.idf.txt",
        "version_or_release": "E-MTAB-10026 (BioStudies 2023-11-14)",
        "role": "Investigation description file (IDF) metadata",
        "subdir": "covid",
    },
    {
        "dataset": "COVID19_EMTAB10026",
        "filename": "E-MTAB-10026.sdrf.txt",
        "primary_url": "https://www.ebi.ac.uk/biostudies/files/E-MTAB-10026/E-MTAB-10026.sdrf.txt",
        "version_or_release": "E-MTAB-10026 (BioStudies 2023-11-14)",
        "role": "Sample and data relationship format (SDRF) donor/sample metadata",
        "subdir": "covid",
    },
    {
        "dataset": "COVID19_EMTAB10026",
        "filename": "covid_portal_210320_with_raw.h5ad",
        "primary_url": "https://www.ebi.ac.uk/biostudies/files/E-MTAB-10026/covid_portal_210320_with_raw.h5ad",
        "version_or_release": "covid_portal_210320_with_raw (BioStudies 2023-11-14)",
        "role": "Primary COVID-19 PBMC scRNA-seq AnnData with raw UMI counts and author annotations",
        "subdir": "covid",
    },
    {
        "dataset": "MS_GSE144744",
        "filename": "GSE144744_metadata_per_sample.csv.gz",
        "primary_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144744/suppl/GSE144744_metadata_per_sample.csv.gz",
        "version_or_release": "GSE144744 (GEO 2020-02-04)",
        "role": "Sample/donor/lane clinical and technical covariate metadata",
        "subdir": "ms",
    },
    {
        "dataset": "MS_GSE144744",
        "filename": "GSE144744_metadata_per_cell.csv.gz",
        "primary_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144744/suppl/GSE144744_metadata_per_cell.csv.gz",
        "version_or_release": "GSE144744 (GEO 2020-02-04)",
        "role": "Per-cell author cluster/cell-type annotations and barcode mapping",
        "subdir": "ms",
    },
    {
        "dataset": "MS_GSE144744",
        "filename": "GSE144744_RNA_counts.tar.gz",
        "primary_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144744/suppl/GSE144744_RNA_counts.tar.gz",
        "version_or_release": "GSE144744 (GEO 2020-02-04)",
        "role": "Raw 10x Genomics RNA UMI count matrices across sequencing libraries",
        "subdir": "ms",
    },
]

CELLXGENE_COLLECTION_API = (
    "https://api.cellxgene.cziscience.com/dp/v1/collections/"
    "ddfad306-714d-4cc0-9985-d9072820c530"
)


def head_remote(url: str, timeout: int = 30) -> tuple[int | None, str | None]:
    """Query remote Content-Length and ETag/Last-Modified."""
    resp = requests.head(url, allow_redirects=True, timeout=timeout)
    resp.raise_for_status()
    cl = resp.headers.get("Content-Length")
    expected_bytes = int(cl) if cl is not None and cl.isdigit() else None
    etag = resp.headers.get("ETag")
    last_mod = resp.headers.get("Last-Modified")
    pub = etag.strip() if etag else (f"Last-Modified: {last_mod}" if last_mod else "NA")
    return expected_bytes, pub


def download_with_resume(url: str, dest: Path, max_retries: int = 5) -> tuple[int | None, str]:
    """Stream download with HTTP Range resume and exponential backoff."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    expected_bytes, pub_tag = head_remote(url)

    if dest.exists() and expected_bytes is not None and dest.stat().st_size == expected_bytes:
        print(f"[m0_download] Already complete: {dest.name} ({expected_bytes} bytes)")
        return expected_bytes, pub_tag

    for attempt in range(1, max_retries + 1):
        existing = dest.stat().st_size if dest.exists() else 0
        if expected_bytes is not None and existing > expected_bytes:
            dest.unlink()
            existing = 0

        headers = {"Range": f"bytes={existing}-"} if existing > 0 else {}
        mode = "ab" if existing > 0 else "wb"
        try:
            with requests.get(url, headers=headers, stream=True, allow_redirects=True, timeout=(30, 120)) as r:
                if r.status_code == 416 and expected_bytes is not None and existing == expected_bytes:
                    break
                if existing > 0 and r.status_code == 200:
                    # Server ignored Range; restart cleanly
                    mode = "wb"
                    existing = 0
                r.raise_for_status()
                with open(dest, mode) as fh:
                    for chunk in r.iter_content(chunk_size=4 * 1024 * 1024):
                        if chunk:
                            fh.write(chunk)
            actual = dest.stat().st_size
            if expected_bytes is not None and actual != expected_bytes:
                raise IOError(f"Size mismatch for {dest.name}: got {actual}, expected {expected_bytes}")
            print(f"[m0_download] Downloaded {dest.name}: {actual} bytes")
            return expected_bytes, pub_tag
        except Exception as exc:
            print(f"[m0_download] Attempt {attempt}/{max_retries} failed for {dest.name}: {exc}")
            if attempt == max_retries:
                raise
            time.sleep(min(30, 2 ** attempt))

    return expected_bytes, pub_tag


def resolve_cellxgene_fallback_h5ad() -> str:
    """Resolve CELLxGENE raw/local h5ad asset URL for E-MTAB-10026 fallback."""
    resp = requests.get(CELLXGENE_COLLECTION_API, timeout=30)
    resp.raise_for_status()
    col = resp.json()
    for ds in col.get("datasets", []):
        for asset in ds.get("assets", []):
            if asset.get("filetype") == "H5AD":
                return asset["url"]
    raise RuntimeError("No H5AD asset found in CELLxGENE fallback collection")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=DATA_DIR)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=RESULTS_DIR / "provenance_manifest.tsv",
    )
    args = parser.parse_args()

    rows = []
    for spec in DOWNLOAD_SPECS:
        dest = args.data_dir / spec["subdir"] / spec["filename"]
        url_used = spec["primary_url"]
        fallback_used = "FALSE"
        try:
            _, pub_tag = download_with_resume(url_used, dest)
        except Exception as exc:
            if spec["filename"] == "covid_portal_210320_with_raw.h5ad":
                print(f"[m0_download] BioStudies failed ({exc}); falling back to CELLxGENE.")
                url_used = resolve_cellxgene_fallback_h5ad()
                fallback_used = "TRUE"
                _, pub_tag = download_with_resume(url_used, dest)
            else:
                raise

        byte_size = dest.stat().st_size
        digest = sha256_file(dest)
        ts_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        rows.append(
            {
                "dataset": spec["dataset"],
                "filename": spec["filename"],
                "source_url": url_used,
                "fallback_used": fallback_used,
                "version_or_release": spec["version_or_release"],
                "download_date_utc": ts_utc,
                "bytes": byte_size,
                "sha256": digest,
                "published_checksum_or_etag": pub_tag,
                "role": spec["role"],
                "local_scratch_path": str(dest),
            }
        )

    manifest_df = pd.DataFrame(rows)
    atomic_write_tsv(manifest_df, args.manifest)
    print(f"[m0_download] Wrote provenance manifest -> {args.manifest}")


if __name__ == "__main__":
    main()
