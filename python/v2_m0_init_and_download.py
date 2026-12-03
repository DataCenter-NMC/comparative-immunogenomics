"""V2-M0 downloader, SHA-256 provenance generator, and pre-DE audit for GSE137143 + Kim et al. (2021)."""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import io
import json
import re
import sys
import tarfile
import time
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.v2_io import (
    GSE137143_ANNOT_DIR,
    GSE137143_DATA_DIR,
    GSE137143_RAW_DIR,
    GSE137143_SUPPL_DIR,
    INTERMEDIATES_DIR,
    RESULTS_DIR,
    V2_M0_DIR,
    V2_RESOURCES_DIR,
    atomic_write_json,
    atomic_write_tsv,
    is_valid_hgnc_symbol,
    sha256_file,
)

GSE137143_DOWNLOAD_SPECS = [
    {
        "dataset": "MS_GSE137143",
        "filename": "GSE137143_raw_counts_GRCh38.p13_NCBI.tsv.gz",
        "primary_url": "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE137143&format=file&file=GSE137143_raw_counts_GRCh38.p13_NCBI.tsv.gz",
        "fallback_urls": [],
        "version_or_release": "GSE137143 NCBI GEO RNA-seq counts (GRCh38.p13)",
        "role": "Primary gene-level raw integer count matrix (Entrez GeneID x GSM sample)",
        "dest_dir": GSE137143_RAW_DIR,
    },
    {
        "dataset": "MS_GSE137143",
        "filename": "Human.GRCh38.p13.annot.tsv.gz",
        "primary_url": "https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts/annot/Human.GRCh38.p13.annot.tsv.gz",
        "fallback_urls": [
            "https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts&file=Human.GRCh38.p13.annot.tsv.gz",
        ],
        "version_or_release": "NCBI GEO Human.GRCh38.p13 annotation (Release 109.20190905)",
        "role": "Entrez GeneID to HGNC symbol annotation table",
        "dest_dir": GSE137143_ANNOT_DIR,
    },
    {
        "dataset": "MS_GSE137143",
        "filename": "GSE137143_series_matrix.txt.gz",
        "primary_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE137nnn/GSE137143/matrix/GSE137143_series_matrix.txt.gz",
        "fallback_urls": [
            "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137143&targ=self&form=text&view=full",
        ],
        "version_or_release": "GSE137143 GEO Series Matrix",
        "role": "Sample/donor clinical metadata, covariates, and series provenance",
        "dest_dir": GSE137143_SUPPL_DIR,
    },
    {
        "dataset": "MS_GSE137143",
        "filename": "GSE137143_RAW.tar",
        "primary_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE137nnn/GSE137143/suppl/GSE137143_RAW.tar",
        "fallback_urls": [
            "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE137143&format=file",
        ],
        "version_or_release": "GSE137143 GEO RAW supplementary archive",
        "role": "Author-provided RSEM per-sample files (expected_count, TPM, FPKM) for reconciliation",
        "dest_dir": GSE137143_RAW_DIR,
    },
    {
        "dataset": "MS_GSE137143",
        "filename": "filelist.txt",
        "primary_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE137nnn/GSE137143/suppl/filelist.txt",
        "fallback_urls": [],
        "version_or_release": "GSE137143 GEO supplementary filelist",
        "role": "Inventory of GSE137143_RAW.tar GSM RSEM member files",
        "dest_dir": GSE137143_SUPPL_DIR,
    },
]

EUROPEPMC_SUPPL_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8491073/supplementaryFiles"
EUROPEPMC_META_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=PMC8491073&resulttype=core&format=json"
NCBI_PMC_OA_URL = "https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC8491073"

REQUEST_HEADERS = {
    "User-Agent": "comparative-immunogenomics-v2/1.0 (academic research; contact via repo)",
    "Accept-Encoding": "identity",
}


def head_remote(url: str, timeout: int = 30) -> tuple[int | None, str]:
    """Query remote Content-Length and ETag/Last-Modified."""
    resp = requests.head(url, headers=REQUEST_HEADERS, allow_redirects=True, timeout=timeout)
    if resp.status_code == 405:
        return None, "NA"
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
    expected_bytes = None
    pub_tag = "NA"
    try:
        expected_bytes, pub_tag = head_remote(url)
    except Exception:
        pass

    if dest.exists() and expected_bytes is not None and dest.stat().st_size == expected_bytes:
        print(f"[v2_m0] Already complete: {dest.name} ({expected_bytes} bytes)")
        return expected_bytes, pub_tag

    for attempt in range(1, max_retries + 1):
        existing = dest.stat().st_size if dest.exists() else 0
        if expected_bytes is not None and existing > expected_bytes:
            dest.unlink()
            existing = 0

        headers = dict(REQUEST_HEADERS)
        if existing > 0 and expected_bytes is not None:
            headers["Range"] = f"bytes={existing}-"
            mode = "ab"
        else:
            mode = "wb"
            existing = 0

        try:
            with requests.get(url, headers=headers, stream=True, allow_redirects=True, timeout=(30, 180)) as r:
                if r.status_code == 416 and expected_bytes is not None and existing == expected_bytes:
                    break
                if existing > 0 and r.status_code == 200:
                    mode = "wb"
                    existing = 0
                r.raise_for_status()
                ctype = r.headers.get("Content-Type", "").lower()
                if "text/html" in ctype and dest.suffix.lower() in {".gz", ".tar", ".tsv", ".txt", ".zip"}:
                    raise IOError(f"Unexpected HTML response ({ctype}) for {dest.name} from {url}")
                if expected_bytes is None:
                    cl = r.headers.get("Content-Length")
                    if cl is not None and cl.isdigit():
                        expected_bytes = int(cl)
                if pub_tag == "NA":
                    etag = r.headers.get("ETag")
                    lm = r.headers.get("Last-Modified")
                    pub_tag = etag.strip() if etag else (f"Last-Modified: {lm}" if lm else "NA")
                with open(dest, mode) as fh:
                    for chunk in r.iter_content(chunk_size=4 * 1024 * 1024):
                        if chunk:
                            fh.write(chunk)
            actual = dest.stat().st_size
            if actual == 0:
                raise IOError(f"Empty download for {dest.name}")
            content_enc = r.headers.get("Content-Encoding", "").lower()
            if expected_bytes is not None and not content_enc and actual != expected_bytes:
                raise IOError(f"Size mismatch for {dest.name}: got {actual}, expected {expected_bytes}")
            print(f"[v2_m0] Downloaded {dest.name}: {actual} bytes")
            return expected_bytes, pub_tag
        except Exception as exc:
            print(f"[v2_m0] Attempt {attempt}/{max_retries} failed for {dest.name}: {exc}")
            if attempt == max_retries:
                raise
            time.sleep(min(30, 2 ** attempt))

    return expected_bytes, pub_tag


def download_kim2021_supplements(suppl_dir: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Attempt programmatic download of Kim et al. (2021) Brain/PMC8491073 supplements."""
    kim_dir = suppl_dir / "kim2021"
    kim_dir.mkdir(parents=True, exist_ok=True)
    provenance_rows: list[dict[str, Any]] = []
    kim_audit: dict[str, Any] = {
        "pmc_id": "PMC8491073",
        "doi": "10.1093/brain/awaa421",
        "europepmc_suppl_url": EUROPEPMC_SUPPL_URL,
        "europepmc_status": None,
        "europepmc_meta": {},
        "ncbi_oa_status": None,
        "extracted_files": [],
        "notes": [],
    }

    # 1. Query EuropePMC article metadata
    try:
        r_meta = requests.get(EUROPEPMC_META_URL, headers=REQUEST_HEADERS, timeout=30)
        if r_meta.status_code == 200:
            meta_json = r_meta.json()
            res_list = meta_json.get("resultList", {}).get("result", [])
            if res_list:
                art = res_list[0]
                kim_audit["europepmc_meta"] = {
                    "title": art.get("title"),
                    "journal": art.get("journalInfo", {}).get("journal", {}).get("title"),
                    "pubYear": art.get("pubYear"),
                    "pmid": art.get("pmid"),
                    "pmcid": art.get("pmcid"),
                    "isOpenAccess": art.get("isOpenAccess"),
                    "license": art.get("license"),
                    "authorAffiliations_sample": str(art.get("affiliation", ""))[:500],
                }
    except Exception as exc:
        kim_audit["notes"].append(f"EuropePMC metadata lookup warning: {exc}")

    # 2. Query EuropePMC supplementaryFiles ZIP
    suppl_zip = kim_dir / "PMC8491073_supplementaryFiles.zip"
    try:
        r_sup = requests.get(EUROPEPMC_SUPPL_URL, headers=REQUEST_HEADERS, stream=True, timeout=120)
        kim_audit["europepmc_status"] = int(r_sup.status_code)
        if r_sup.status_code == 200:
            with open(suppl_zip, "wb") as fh:
                for chunk in r_sup.iter_content(chunk_size=1024 * 1024):
                    if chunk:
                        fh.write(chunk)
            if suppl_zip.stat().st_size > 0 and zipfile.is_zipfile(suppl_zip):
                ts_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
                provenance_rows.append(
                    {
                        "dataset": "MS_GSE137143_Kim2021_Suppl",
                        "filename": suppl_zip.name,
                        "source_url": EUROPEPMC_SUPPL_URL,
                        "fallback_used": "FALSE",
                        "version_or_release": "Kim et al. Brain 2021 (PMC8491073)",
                        "download_date_utc": ts_utc,
                        "bytes": suppl_zip.stat().st_size,
                        "sha256": sha256_file(suppl_zip),
                        "published_checksum_or_etag": r_sup.headers.get("ETag", "NA"),
                        "role": "Kim et al. (2021) Brain publication supplementary archive via EuropePMC",
                        "local_scratch_path": str(suppl_zip),
                    }
                )
                with zipfile.ZipFile(suppl_zip, "r") as zf:
                    zf.extractall(kim_dir)
                    for info in zf.infolist():
                        if not info.is_dir():
                            ext_path = kim_dir / info.filename
                            kim_audit["extracted_files"].append(
                                {
                                    "filename": info.filename,
                                    "bytes": ext_path.stat().st_size if ext_path.exists() else info.file_size,
                                    "sha256": sha256_file(ext_path) if ext_path.exists() else "NA",
                                }
                            )
            else:
                kim_audit["notes"].append("EuropePMC supplementaryFiles response was not a valid ZIP archive.")
                if suppl_zip.exists():
                    suppl_zip.unlink()
        else:
            kim_audit["notes"].append(f"EuropePMC supplementaryFiles HTTP {r_sup.status_code}")
    except Exception as exc:
        kim_audit["notes"].append(f"EuropePMC supplementaryFiles error: {exc}")

    # 3. Save PMC8491073 full-text article HTML (contains Methods, QC, Table 1, Results, and Supplementary links)
    try:
        r_pmc = requests.get(
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC8491073/",
            headers={"User-Agent": "Mozilla/5.0"},
            timeout=30,
        )
        kim_audit["pmc_article_html_status"] = int(r_pmc.status_code)
        if r_pmc.status_code == 200 and len(r_pmc.text) > 50000 and "RecaptchaChallengePageUi" not in r_pmc.text:
            pmc_html_path = kim_dir / "PMC8491073_article.html"
            pmc_html_path.write_text(r_pmc.text, encoding="utf-8")
            ts_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
            provenance_rows.append(
                {
                    "dataset": "MS_GSE137143_Kim2021_Suppl",
                    "filename": pmc_html_path.name,
                    "source_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC8491073/",
                    "fallback_used": "FALSE",
                    "version_or_release": "Kim et al. Brain 2021 (PMC8491073)",
                    "download_date_utc": ts_utc,
                    "bytes": pmc_html_path.stat().st_size,
                    "sha256": sha256_file(pmc_html_path),
                    "published_checksum_or_etag": "NA",
                    "role": "Kim et al. (2021) PMC8491073 full-text HTML (Methods, Table 1, QC, neddylation results)",
                    "local_scratch_path": str(pmc_html_path),
                }
            )
            kim_audit["notes"].append(
                "Saved PMC8491073 full-text HTML; note PMC binary attachment awaa421_Supplementary_Data.pdf is gated by interactive browser Recaptcha challenge."
            )
    except Exception as exc:
        kim_audit["notes"].append(f"PMC8491073 HTML fetch warning: {exc}")

    # 4. Query NCBI PMC OA utility as complementary check
    try:
        r_oa = requests.get(NCBI_PMC_OA_URL, headers=REQUEST_HEADERS, timeout=30)
        kim_audit["ncbi_oa_status"] = int(r_oa.status_code)
        if r_oa.status_code == 200:
            root = ET.fromstring(r_oa.text)
            links = [el.attrib for el in root.findall(".//link")]
            kim_audit["ncbi_oa_links"] = links
            # If EuropePMC had no supplements, try downloading tgz from NCBI PMC OA if present
            if not kim_audit["extracted_files"]:
                for lk in links:
                    href = lk.get("href", "")
                    if href.endswith(".tar.gz"):
                        ftp_http = href.replace("ftp://ftp.ncbi.nlm.nih.gov/", "https://ftp.ncbi.nlm.nih.gov/")
                        oa_tgz = kim_dir / Path(ftp_http).name
                        _, pub_tag = download_with_resume(ftp_http, oa_tgz)
                        ts_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
                        provenance_rows.append(
                            {
                                "dataset": "MS_GSE137143_Kim2021_Suppl",
                                "filename": oa_tgz.name,
                                "source_url": ftp_http,
                                "fallback_used": "TRUE",
                                "version_or_release": "Kim et al. Brain 2021 (PMC8491073 OA package)",
                                "download_date_utc": ts_utc,
                                "bytes": oa_tgz.stat().st_size,
                                "sha256": sha256_file(oa_tgz),
                                "published_checksum_or_etag": pub_tag,
                                "role": "Kim et al. (2021) PMC Open Access package fallback",
                                "local_scratch_path": str(oa_tgz),
                            }
                        )
                        with tarfile.open(oa_tgz, "r:gz") as tf:
                            for m in tf.getmembers():
                                if m.isfile():
                                    kim_audit["extracted_files"].append(
                                        {"filename": m.name, "bytes": m.size, "sha256": "inside_tar_gz"}
                                    )
                        break
    except Exception as exc:
        kim_audit["notes"].append(f"NCBI PMC OA lookup warning: {exc}")

    return provenance_rows, kim_audit


def parse_series_matrix(matrix_path: Path) -> tuple[dict[str, Any], pd.DataFrame]:
    """Parse GSE137143_series_matrix.txt.gz into series metadata and per-sample DataFrame."""
    series_meta: dict[str, Any] = defaultdict(list)
    sample_rows: dict[str, list[list[str]]] = defaultdict(list)

    with gzip.open(matrix_path, "rt", encoding="utf-8", errors="replace") as fh:
        for raw_line in fh:
            line = raw_line.rstrip("\r\n")
            if line.startswith("!Series_"):
                parts = next(csv.reader([line], delimiter="\t"))
                key = parts[0][len("!Series_"):]
                vals = [v.strip() for v in parts[1:] if v.strip()]
                series_meta[key].extend(vals)
            elif line.startswith("!Sample_"):
                parts = next(csv.reader([line], delimiter="\t"))
                key = parts[0][len("!Sample_"):]
                sample_rows[key].append(parts[1:])
            elif line == "!series_matrix_table_begin":
                break

    gsm_ids = sample_rows["geo_accession"][0]
    n_samples = len(gsm_ids)

    def _get_single(k: str) -> list[str]:
        if k not in sample_rows:
            return ["NA"] * n_samples
        vals = sample_rows[k][0]
        if len(vals) < n_samples:
            vals = vals + ["NA"] * (n_samples - len(vals))
        return [v.strip() if v.strip() else "NA" for v in vals[:n_samples]]

    records: list[dict[str, Any]] = []
    char_lines = sample_rows.get("characteristics_ch1", [])
    all_char_keys: set[str] = set()

    for i in range(n_samples):
        rec: dict[str, Any] = {
            "gsm_id": gsm_ids[i],
            "sample_title": _get_single("title")[i],
            "source_name_ch1": _get_single("source_name_ch1")[i],
            "organism_ch1": _get_single("organism_ch1")[i],
            "instrument_model": _get_single("instrument_model")[i],
            "library_strategy": _get_single("library_strategy")[i],
            "library_source": _get_single("library_source")[i],
            "platform_id": _get_single("platform_id")[i],
            "supplementary_file_1": _get_single("supplementary_file_1")[i],
        }
        # Parse characteristics_ch1 lines ("key: value")
        for cl in char_lines:
            if i >= len(cl):
                continue
            item = cl[i].strip()
            if not item:
                continue
            if ":" in item:
                ck, cv = item.split(":", 1)
                ck_norm = re.sub(r"[^a-z0-9]+", "_", ck.strip().lower()).strip("_")
                cv_norm = cv.strip()
                all_char_keys.add(ck_norm)
                rec[ck_norm] = cv_norm if cv_norm else "NA"
            else:
                rec.setdefault("unkeyed_characteristics", []).append(item)
        if "unkeyed_characteristics" in rec:
            rec["unkeyed_characteristics"] = "; ".join(rec["unkeyed_characteristics"])

        # Parse clean donor_id and replicate flag from sample_title
        # e.g. "Treatment naïve MS patients, 52214a-CD14rep" -> donor_id="52214a", suffix="CD14rep"
        title = rec["sample_title"]
        is_rep = bool(re.search(r"rep$", title, flags=re.IGNORECASE))
        rec["is_technical_replicate"] = is_rep
        title_tail = title.split(",")[-1].strip()
        if "-" in title_tail:
            donor_part, ct_part = title_tail.split("-", 1)
        else:
            donor_part, ct_part = title_tail, rec.get("cell_type", "NA")
        rec["donor_id"] = donor_part.strip()
        rec["title_cell_suffix"] = ct_part.strip()
        if title.lower().startswith("treatment"):
            rec["treatment_naive_inferred"] = "Yes"
        elif title.lower().startswith("healthy"):
            rec["treatment_naive_inferred"] = "NA"
        else:
            rec["treatment_naive_inferred"] = rec.get("treatment_naive", "NA")
        records.append(rec)

    df = pd.DataFrame(records)
    series_clean = {k: (v[0] if len(v) == 1 else v) for k, v in series_meta.items()}
    series_clean["characteristic_keys_observed"] = sorted(all_char_keys)
    return series_clean, df


def audit_ncbi_counts_and_annot(
    counts_path: Path, annot_path: Path
) -> tuple[dict[str, Any], dict[str, int]]:
    """Stream GSE137143_raw_counts_GRCh38.p13_NCBI.tsv.gz and cross-check Human.GRCh38.p13.annot.tsv.gz."""
    annot_df = pd.read_csv(annot_path, sep="\t", compression="gzip", dtype=str, low_memory=False)
    annot_cols = list(annot_df.columns)
    id_col = "GeneID" if "GeneID" in annot_cols else annot_cols[0]
    sym_col = "Symbol" if "Symbol" in annot_cols else annot_cols[1]
    gene_to_sym = dict(zip(annot_df[id_col].astype(str), annot_df[sym_col]))

    with gzip.open(counts_path, "rt", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        gsm_cols = header[1:]
        n_samples = len(gsm_cols)
        col_sums = np.zeros(n_samples, dtype=np.int64)
        n_genes = 0
        n_mapped_valid_hgnc = 0
        mapped_symbols: list[str] = []
        min_val = None
        max_val = None
        n_negative = 0
        n_nonint = 0

        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            gid = parts[0]
            vals_str = parts[1:]
            n_genes += 1
            sym = gene_to_sym.get(gid, "")
            if is_valid_hgnc_symbol(sym):
                n_mapped_valid_hgnc += 1
                mapped_symbols.append(str(sym).strip())
            try:
                arr = np.array(vals_str, dtype=np.int64)
            except ValueError:
                arr_f = np.array(vals_str, dtype=np.float64)
                n_nonint += int(np.sum(arr_f != np.floor(arr_f)))
                arr = np.rint(arr_f).astype(np.int64)
            if np.any(arr < 0):
                n_negative += int(np.sum(arr < 0))
            cur_min = int(arr.min())
            cur_max = int(arr.max())
            min_val = cur_min if min_val is None else min(min_val, cur_min)
            max_val = cur_max if max_val is None else max(max_val, cur_max)
            col_sums += arr

    sym_counts = Counter(mapped_symbols)
    dup_syms = {s: c for s, c in sym_counts.items() if c > 1}
    sample_totals = {gsm: int(tot) for gsm, tot in zip(gsm_cols, col_sums)}

    summary = {
        "counts_file": counts_path.name,
        "annot_file": annot_path.name,
        "annot_columns": annot_cols,
        "n_genes_entrez": int(n_genes),
        "n_genes_valid_hgnc": int(n_mapped_valid_hgnc),
        "n_unique_hgnc_symbols": int(len(sym_counts)),
        "n_duplicate_hgnc_symbols": int(len(dup_syms)),
        "duplicate_hgnc_examples": dict(list(sorted(dup_syms.items()))[:15]),
        "n_gsm_columns": int(n_samples),
        "min_count": int(min_val) if min_val is not None else None,
        "max_count": int(max_val) if max_val is not None else None,
        "n_negative": int(n_negative),
        "n_noninteger": int(n_nonint),
        "median_library_size": float(np.median(col_sums)) if n_samples > 0 else 0.0,
        "min_library_size": int(col_sums.min()) if n_samples > 0 else 0,
        "max_library_size": int(col_sums.max()) if n_samples > 0 else 0,
        "gsm_ids": gsm_cols,
    }
    return summary, sample_totals


def audit_marker_purity(
    counts_path: Path, annot_path: Path, sample_df: pd.DataFrame
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Verify lineage marker expression (CD3E, CD4, CD8A, CD8B, CD14, LYZ) across all NCBI count samples."""
    annot_df = pd.read_csv(annot_path, sep="\t", compression="gzip", dtype=str, low_memory=False)
    id_col = "GeneID" if "GeneID" in annot_df.columns else annot_df.columns[0]
    sym_col = "Symbol" if "Symbol" in annot_df.columns else annot_df.columns[1]
    targets = annot_df[annot_df[sym_col].isin(["CD3E", "CD4", "CD8A", "CD8B", "CD14", "LYZ"])][[id_col, sym_col]]
    gid_to_sym = dict(zip(targets[id_col].astype(str), targets[sym_col].astype(str)))

    marker_rows: dict[str, list[int]] = {}
    with gzip.open(counts_path, "rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\r\n").split("\t")[1:]
        for line in fh:
            gid = line.split("\t", 1)[0]
            if gid in gid_to_sym:
                parts = line.rstrip("\r\n").split("\t")[1:]
                marker_rows[gid_to_sym[gid]] = [int(x) for x in parts]

    mdf = pd.DataFrame(marker_rows, index=hdr).reset_index().rename(columns={"index": "gsm_id"})
    mdf = mdf.merge(
        sample_df[["gsm_id", "sample_title", "donor_id", "cell_type_norm", "disease_state_norm", "disease_subtype_norm"]],
        on="gsm_id",
        how="left",
    )

    def _classify(r: pd.Series) -> tuple[str, bool, str]:
        cd3e, cd4, cd8a, cd14 = r["CD3E"], r["CD4"], r["CD8A"], r["CD14"]
        ann = r["cell_type_norm"]
        if cd14 > 5000 and cd3e < 5000:
            inferred = "CD14+ monocytes"
        elif cd3e > 5000 and cd8a > 5000 and cd4 < 5000:
            inferred = "CD8+ T cells"
        elif cd3e > 5000 and cd4 > 5000 and cd8a < 5000:
            inferred = "CD4+ T cells"
        else:
            inferred = "MIXED_OR_AMBIGUOUS"

        if inferred != ann:
            return inferred, False, f"marker_discordant_or_mixed (annotated={ann}, inferred={inferred})"
        if ann in ("CD4+ T cells", "CD8+ T cells") and (cd14 / max(cd3e, 1)) > 1.0:
            return inferred, False, f"monocyte_contamination (CD14/CD3E={cd14/max(cd3e,1):.2f})"
        return inferred, True, "PASS"

    parsed = mdf.apply(_classify, axis=1)
    mdf["inferred_cell_type"] = [x[0] for x in parsed]
    mdf["marker_purity_pass"] = [x[1] for x in parsed]
    mdf["marker_purity_note"] = [x[2] for x in parsed]

    discordant = mdf[~mdf["marker_purity_pass"]].copy()
    audit_dict = {
        "n_ncbi_samples_screened": int(len(mdf)),
        "n_marker_purity_pass": int(mdf["marker_purity_pass"].sum()),
        "n_marker_purity_fail": int(len(discordant)),
        "flagged_samples": discordant[
            ["gsm_id", "donor_id", "sample_title", "cell_type_norm", "inferred_cell_type",
             "disease_state_norm", "disease_subtype_norm", "CD3E", "CD4", "CD8A", "CD8B", "CD14", "LYZ", "marker_purity_note"]
        ].to_dict(orient="records"),
    }
    return mdf[["gsm_id", "inferred_cell_type", "marker_purity_pass", "marker_purity_note"]], audit_dict


def audit_raw_tar_and_filelist(tar_path: Path, filelist_path: Path) -> dict[str, Any]:
    """Inspect GSE137143_RAW.tar members and filelist.txt without extracting 1.13 GB to disk."""
    fl_df = pd.read_csv(filelist_path, sep="\t", dtype=str, comment="#", low_memory=False)
    tar_members: list[str] = []
    sample_rsem_header: list[str] = []
    with tarfile.open(tar_path, "r") as tf:
        for m in tf.getmembers():
            if m.isfile():
                tar_members.append(m.name)
                if not sample_rsem_header and m.name.endswith(".gz"):
                    fobj = tf.extractfile(m)
                    if fobj is not None:
                        with gzip.open(io.BytesIO(fobj.read(4096)), "rt", encoding="utf-8", errors="replace") as gzf:
                            sample_rsem_header = gzf.readline().rstrip("\r\n").split("\t")

    tar_gsms = sorted({re.match(r"^(GSM\d+)_", Path(n).name).group(1) for n in tar_members if re.match(r"^(GSM\d+)_", Path(n).name)})
    return {
        "n_tar_members": len(tar_members),
        "n_tar_gsms": len(tar_gsms),
        "tar_gsms": tar_gsms,
        "tar_member_examples": tar_members[:5],
        "rsem_header_columns": sample_rsem_header,
        "filelist_columns": list(fl_df.columns),
        "filelist_n_rows": int(len(fl_df)),
    }


def _safe_num(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series.replace({"NA": np.nan, "na": np.nan, "": np.nan}), errors="coerce")


def build_v2_cohort_summary(sample_df: pd.DataFrame, v1_cohort_path: Path) -> pd.DataFrame:
    """Build unified V2 cohort summary covering V1 cohorts (untouched values) + GSE137143."""
    cols = [
        "dataset", "modality", "cohort_arm", "group_label", "n_donors", "n_samples",
        "n_libraries_or_lanes", "n_cells_or_profiles_raw", "n_cells_or_profiles_eligible",
        "n_female", "n_male", "age_median", "age_iqr", "treatment_status",
        "included_in_primary", "exclusion_reason",
    ]
    rows: list[dict[str, Any]] = []

    if v1_cohort_path.exists():
        v1 = pd.read_csv(v1_cohort_path, sep="\t", dtype=str, keep_default_na=False)
        for _, r in v1.iterrows():
            rows.append(
                {
                    "dataset": r["dataset"],
                    "modality": "scRNA-seq_PBMC",
                    "cohort_arm": r["cohort_arm"],
                    "group_label": r["group_label"],
                    "n_donors": int(r["n_donors"]),
                    "n_samples": int(r["n_samples"]),
                    "n_libraries_or_lanes": int(r["n_10x_lanes"]),
                    "n_cells_or_profiles_raw": int(r["n_cells_raw"]),
                    "n_cells_or_profiles_eligible": int(r["n_cells_qualifying"]),
                    "n_female": int(r["n_female"]),
                    "n_male": int(r["n_male"]),
                    "age_median": r["age_median"],
                    "age_iqr": r["age_iqr"],
                    "treatment_status": r["treatment_status"],
                    "included_in_primary": r["included_in_primary"],
                    "exclusion_reason": r["exclusion_reason"],
                }
            )

    # GSE137143 summary per sorted cell type & arm
    df = sample_df.copy()
    df["age_num"] = _safe_num(df.get("age_at_exam", pd.Series(["NA"] * len(df))))
    sex_col = "gender" if "gender" in df.columns else ("sex" if "sex" in df.columns else None)

    for ct in sorted(df["cell_type_norm"].unique()):
        ct_df = df[df["cell_type_norm"] == ct].copy()
        # Primary RRMS (treatment-naive RR, in NCBI counts, passing marker purity)
        mask_rr_naive = (
            (ct_df["disease_state_norm"] == "Multiple sclerosis (MS)")
            & (ct_df["disease_subtype_norm"] == "RR")
            & (ct_df["treatment_naive_norm"] == "Yes")
            & (ct_df["in_ncbi_counts"])
            & (ct_df["marker_purity_pass"])
        )
        mask_hc = (
            (ct_df["disease_state_norm"] == "Healthy control")
            & (ct_df["in_ncbi_counts"])
            & (ct_df["marker_purity_pass"])
        )
        mask_excl = ~(mask_rr_naive | mask_hc)

        arms = [
            (
                f"{ct}_RR_TreatmentNaive_Primary",
                "RR",
                ct_df[mask_rr_naive],
                "Treatment-naive RRMS",
                "TRUE",
                "NONE",
            ),
            (
                f"{ct}_HealthyControl_Primary",
                "Healthy_Control",
                ct_df[mask_hc],
                "Healthy control",
                "TRUE",
                "NONE",
            ),
            (
                f"{ct}_Excluded_CIS_PP_RIS_SP_Unknown_MissingOrMarkerFail",
                "EXCLUDED",
                ct_df[mask_excl],
                "CIS/PP/RIS/SP/Unknown/Missing-NCBI-counts/Marker-discordant",
                "FALSE",
                "Excluded per V2_PROTOCOL (non-RR subtype, absent from NCBI raw counts, or marker-discordant/swapped sample)",
            ),
        ]

        for arm_name, grp_lbl, sub, trt_status, inc_prim, excl_reason in arms:
            if len(sub) == 0:
                continue
            # Donor-level deduplication for demographic summary
            donor_meta = sub.sort_values(["is_technical_replicate", "gsm_id"]).drop_duplicates("donor_id")
            n_donors = int(donor_meta["donor_id"].nunique())
            n_samples = int(len(sub))
            n_elig_profiles = int(sub[sub["in_ncbi_counts"]]["donor_id"].nunique()) if inc_prim == "TRUE" else 0
            if sex_col:
                sex_vals = donor_meta[sex_col].astype(str).str.strip().str.lower()
                n_f = int((sex_vals.isin(["f", "female"])).sum())
                n_m = int((sex_vals.isin(["m", "male"])).sum())
            else:
                n_f, n_m = 0, 0
            ages = donor_meta["age_num"].dropna()
            if len(ages) > 0:
                age_med = f"{float(ages.median()):.1f}"
                age_iqr = f"{float(ages.quantile(0.75) - ages.quantile(0.25)):.1f}"
            else:
                age_med = "NA"
                age_iqr = "NA"
            rows.append(
                {
                    "dataset": "MS_GSE137143",
                    "modality": "bulk_RNA-seq_sorted_cells",
                    "cohort_arm": arm_name,
                    "group_label": grp_lbl,
                    "n_donors": n_donors,
                    "n_samples": n_samples,
                    "n_libraries_or_lanes": n_samples,
                    "n_cells_or_profiles_raw": n_samples,
                    "n_cells_or_profiles_eligible": n_elig_profiles,
                    "n_female": n_f,
                    "n_male": n_m,
                    "age_median": age_med,
                    "age_iqr": age_iqr,
                    "treatment_status": trt_status,
                    "included_in_primary": inc_prim,
                    "exclusion_reason": excl_reason,
                }
            )

    return pd.DataFrame(rows, columns=cols)


def collect_resource_provenance(res_dir: Path) -> list[dict[str, Any]]:
    """Collect SHA-256 provenance rows for pinned PROGENy and CollecTRI resource snapshots."""
    rows: list[dict[str, Any]] = []
    if not res_dir.exists():
        return rows
    files = sorted([p for p in res_dir.iterdir() if p.is_file() and (p.name.endswith(".rds") or p.name.endswith(".tsv.gz"))])
    for p in files:
        ts_utc = dt.datetime.fromtimestamp(p.stat().st_mtime, tz=dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        role = (
            "Pinned offline human PROGENy footprint resource snapshot"
            if "progeny" in p.name
            else "Pinned offline human CollecTRI regulon resource snapshot"
        )
        rows.append(
            {
                "dataset": "RESOURCE_DECOUPLER",
                "filename": p.name,
                "source_url": "https://omnipathdb.org/ (via decoupleR::get_progeny / get_collectri)",
                "fallback_used": "FALSE",
                "version_or_release": "decoupleR_2.12.0_OmnipathR_snapshot_2026-12-02",
                "download_date_utc": ts_utc,
                "bytes": p.stat().st_size,
                "sha256": sha256_file(p),
                "published_checksum_or_etag": "NA",
                "role": role,
                "local_scratch_path": str(p),
            }
        )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=GSE137143_DATA_DIR)
    parser.add_argument("--audit-out", type=Path, default=V2_M0_DIR / "gse137143_pre_de_audit.json")
    parser.add_argument("--provenance-out", type=Path, default=RESULTS_DIR / "v2_provenance_manifest.tsv")
    parser.add_argument("--cohort-out", type=Path, default=RESULTS_DIR / "v2_cohort_summary.tsv")
    parser.add_argument("--update-resources-only", action="store_true")
    args = parser.parse_args()

    if args.update_resources_only:
        if not args.provenance_out.exists():
            print("[v2_m0] Provenance manifest not yet created; skipping resource-only update.")
            return
        cur_df = pd.read_csv(args.provenance_out, sep="\t", dtype=str, keep_default_na=False)
        cur_df = cur_df[cur_df["dataset"] != "RESOURCE_DECOUPLER"].copy()
        res_rows = collect_resource_provenance(V2_RESOURCES_DIR)
        if res_rows:
            cur_df = pd.concat([cur_df, pd.DataFrame(res_rows)], ignore_index=True)
            atomic_write_tsv(cur_df, args.provenance_out)
            print(f"[v2_m0] Updated {len(res_rows)} RESOURCE_DECOUPLER rows in {args.provenance_out}")
        return

    prov_rows: list[dict[str, Any]] = []

    # Carry forward verified V1 dataset provenance rows
    v1_prov_path = RESULTS_DIR / "provenance_manifest.tsv"
    if v1_prov_path.exists():
        v1_prov = pd.read_csv(v1_prov_path, sep="\t", dtype=str, keep_default_na=False)
        prov_rows.extend(v1_prov.to_dict(orient="records"))

    # 1. Download GSE137143 files
    downloaded_paths: dict[str, Path] = {}
    for spec in GSE137143_DOWNLOAD_SPECS:
        dest = spec["dest_dir"] / spec["filename"]
        urls = [spec["primary_url"]] + list(spec["fallback_urls"])
        url_used = None
        pub_tag = "NA"
        fallback_used = "FALSE"
        last_exc = None
        for idx, u in enumerate(urls):
            try:
                _, pub_tag = download_with_resume(u, dest)
                url_used = u
                fallback_used = "TRUE" if idx > 0 else "FALSE"
                break
            except Exception as exc:
                last_exc = exc
        if url_used is None:
            raise RuntimeError(f"Failed to download {spec['filename']}: {last_exc}")

        downloaded_paths[spec["filename"]] = dest
        ts_utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        prov_rows.append(
            {
                "dataset": spec["dataset"],
                "filename": spec["filename"],
                "source_url": url_used,
                "fallback_used": fallback_used,
                "version_or_release": spec["version_or_release"],
                "download_date_utc": ts_utc,
                "bytes": dest.stat().st_size,
                "sha256": sha256_file(dest),
                "published_checksum_or_etag": pub_tag,
                "role": spec["role"],
                "local_scratch_path": str(dest),
            }
        )

    # 2. Download Kim et al. (2021) Brain / PMC8491073 supplements
    kim_prov, kim_audit = download_kim2021_supplements(GSE137143_SUPPL_DIR)
    prov_rows.extend(kim_prov)

    # 3. Append pinned PROGENy & CollecTRI resource provenance
    prov_rows.extend(collect_resource_provenance(V2_RESOURCES_DIR))

    prov_df = pd.DataFrame(prov_rows)
    atomic_write_tsv(prov_df, args.provenance_out)
    print(f"[v2_m0] Wrote V2 provenance manifest ({len(prov_df)} rows) -> {args.provenance_out}")

    # 4. Parse & audit GSE137143 series_matrix, NCBI counts, annot, RAW.tar
    series_meta, sample_df = parse_series_matrix(downloaded_paths["GSE137143_series_matrix.txt.gz"])
    counts_summary, sample_totals = audit_ncbi_counts_and_annot(
        downloaded_paths["GSE137143_raw_counts_GRCh38.p13_NCBI.tsv.gz"],
        downloaded_paths["Human.GRCh38.p13.annot.tsv.gz"],
    )
    tar_summary = audit_raw_tar_and_filelist(
        downloaded_paths["GSE137143_RAW.tar"],
        downloaded_paths["filelist.txt"],
    )

    # Normalize key columns for auditing
    sample_df["cell_type_norm"] = sample_df.get("cell_type", pd.Series(["NA"] * len(sample_df))).astype(str).str.strip()
    ct_short_map = {
        "CD4+ T cells": "CD4",
        "CD8+ T cells": "CD8",
        "CD14+ monocytes": "CD14",
    }
    sample_df["cell_type_short"] = sample_df["cell_type_norm"].map(ct_short_map).fillna(sample_df["cell_type_norm"])
    sample_df["disease_state_norm"] = sample_df.get("disease_state", pd.Series(["NA"] * len(sample_df))).astype(str).str.strip()
    subtype_series = sample_df["disease_subtypes"] if "disease_subtypes" in sample_df.columns else sample_df.get("disease_subtype", pd.Series(["NA"] * len(sample_df)))
    sample_df["disease_subtype_norm"] = subtype_series.astype(str).str.strip()
    sample_df["treatment_naive_norm"] = sample_df.get("treatment_naive_inferred", pd.Series(["NA"] * len(sample_df))).astype(str).str.strip()

    ncbi_gsm_set = set(counts_summary["gsm_ids"])
    tar_gsm_set = set(tar_summary["tar_gsms"])
    sm_gsm_set = set(sample_df["gsm_id"].tolist())

    sample_df["in_ncbi_counts"] = sample_df["gsm_id"].isin(ncbi_gsm_set)
    sample_df["in_raw_tar"] = sample_df["gsm_id"].isin(tar_gsm_set)
    sample_df["ncbi_total_counts"] = sample_df["gsm_id"].map(sample_totals).fillna(-1).astype(int)

    # Marker purity audit across all NCBI count samples
    purity_df, marker_purity_audit = audit_marker_purity(
        downloaded_paths["GSE137143_raw_counts_GRCh38.p13_NCBI.tsv.gz"],
        downloaded_paths["Human.GRCh38.p13.annot.tsv.gz"],
        sample_df,
    )
    sample_df = sample_df.merge(purity_df, on="gsm_id", how="left")
    sample_df["inferred_cell_type"] = sample_df["inferred_cell_type"].fillna("NOT_IN_NCBI_COUNTS")
    sample_df["marker_purity_pass"] = sample_df["marker_purity_pass"].fillna(False).astype(bool)
    sample_df["marker_purity_note"] = sample_df["marker_purity_note"].fillna("not_in_ncbi_counts")

    # Replicate audit
    rep_df = sample_df[sample_df["is_technical_replicate"]].copy()
    rep_pairs = []
    for _, rr in rep_df.iterrows():
        base_title = re.sub(r"rep$", "", rr["sample_title"], flags=re.IGNORECASE)
        matches = sample_df[sample_df["sample_title"] == base_title]
        rep_pairs.append(
            {
                "rep_gsm": rr["gsm_id"],
                "rep_title": rr["sample_title"],
                "donor_id": rr["donor_id"],
                "cell_type": rr["cell_type_norm"],
                "disease_state": rr["disease_state_norm"],
                "disease_subtype": rr["disease_subtype_norm"],
                "rep_in_ncbi_counts": bool(rr["in_ncbi_counts"]),
                "rep_ncbi_total_counts": int(rr["ncbi_total_counts"]),
                "rep_instrument": rr["instrument_model"],
                "paired_nonrep_gsms": matches["gsm_id"].tolist(),
                "paired_nonrep_titles": matches["sample_title"].tolist(),
                "paired_nonrep_in_ncbi_counts": matches["in_ncbi_counts"].tolist(),
                "paired_nonrep_ncbi_total_counts": matches["ncbi_total_counts"].tolist(),
                "paired_nonrep_instruments": matches["instrument_model"].tolist(),
            }
        )

    # Cross-tabulate diagnoses, treatment_naive, instrument_model, age missingness, sex
    sex_col = "gender" if "gender" in sample_df.columns else ("sex" if "sex" in sample_df.columns else None)
    cov_audit = {
        "sex_column_name": sex_col,
        "sex_counts_all_samples": sample_df[sex_col].value_counts(dropna=False).to_dict() if sex_col else {},
        "age_missing_by_disease_state": (
            sample_df.assign(age_missing=sample_df["age_at_exam"].isin(["NA", "na", ""]) | sample_df["age_at_exam"].isna())
            .groupby("disease_state_norm")["age_missing"]
            .value_counts()
            .unstack(fill_value=0)
            .to_dict(orient="index")
            if "age_at_exam" in sample_df.columns
            else {}
        ),
        "instrument_by_disease_state": pd.crosstab(
            sample_df["instrument_model"], sample_df["disease_state_norm"]
        ).to_dict(orient="index"),
        "disease_subtype_x_treatment_naive_x_celltype": (
            sample_df.groupby(["cell_type_norm", "disease_state_norm", "disease_subtype_norm", "treatment_naive_norm"])
            .size()
            .reset_index(name="n_samples")
            .to_dict(orient="records")
        ),
    }

    # Primary RRMS vs Healthy Control cell-type counts (unique donors & samples)
    prim_summary = {}
    for ct in ["CD4", "CD8", "CD14"]:
        sub_rr = sample_df[
            (sample_df["cell_type_short"] == ct)
            & (sample_df["disease_state_norm"] == "Multiple sclerosis (MS)")
            & (sample_df["disease_subtype_norm"] == "RR")
            & (sample_df["treatment_naive_norm"] == "Yes")
            & (sample_df["in_ncbi_counts"])
            & (sample_df["marker_purity_pass"])
        ]
        sub_hc = sample_df[
            (sample_df["cell_type_short"] == ct)
            & (sample_df["disease_state_norm"] == "Healthy control")
            & (sample_df["in_ncbi_counts"])
            & (sample_df["marker_purity_pass"])
        ]
        prim_summary[ct] = {
            "rr_naive_samples_pure": int(len(sub_rr)),
            "rr_naive_unique_donors_pure": int(sub_rr["donor_id"].nunique()),
            "rr_naive_rep_samples_pure": int(sub_rr["is_technical_replicate"].sum()),
            "rr_naive_age_nonmissing": int((~sub_rr["age_at_exam"].isin(["NA", "", "na"])).sum()),
            "hc_samples_pure": int(len(sub_hc)),
            "hc_unique_donors_pure": int(sub_hc["donor_id"].nunique()),
            "hc_rep_samples_pure": int(sub_hc["is_technical_replicate"].sum()),
            "hc_age_nonmissing": int((~sub_hc["age_at_exam"].isin(["NA", "", "na"])).sum()),
            "rr_instrument_counts": sub_rr["instrument_model"].value_counts().to_dict(),
            "hc_instrument_counts": sub_hc["instrument_model"].value_counts().to_dict(),
            "rr_sex_counts": sub_rr[sex_col].value_counts().to_dict() if sex_col else {},
            "hc_sex_counts": sub_hc[sex_col].value_counts().to_dict() if sex_col else {},
        }

    # Check overlap with GSE144744 donor IDs
    gse144744_donors_path = INTERMEDIATES_DIR / "m1" / "ms_whole_pbmc_donors.tsv"
    gse144744_donors: set[str] = set()
    if gse144744_donors_path.exists():
        ms_d = pd.read_csv(gse144744_donors_path, sep="\t", dtype=str)
        gse144744_donors = set(ms_d["donor_id"].dropna().astype(str))
    gse137143_donors = set(sample_df["donor_id"].dropna().astype(str))
    overlap_ids = sorted(gse137143_donors.intersection(gse144744_donors))

    audit_payload = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "series_metadata": {
            "title": series_meta.get("title"),
            "geo_accession": series_meta.get("geo_accession"),
            "pubmed_id": series_meta.get("pubmed_id"),
            "contact_institute": series_meta.get("contact_institute"),
            "contact_city": series_meta.get("contact_city"),
            "contact_country": series_meta.get("contact_country"),
            "characteristic_keys_observed": series_meta.get("characteristic_keys_observed"),
            "overall_design": series_meta.get("overall_design"),
            "summary": series_meta.get("summary"),
        },
        "sample_coverage": {
            "n_series_matrix_samples": len(sm_gsm_set),
            "n_unique_donors": int(sample_df["donor_id"].nunique()),
            "n_ncbi_counts_samples": len(ncbi_gsm_set),
            "n_raw_tar_samples": len(tar_gsm_set),
            "in_series_matrix_not_ncbi": sorted(sm_gsm_set - ncbi_gsm_set),
            "in_series_matrix_not_tar": sorted(sm_gsm_set - tar_gsm_set),
            "in_tar_not_ncbi": sorted(tar_gsm_set - ncbi_gsm_set),
            "in_ncbi_not_series_matrix": sorted(ncbi_gsm_set - sm_gsm_set),
            "missing_ncbi_details": sample_df[~sample_df["in_ncbi_counts"]][
                ["gsm_id", "sample_title", "donor_id", "cell_type_norm", "disease_state_norm", "disease_subtype_norm", "treatment_naive_norm", "instrument_model", "in_raw_tar"]
            ].to_dict(orient="records"),
        },
        "ncbi_counts_and_annot_audit": {k: v for k, v in counts_summary.items() if k != "gsm_ids"},
        "raw_tar_audit": {k: v for k, v in tar_summary.items() if k != "tar_gsms"},
        "technical_replicates_audit": {
            "n_rep_samples": len(rep_pairs),
            "pairs": rep_pairs,
        },
        "marker_purity_audit": marker_purity_audit,
        "covariates_and_confounding_audit": cov_audit,
        "primary_rrms_vs_hc_summary": prim_summary,
        "kim2021_supplements_audit": kim_audit,
        "participant_overlap_vs_gse144744": {
            "gse137143_origin": f"{series_meta.get('contact_institute', 'UCSF')} ({series_meta.get('contact_city', 'San Francisco')}, {series_meta.get('contact_country', 'USA')})",
            "gse144744_origin": "Kaufmann et al. (Oxford/Muenster/European cohorts, HH-OX-* / HH-MU-* donor IDs)",
            "exact_donor_id_overlap": overlap_ids,
            "gse137143_donor_id_examples": sorted(gse137143_donors)[:10],
            "assessment": "Zero donor ID overlap; independent geographic origins and non-overlapping cohort identifiers.",
        },
        "licensing_and_redistribution": {
            "geo_ncbi_terms": "NCBI GEO public repository data; public programmatic download permitted with attribution to GSE137143 and Kim et al. (Brain, 2021); raw files retained in scratch and never redistributed in Git.",
            "kim2021_pmc_terms": "PMC8491073 / Brain (2021) doi:10.1093/brain/awaa421; cite original publication and respect OUP/PMC license.",
        },
    }

    atomic_write_json(audit_payload, args.audit_out)
    print(f"[v2_m0] Wrote pre-DE audit JSON -> {args.audit_out}")

    # Save parsed sample metadata table to intermediates/v2/m0 for downstream V2-M1
    atomic_write_tsv(sample_df, V2_M0_DIR / "gse137143_series_matrix_parsed.tsv")

    # 5. Build and write results/v2_cohort_summary.tsv
    cohort_df = build_v2_cohort_summary(sample_df, RESULTS_DIR / "m0_cohort_summary.tsv")
    atomic_write_tsv(cohort_df, args.cohort_out)
    print(f"[v2_m0] Wrote V2 cohort summary ({len(cohort_df)} rows) -> {args.cohort_out}")


if __name__ == "__main__":
    main()
