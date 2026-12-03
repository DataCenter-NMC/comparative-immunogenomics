"""Shared V2 path configuration and I/O helpers importing V1 utilities from python/common/io.py."""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

from python.common.io import (
    DATA_DIR,
    INTERMEDIATES_DIR,
    REPO_ROOT,
    RESULTS_DIR,
    SCRATCH_ROOT,
    atomic_write_tsv,
    build_hgnc_aggregation_matrix,
    get_h5_matrix_shape,
    is_valid_hgnc_symbol,
    iter_csr_chunks,
    read_h5_column,
    read_h5_dataframe,
    sha256_file,
)

# V2 Intermediate Directories
V2_INTERMEDIATES_DIR = INTERMEDIATES_DIR / "v2"
V2_M0_DIR = V2_INTERMEDIATES_DIR / "m0"
V2_RESOURCES_DIR = V2_M0_DIR / "resources"
V2_M1_DIR = V2_INTERMEDIATES_DIR / "m1"
V2_M2_DIR = V2_INTERMEDIATES_DIR / "m2"
V2_M3_DIR = V2_INTERMEDIATES_DIR / "m3"
V2_M4_DIR = V2_INTERMEDIATES_DIR / "m4"
V2_M5_DIR = V2_INTERMEDIATES_DIR / "m5"
V2_M6_DIR = V2_INTERMEDIATES_DIR / "m6"

# V2 Data Directories (GSE137143)
GSE137143_DATA_DIR = DATA_DIR / "gse137143"
GSE137143_RAW_DIR = GSE137143_DATA_DIR / "raw"
GSE137143_SUPPL_DIR = GSE137143_DATA_DIR / "suppl"
GSE137143_ANNOT_DIR = GSE137143_DATA_DIR / "annot"

# V2 Output / Figure / Release / Log Directories
V2_MAIN_FIGURES_DIR = REPO_ROOT / "figures" / "v2_main"
V2_SUPP_FIGURES_DIR = REPO_ROOT / "figures" / "v2_supplementary"
V2_RELEASE_DIR = SCRATCH_ROOT / "releases" / "v2.0-collaborator-release"
V2_EXECUTION_LOG = REPO_ROOT / "logs" / "v2_execution_summary.tsv"


def atomic_write_json(obj: Any, path: Path | str) -> None:
    """Write a JSON object atomically in UTF-8 with deterministic formatting."""
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_suffix(out_path.suffix + f".tmp.{os.getpid()}")
    with open(tmp_path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=2, sort_keys=False, default=str)
        fh.write("\n")
    os.replace(tmp_path, out_path)


__all__ = [
    "REPO_ROOT",
    "SCRATCH_ROOT",
    "DATA_DIR",
    "INTERMEDIATES_DIR",
    "RESULTS_DIR",
    "V2_INTERMEDIATES_DIR",
    "V2_M0_DIR",
    "V2_RESOURCES_DIR",
    "V2_M1_DIR",
    "V2_M2_DIR",
    "V2_M3_DIR",
    "V2_M4_DIR",
    "V2_M5_DIR",
    "V2_M6_DIR",
    "GSE137143_DATA_DIR",
    "GSE137143_RAW_DIR",
    "GSE137143_SUPPL_DIR",
    "GSE137143_ANNOT_DIR",
    "V2_MAIN_FIGURES_DIR",
    "V2_SUPP_FIGURES_DIR",
    "V2_RELEASE_DIR",
    "V2_EXECUTION_LOG",
    "atomic_write_tsv",
    "atomic_write_json",
    "sha256_file",
    "read_h5_column",
    "read_h5_dataframe",
    "get_h5_matrix_shape",
    "iter_csr_chunks",
    "is_valid_hgnc_symbol",
    "build_hgnc_aggregation_matrix",
]
