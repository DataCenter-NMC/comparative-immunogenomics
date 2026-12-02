"""Shared path configuration, TSV I/O, SHA-256, and chunked h5py CSR utilities."""

from __future__ import annotations

import hashlib
import os
import re
from pathlib import Path
from typing import Iterator, Tuple

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

_DEFAULT_REPO = Path(__file__).resolve().parents[2]
_DARTMOUTH_SCRATCH = Path("/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics")
_DEFAULT_SCRATCH = _DARTMOUTH_SCRATCH if _DARTMOUTH_SCRATCH.exists() else (_DEFAULT_REPO / "work")

REPO_ROOT = Path(os.environ.get("REPO_ROOT", str(_DEFAULT_REPO)))
SCRATCH_ROOT = Path(os.environ.get("SCRATCH_ROOT", str(_DEFAULT_SCRATCH)))
DATA_DIR = SCRATCH_ROOT / "data"
INTERMEDIATES_DIR = SCRATCH_ROOT / "intermediates"
RESULTS_DIR = REPO_ROOT / "results"


def atomic_write_tsv(df: pd.DataFrame, path: Path | str) -> None:
    """Write a DataFrame as UTF-8 TSV with 'NA' for missing values atomically."""
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_suffix(out_path.suffix + f".tmp.{os.getpid()}")
    df.to_csv(tmp_path, sep="\t", index=False, na_rep="NA", encoding="utf-8")
    os.replace(tmp_path, out_path)


def sha256_file(path: Path | str, chunk_size: int = 8 * 1024 * 1024) -> str:
    """Compute hex SHA-256 checksum streaming in fixed chunks."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            buf = fh.read(chunk_size)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


def _decode_bytes(arr: np.ndarray) -> np.ndarray:
    """Convert byte strings / object arrays from HDF5 to clean Python strings."""
    if arr.dtype.kind == "S":
        return np.char.decode(arr, "utf-8", errors="replace")
    if arr.dtype.kind == "O":
        return np.array(
            [
                x.decode("utf-8", errors="replace") if isinstance(x, (bytes, bytearray)) else str(x)
                for x in arr
            ],
            dtype=object,
        )
    return arr


def read_h5_column(group: h5py.Group, key: str) -> pd.Series | np.ndarray:
    """Read an AnnData HDF5 dataframe column (dataset or categorical group)."""
    obj = group[key]
    if isinstance(obj, h5py.Group):
        # Categorical or nullable encoding in AnnData
        if "categories" in obj and "codes" in obj:
            cats = _decode_bytes(obj["categories"][:])
            codes = obj["codes"][:]
            return pd.Categorical.from_codes(codes, categories=cats)
        if "values" in obj and "mask" in obj:
            vals = _decode_bytes(obj["values"][:])
            mask = obj["mask"][:].astype(bool)
            s = pd.Series(vals)
            s[mask] = pd.NA
            return s
        raise ValueError(f"Unsupported HDF5 group encoding for column {key}: {list(obj.keys())}")
    arr = obj[:]
    arr = _decode_bytes(arr)
    return arr


def read_h5_dataframe(group: h5py.Group) -> pd.DataFrame:
    """Read an AnnData /obs, /var, or /raw/var HDF5 group into a DataFrame."""
    attrs = dict(group.attrs)
    index_col = attrs.get("_index", "_index")
    if isinstance(index_col, bytes):
        index_col = index_col.decode("utf-8")

    # Handle legacy AnnData structured array dataset if encountered
    if isinstance(group, h5py.Dataset):
        df = pd.DataFrame(group[:])
        for col in df.columns:
            if df[col].dtype.kind in ("S", "O"):
                df[col] = _decode_bytes(df[col].to_numpy())
        if "index" in df.columns:
            df = df.set_index("index")
        return df

    cols = {}
    col_order = attrs.get("column-order", None)
    if col_order is not None:
        ordered_keys = [
            c.decode("utf-8") if isinstance(c, bytes) else str(c) for c in col_order
        ]
    else:
        ordered_keys = [k for k in group.keys() if k != index_col and k != "__categories"]

    # Check legacy __categories encoding (AnnData <0.8)
    legacy_cats = group["__categories"] if "__categories" in group else None

    index_vals = None
    if index_col in group:
        index_vals = read_h5_column(group, index_col)
    elif "index" in group:
        index_vals = read_h5_column(group, "index")

    for k in ordered_keys:
        if k not in group or k == "__categories":
            continue
        obj = group[k]
        if legacy_cats is not None and k in legacy_cats and isinstance(obj, h5py.Dataset):
            cats = _decode_bytes(legacy_cats[k][:])
            codes = obj[:]
            cols[k] = pd.Categorical.from_codes(codes, categories=cats)
        else:
            cols[k] = read_h5_column(group, k)

    df = pd.DataFrame(cols)
    if index_vals is not None:
        df.index = pd.Index(np.asarray(index_vals).astype(str), name=str(index_col))
    return df


def get_h5_matrix_shape(x_obj: h5py.Group | h5py.Dataset) -> Tuple[int, int, str]:
    """Return (n_rows, n_cols, encoding_type) for an AnnData X group/dataset."""
    if isinstance(x_obj, h5py.Dataset):
        return int(x_obj.shape[0]), int(x_obj.shape[1]), "dense"
    attrs = dict(x_obj.attrs)
    enc = attrs.get("encoding-type", "csr_matrix")
    if isinstance(enc, bytes):
        enc = enc.decode("utf-8")
    shape = attrs.get("shape", None)
    if shape is not None:
        return int(shape[0]), int(shape[1]), enc
    n_rows = int(x_obj["indptr"].shape[0]) - 1
    n_cols = int(x_obj["indices"].max()) + 1 if x_obj["indices"].shape[0] > 0 else 0
    return n_rows, n_cols, enc


def iter_csr_chunks(
    x_group: h5py.Group,
    n_obs: int,
    n_vars: int,
    chunk_size: int = 10000,
) -> Iterator[Tuple[int, int, sparse.csr_matrix]]:
    """Yield (row_start, row_end, csr_matrix) slices from an HDF5 CSR matrix group."""
    indptr = x_group["indptr"][:]
    data_ds = x_group["data"]
    indices_ds = x_group["indices"]
    for start in range(0, n_obs, chunk_size):
        end = min(start + chunk_size, n_obs)
        p0 = int(indptr[start])
        p1 = int(indptr[end])
        sub_indptr = indptr[start : end + 1] - p0
        sub_data = data_ds[p0:p1]
        sub_indices = indices_ds[p0:p1]
        mat = sparse.csr_matrix(
            (sub_data, sub_indices, sub_indptr),
            shape=(end - start, n_vars),
        )
        yield start, end, mat


_INVALID_SYMBOL_RE = re.compile(r"^(?:|NA|NaN|nan|None|none|NULL|null)$")


def is_valid_hgnc_symbol(sym: object) -> bool:
    """Return True if sym is a non-empty valid gene symbol string."""
    if sym is None or (isinstance(sym, float) and np.isnan(sym)):
        return False
    s = str(sym).strip()
    if _INVALID_SYMBOL_RE.match(s):
        return False
    return True


def build_hgnc_aggregation_matrix(
    feature_symbols: pd.Series | np.ndarray,
) -> tuple[sparse.csc_matrix, list[str], np.ndarray]:
    """
    Build a binary sparse aggregation matrix M (n_features x n_unique_hgnc)
    such that X_hgnc = X_native @ M sums duplicate native features mapping to
    the same canonical HGNC symbol and drops unmapped/blank symbols.
    Returns (M_csc, unique_symbols, mapped_feature_mask).
    """
    syms = np.asarray([str(x).strip() if is_valid_hgnc_symbol(x) else "" for x in feature_symbols], dtype=object)
    mapped_mask = np.array([len(s) > 0 for s in syms], dtype=bool)
    valid_indices = np.flatnonzero(mapped_mask)
    valid_syms = syms[valid_indices]

    # Deterministic sorted order of unique HGNC symbols
    unique_symbols, inv = np.unique(valid_syms, return_inverse=True)
    n_feat = len(syms)
    n_sym = len(unique_symbols)
    ones = np.ones(len(valid_indices), dtype=np.int64)
    agg_mat = sparse.csc_matrix(
        (ones, (valid_indices, inv)),
        shape=(n_feat, n_sym),
        dtype=np.int64,
    )
    return agg_mat, unique_symbols.tolist(), mapped_mask
