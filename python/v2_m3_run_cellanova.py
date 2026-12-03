"""V2-M3 CellANOVA, Harmony, and Uncorrected Execution Pipeline.

Executes engineering feasibility benchmarks + Domain 8 hyperparameter sensitivity
(--mode feasibility), E-MTAB-10026 full-cohort Uncorrected/Harmony and Primary
Restricted Cambridge+Ncl CellANOVA (--mode covid), and GSE144744 MS2 vs HI2 and
MS1+MS2 vs HI1+HI2 CellANOVA (--mode ms).

Applies a clean runtime compatibility adapter for scanpy.external.pp.harmony_integrate
with harmonypy==2.1.0 (where Z_corr has shape (n_cells, n_pcs)).
"""

from __future__ import annotations

import argparse
import gc
import json
import resource
import sys
import time
from pathlib import Path

import anndata as ad
import cellanova as ca
import harmonypy
import numpy as np
import pandas as pd
import scanpy as sc
import scanpy.external as sce
from scipy import sparse
from scipy.sparse.linalg import svds as _orig_svds
from sklearn.decomposition import TruncatedSVD

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.cell_types import CANONICAL_ALL_PBMC, CANONICAL_MAJOR_POPULATIONS, CANONICAL_MARKERS
from python.common.v2_io import RESULTS_DIR, V2_M3_DIR, atomic_write_json, atomic_write_tsv


# Runtime compatibility adapter for scanpy.external.pp.harmony_integrate + harmonypy==2.1.0
def _compat_harmony_integrate(
    adata: ad.AnnData,
    key: str | list[str],
    *,
    basis: str = "X_pca",
    adjusted_basis: str = "X_pca_harmony",
    **kwargs,
) -> None:
    x = adata.obsm[basis].astype(np.float64)
    harmony_out = harmonypy.run_harmony(x, adata.obs, key, **kwargs)
    z = np.asarray(harmony_out.Z_corr)
    if z.shape[0] == adata.n_obs:
        adata.obsm[adjusted_basis] = z.astype(np.float32)
    elif z.shape[1] == adata.n_obs:
        adata.obsm[adjusted_basis] = z.T.astype(np.float32)
    else:
        raise ValueError(f"Unexpected harmonypy Z_corr shape {z.shape} for n_obs={adata.n_obs}")


sce.pp.harmony_integrate = _compat_harmony_integrate


def _fast_exact_svds(A, k=6, **kwargs):
    """Exact LAPACK thin SVD drop-in for scipy.sparse.linalg.svds avoiding ARPACK stalls."""
    arr = np.asarray(A, dtype=np.float32)
    m, n = arr.shape
    if min(m, n) <= 8000 or k >= min(m, n) // 4:
        u, s, vt = np.linalg.svd(arr, full_matrices=False)
        k_use = min(int(k), len(s))
        idx = np.argsort(s)[-k_use:]
        return u[:, idx].astype(np.float32), s[idx].astype(np.float32), vt[idx, :].astype(np.float32)
    return _orig_svds(arr, k=k, **kwargs)


def _fast_calc_ME(adata: ad.AnnData, integrate_key: str, k_harmony: int = 70, dim_ME: int = 70, return_harmony: bool = False) -> ad.AnnData:
    """Rank-factorized exact SVD drop-in for cellanova.model.calc_ME without dense adata_harmony."""
    rna_temp = ad.AnnData(adata[:, adata.var.highly_variable].X, dtype=np.float32)
    rna_temp.var_names = adata[:, adata.var.highly_variable].var_names
    rna_temp.obs = adata.obs.copy()
    sc.tl.pca(rna_temp, n_comps=k_harmony)
    sce.pp.harmony_integrate(rna_temp, integrate_key, max_iter_harmony=30)

    z = np.asarray(rna_temp.obsm["X_pca_harmony"], dtype=np.float32)
    pcs = np.asarray(rna_temp.varm["PCs"], dtype=np.float32)
    del rna_temp
    q_z, r_z = np.linalg.qr(z, mode="reduced")
    u_r, _, _ = np.linalg.svd(r_z @ pcs.T, full_matrices=False)
    cmat = (q_z @ u_r[:, :dim_ME]).astype(np.float32)
    del z, pcs, q_z, r_z, u_r

    dataidx = np.unique(adata.obs[integrate_key])
    key_arr = adata.obs[integrate_key].to_numpy()
    scale_mat = adata.layers["scale"]
    m_sum = np.zeros((dim_ME, adata.n_vars), dtype=np.float64)
    for x in dataidx:
        m = key_arr == x
        bloc_temp = ca.model.linear_model.LinearRegression(fit_intercept=False)
        bloc_temp.fit(cmat[m, :], scale_mat[m, :])
        m_sum += bloc_temp.coef_.T
    mmat = (m_sum / float(len(dataidx))).astype(np.float32)

    adata.obsm["Cmat"] = cmat
    adata.varm["Mmat"] = mmat.T
    adata.layers["main_effect"] = (cmat @ mmat).astype(np.float32)
    if return_harmony:
        raise NotImplementedError("return_harmony=True not used in V2-M3")
    return adata


ca.model.svds = _fast_exact_svds
ca.model.calc_ME = _fast_calc_ME


def get_max_rss_gb() -> float:
    """Return process peak RSS in GiB (Linux ru_maxrss is in KiB)."""
    ru_kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round(float(ru_kb) / (1024.0 * 1024.0), 4)


def scale_sparse_to_float32_layer(adata: ad.AnnData, max_value: float | None = None) -> np.ndarray:
    """Compute column-wise z-score directly in float32 without float64 dense intermediate."""
    x = adata.X
    n_obs, n_vars = x.shape
    if sparse.issparse(x):
        x_csc = x.tocsc()
        mean = np.asarray(x_csc.mean(axis=0)).ravel().astype(np.float64)
        sq_mean = np.asarray(x_csc.power(2).mean(axis=0)).ravel().astype(np.float64)
        var = np.maximum(0.0, (sq_mean - mean**2) * (n_obs / max(1, n_obs - 1)))
        std = np.sqrt(var).astype(np.float32)
        std[std == 0.0] = 1.0
        mean_f32 = mean.astype(np.float32)

        dense = np.empty((n_obs, n_vars), dtype=np.float32)
        chunk = 25000
        for s in range(0, n_obs, chunk):
            e = min(s + chunk, n_obs)
            block = x[s:e, :].toarray().astype(np.float32)
            block -= mean_f32
            block /= std
            if max_value is not None:
                np.clip(block, -max_value, max_value, out=block)
            dense[s:e, :] = block
    else:
        dense = np.asarray(x, dtype=np.float32).copy()
        mean_f32 = dense.mean(axis=0)
        std = dense.std(axis=0, ddof=1)
        std[std == 0.0] = 1.0
        dense -= mean_f32
        dense /= std
        if max_value is not None:
            np.clip(dense, -max_value, max_value, out=dense)
    return dense


def compute_pca_float32(mat: np.ndarray | sparse.spmatrix, n_comps: int = 50, seed: int = 20261202) -> np.ndarray:
    """Compute centered PCA coordinates (n_obs x n_comps) cleanly in float32."""
    n_comps_use = min(n_comps, mat.shape[0] - 1, mat.shape[1] - 1)
    if sparse.issparse(mat):
        tmp = ad.AnnData(X=mat.astype(np.float32))
        arr = scale_sparse_to_float32_layer(tmp, max_value=10.0)
        del tmp
    else:
        arr = np.asarray(mat, dtype=np.float32)
    arr_centered = arr - arr.mean(axis=0, keepdims=True)
    svd = TruncatedSVD(n_components=n_comps_use, random_state=seed)
    out = svd.fit_transform(arr_centered).astype(np.float32)
    del arr, arr_centered
    return out


def run_harmony_on_pca(
    pca_mat: np.ndarray,
    obs_df: pd.DataFrame,
    vars_use: list[str],
    seed: int = 20261202,
    max_iter_harmony: int = 30,
) -> np.ndarray:
    """Run harmonypy directly on the identical Uncorrected PCA embedding."""
    res = harmonypy.run_harmony(
        pca_mat.astype(np.float64),
        obs_df.reset_index(drop=True),
        vars_use,
        max_iter_harmony=max_iter_harmony,
        random_state=seed,
        verbose=False,
    )
    z = np.asarray(res.Z_corr)
    if z.shape[0] == pca_mat.shape[0]:
        return z.astype(np.float32)
    if z.shape[1] == pca_mat.shape[0]:
        return z.T.astype(np.float32)
    raise ValueError(f"Unexpected harmonypy Z_corr shape {z.shape} for n_obs={pca_mat.shape[0]}")


def stratified_eval_indices(obs_df: pd.DataFrame, n_max: int = 30000, seed: int = 20261202) -> np.ndarray:
    """Deterministic stratified cell indices across (donor_id, canonical_cell_type)."""
    n_total = len(obs_df)
    if n_total <= n_max:
        return np.arange(n_total, dtype=np.int64)
    rng = np.random.default_rng(seed)
    grouped = obs_df.groupby(["donor_id", "canonical_cell_type"], sort=True, observed=True).indices
    keys = sorted(grouped.keys())
    sizes = np.array([len(grouped[k]) for k in keys], dtype=np.int64)
    n_strata = len(keys)
    base = np.ones(n_strata, dtype=np.int64)
    remaining = max(0, n_max - n_strata)
    weights = np.maximum(0, sizes - 1).astype(np.float64)
    if weights.sum() > 0 and remaining > 0:
        exact = remaining * (weights / weights.sum())
        add = np.minimum(np.floor(exact).astype(np.int64), sizes - base)
        alloc = base + add
        leftover = n_max - int(alloc.sum())
        if leftover > 0:
            order = np.argsort(-(exact - add), kind="mergesort")
            for idx in order:
                if leftover <= 0:
                    break
                if alloc[idx] < sizes[idx]:
                    alloc[idx] += 1
                    leftover -= 1
    else:
        alloc = np.minimum(sizes, np.maximum(1, np.floor(n_max * sizes / float(n_total)).astype(np.int64)))

    chosen: list[np.ndarray] = []
    for k, take_n in zip(keys, alloc):
        arr = np.sort(np.asarray(grouped[k], dtype=np.int64))
        if take_n >= len(arr):
            chosen.append(arr)
        elif take_n > 0:
            chosen.append(np.sort(rng.choice(arr, size=int(take_n), replace=False)))
    return np.sort(np.concatenate(chosen))


def compute_donor_celltype_means(
    expr_mat: np.ndarray | sparse.spmatrix,
    obs_df: pd.DataFrame,
    gene_names: list[str],
    min_cells: int = 30,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Aggregate continuous single-cell expression strictly to donor level (Whole_PBMC + 6 major pops).

    Never treats technical lanes or single cells as independent donor replicates.
    """
    donors = obs_df["donor_id"].astype(str).to_numpy()
    cts = obs_df["canonical_cell_type"].astype(str).to_numpy()

    groups_meta: list[dict] = []
    mean_rows: list[np.ndarray] = []

    # 1. Whole PBMC across all qualifying cells per donor
    unique_donors = sorted(np.unique(donors))
    for d in unique_donors:
        mask = donors == d
        n_c = int(mask.sum())
        if n_c >= min_cells:
            sub = expr_mat[mask, :]
            m = np.asarray(sub.mean(axis=0)).ravel().astype(np.float32)
            mean_rows.append(m)
            groups_meta.append({"col_id": f"{d}__Whole_PBMC", "donor_id": d, "cell_type": "Whole_PBMC", "n_cells": n_c})

    # 2. 6 major canonical immune lineages
    for ct in CANONICAL_MAJOR_POPULATIONS:
        ct_mask = cts == ct
        if not np.any(ct_mask):
            continue
        for d in unique_donors:
            mask = ct_mask & (donors == d)
            n_c = int(mask.sum())
            if n_c >= min_cells:
                sub = expr_mat[mask, :]
                m = np.asarray(sub.mean(axis=0)).ravel().astype(np.float32)
                mean_rows.append(m)
                groups_meta.append({"col_id": f"{d}__{ct}", "donor_id": d, "cell_type": ct, "n_cells": n_c})

    meta_df = pd.DataFrame(groups_meta)
    mat_df = pd.DataFrame(np.vstack(mean_rows), columns=gene_names, index=meta_df["col_id"])
    return meta_df, mat_df


def safe_calc_BE(
    adata: ad.AnnData,
    integrate_key: str,
    control_dict: dict[str, list[str]],
    var_cutoff: float = 0.9,
) -> ad.AnnData:
    """Call cellanova.model.calc_BE with k_select guard if top singular value >= var_cutoff."""
    try:
        return ca.model.calc_BE(adata, integrate_key=integrate_key, control_dict=control_dict, var_cutoff=var_cutoff)
    except ValueError as err:
        if "k must be" in str(err) or "k=0" in str(err):
            return ca.model.calc_BE(adata, integrate_key=integrate_key, control_dict=control_dict, k_select=1)
        raise


def safe_calc_TE(
    adata: ad.AnnData,
    integrate_key: str,
    var_cutoff: float = 0.7,
) -> ad.AnnData:
    """Call cellanova.model.calc_TE with k_select guard if top singular value >= var_cutoff."""
    try:
        return ca.model.calc_TE(adata, integrate_key=integrate_key, var_cutoff=var_cutoff)
    except ValueError as err:
        if "k must be" in str(err) or "k=0" in str(err):
            return ca.model.calc_TE(adata, integrate_key=integrate_key, k_select=1)
        raise


def run_oobnn_eval(
    mat_eval: np.ndarray,
    obs_eval: pd.DataFrame,
    var_eval: pd.DataFrame,
    batch_key: str,
    condition_key: str,
    n_neighbors: int = 15,
) -> pd.DataFrame:
    """Run cellanova.utils.calc_oobNN on the evaluation subset."""
    a = ad.AnnData(
        X=np.asarray(mat_eval, dtype=np.float32),
        obs=obs_eval.copy(),
        var=var_eval.copy(),
    )
    res = ca.utils.calc_oobNN(a, batch_key=batch_key, condition_key=condition_key, n_neighbors=n_neighbors)
    df = res.obsm["knn_prop"].copy()
    df["barcode"] = res.obs_names.astype(str)
    df["true_label"] = res.obs[condition_key].astype(str).to_numpy()
    df["batch"] = res.obs[batch_key].astype(str).to_numpy()
    return df


def save_scope_bundle(
    out_prefix: Path,
    obs_eval: pd.DataFrame,
    var_df: pd.DataFrame,
    pca_uncorr: np.ndarray,
    pca_harmony: np.ndarray,
    pca_cellanova: np.ndarray | None,
    x_lognorm_eval: np.ndarray,
    x_denoised_eval: np.ndarray | None,
    donor_meta_uncorr: pd.DataFrame,
    donor_mat_uncorr: pd.DataFrame,
    donor_meta_cellanova: pd.DataFrame | None,
    donor_mat_cellanova: pd.DataFrame | None,
    extra_arrays: dict[str, np.ndarray] | None = None,
    oobnn_group: pd.DataFrame | None = None,
    oobnn_ct: pd.DataFrame | None = None,
) -> None:
    """Save compact evaluation bundle and donor-level continuous expression tables."""
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    obs_eval.to_parquet(f"{out_prefix}_obs_eval.parquet", index=True)
    var_df.to_parquet(f"{out_prefix}_var.parquet", index=True)

    npz_dict: dict[str, np.ndarray] = {
        "pca_uncorrected": pca_uncorr.astype(np.float32),
        "pca_harmony": pca_harmony.astype(np.float32),
        "x_lognorm_eval": x_lognorm_eval.astype(np.float32),
    }
    if pca_cellanova is not None:
        npz_dict["pca_cellanova"] = pca_cellanova.astype(np.float32)
    if x_denoised_eval is not None:
        npz_dict["x_denoised_eval"] = x_denoised_eval.astype(np.float32)
    if extra_arrays:
        for k, v in extra_arrays.items():
            npz_dict[k] = np.asarray(v, dtype=np.float32)
    np.savez_compressed(f"{out_prefix}_arrays.npz", **npz_dict)

    donor_meta_uncorr.to_parquet(f"{out_prefix}_donor_meta_uncorr.parquet", index=False)
    donor_mat_uncorr.to_parquet(f"{out_prefix}_donor_mat_uncorr.parquet", index=True)
    if donor_meta_cellanova is not None and donor_mat_cellanova is not None:
        donor_meta_cellanova.to_parquet(f"{out_prefix}_donor_meta_cellanova.parquet", index=False)
        donor_mat_cellanova.to_parquet(f"{out_prefix}_donor_mat_cellanova.parquet", index=True)
    if oobnn_group is not None:
        oobnn_group.to_parquet(f"{out_prefix}_oobnn_group.parquet", index=False)
    if oobnn_ct is not None:
        oobnn_ct.to_parquet(f"{out_prefix}_oobnn_ct.parquet", index=False)


def execute_scope(
    h5ad_path: Path,
    dataset_label: str,
    run_scope: str,
    batch_key: str,
    harmony_vars: list[str],
    ctrl_group_label: str,
    run_cellanova: bool = True,
    heldout_ctrl_donors: list[str] | None = None,
    n_pcs: int = 50,
    dim_me: int = 50,
    var_be: float = 0.9,
    var_te: float = 0.7,
    eval_max_cells: int = 30000,
    seed: int = 20261202,
) -> dict:
    """Run Uncorrected, Harmony, and (optionally) CellANOVA + held-out control assessment."""
    t0 = time.monotonic()
    print(f"[v2_m3_run] Starting {dataset_label} :: {run_scope} from {h5ad_path}")
    adata = ad.read_h5ad(h5ad_path)
    n_cells = int(adata.n_obs)
    n_genes_input = int(adata.n_vars)
    hvg_mask = adata.var["highly_variable"].to_numpy(dtype=bool)
    n_hvgs = int(hvg_mask.sum())
    gene_names = adata.var_names.astype(str).tolist()

    eval_idx = stratified_eval_indices(adata.obs, n_max=eval_max_cells, seed=seed)
    obs_eval = adata.obs.iloc[eval_idx].copy()
    x_lognorm_full = adata.X  # sparse float32 log1p(CP100K)
    x_lognorm_eval = (
        x_lognorm_full[eval_idx, :].toarray().astype(np.float32)
        if sparse.issparse(x_lognorm_full)
        else np.asarray(x_lognorm_full[eval_idx, :], dtype=np.float32)
    )

    # Donor-level continuous mean expression on Uncorrected lognorm
    donor_meta_uncorr, donor_mat_uncorr = compute_donor_celltype_means(x_lognorm_full, adata.obs, gene_names, min_cells=30)

    # 1. Uncorrected PCA (50 PCs on identical 3,000 HVGs)
    pca_uncorr_full = compute_pca_float32(x_lognorm_full[:, hvg_mask], n_comps=n_pcs, seed=seed)
    pca_uncorr_eval = pca_uncorr_full[eval_idx, :]

    # 2. Harmony on identical cells, HVGs, and Uncorrected PCA
    pca_harmony_full = run_harmony_on_pca(pca_uncorr_full, adata.obs, vars_use=harmony_vars, seed=seed, max_iter_harmony=30)
    pca_harmony_eval = pca_harmony_full[eval_idx, :]

    # Pre-slice combined (eval + heldout) indices before freeing full PCA arrays
    if run_cellanova and heldout_ctrl_donors:
        ho_mask = adata.obs["donor_id"].isin(heldout_ctrl_donors).to_numpy()
        ho_idx = np.flatnonzero(ho_mask)
        comb_idx = np.unique(np.concatenate([eval_idx, ho_idx]))
        pca_uncorr_comb = pca_uncorr_full[comb_idx, :].copy()
        pca_harmony_comb = pca_harmony_full[comb_idx, :].copy()
    else:
        ho_idx = np.array([], dtype=np.int64)
        comb_idx = np.array([], dtype=np.int64)
        pca_uncorr_comb = None
        pca_harmony_comb = None

    del pca_uncorr_full, pca_harmony_full
    gc.collect()

    pca_cellanova_eval = None
    x_denoised_eval = None
    donor_meta_ca = None
    donor_mat_ca = None
    extra_arrays: dict[str, np.ndarray] = {}
    oobnn_group = None
    oobnn_ct = None
    n_ctrl_pool_donors = int(adata.obs.loc[adata.obs["group"] == ctrl_group_label, "donor_id"].nunique())
    n_batches = int(adata.obs[batch_key].nunique())

    if run_cellanova:
        ctrl_units = sorted(
            adata.obs.loc[adata.obs["group"] == ctrl_group_label, "integrate_unit"].astype(str).unique().tolist()
        )
        control_dict = {ctrl_group_label: ctrl_units}

        # Build float32 scaled layer for CellANOVA without float64 intermediate
        scale_dense = scale_sparse_to_float32_layer(adata, max_value=None)
        adata.layers["lognorm"] = adata.X
        adata.layers["scale"] = scale_dense
        adata.X = scale_dense

        # Step A: calc_ME -> calc_BE -> calc_TE -> fit_M
        adata = ca.model.calc_ME(adata, integrate_key="integrate_unit", k_harmony=n_pcs, dim_ME=dim_me)
        adata = safe_calc_BE(adata, integrate_key="integrate_unit", control_dict=control_dict, var_cutoff=var_be)
        adata = safe_calc_TE(adata, integrate_key="integrate_unit", var_cutoff=var_te)
        m_fit = ca.model.fit_M(adata, integrate_key="integrate_unit")

        denoised_full = np.asarray(adata.layers["denoised"], dtype=np.float32)
        x_denoised_eval = denoised_full[eval_idx, :].copy()
        pca_ca_full = compute_pca_float32(denoised_full[:, hvg_mask], n_comps=n_pcs, seed=seed)
        pca_cellanova_eval = pca_ca_full[eval_idx, :].copy()
        del pca_ca_full

        donor_meta_ca, donor_mat_ca = compute_donor_celltype_means(denoised_full, adata.obs, gene_names, min_cells=30)

        extra_arrays["S_BE_basis"] = np.asarray(adata.uns["S_BE_basis"], dtype=np.float32)
        extra_arrays["S_TE_basis"] = np.asarray(adata.uns["S_TE_basis"], dtype=np.float32)
        extra_arrays["M_fit_diff_max"] = np.array(
            [np.max(np.abs(m_fit - adata.varm["Mmat"].T))], dtype=np.float32
        )
        # Also compute total variance of control-pool residual matrix for Domain 5
        ctrl_res_blocks = []
        cmat = adata.obsm["Cmat"]
        for u in ctrl_units:
            um = (adata.obs["integrate_unit"].astype(str).to_numpy() == u)
            coef_u = np.linalg.lstsq(cmat[um, :], scale_dense[um, :], rcond=None)[0]
            ctrl_res_blocks.append(coef_u)
        ctrl_mean = np.mean(ctrl_res_blocks, axis=0)
        ctrl_res = np.concatenate([b - ctrl_mean for b in ctrl_res_blocks], axis=0)
        total_ctrl_var = float(np.sum(ctrl_res**2))
        be_var = float(np.sum(np.asarray(adata.uns["S_BE_basis"], dtype=np.float64) ** 2))
        extra_arrays["ctrl_be_var_explained"] = np.array(
            [be_var / total_ctrl_var if total_ctrl_var > 0 else np.nan], dtype=np.float32
        )
        del ctrl_res_blocks, ctrl_res, denoised_full
        gc.collect()

        # Run calc_oobNN on deterministic stratified eval subset (Uncorrected vs CellANOVA)
        oob_uncorr_g = run_oobnn_eval(x_lognorm_eval, obs_eval, adata.var, batch_key=batch_key, condition_key="group")
        oob_uncorr_g["method"] = "uncorrected"
        oob_ca_g = run_oobnn_eval(x_denoised_eval, obs_eval, adata.var, batch_key=batch_key, condition_key="group")
        oob_ca_g["method"] = "cellanova"
        oobnn_group = pd.concat([oob_uncorr_g, oob_ca_g], ignore_index=True)

        oob_uncorr_ct = run_oobnn_eval(x_lognorm_eval, obs_eval, adata.var, batch_key=batch_key, condition_key="canonical_cell_type")
        oob_uncorr_ct["method"] = "uncorrected"
        oob_ca_ct = run_oobnn_eval(x_denoised_eval, obs_eval, adata.var, batch_key=batch_key, condition_key="canonical_cell_type")
        oob_ca_ct["method"] = "cellanova"
        oobnn_ct = pd.concat([oob_uncorr_ct, oob_ca_ct], ignore_index=True)

        # Held-out healthy control donor assessment (Domain 4): exclude heldout_ctrl_donors from control_dict
        if heldout_ctrl_donors:
            train_units = [
                u for u in sorted(
                    adata.obs.loc[
                        (adata.obs["group"] == ctrl_group_label)
                        & (~adata.obs["donor_id"].isin(heldout_ctrl_donors)),
                        "integrate_unit",
                    ].astype(str).unique().tolist()
                )
            ]
            if len(train_units) >= 2:
                # Free prior denoised/corrected/trt_effect before re-running calc_BE + calc_TE
                for lkey in ["corrected", "trt_effect", "denoised"]:
                    if lkey in adata.layers:
                        del adata.layers[lkey]
                gc.collect()
                adata = safe_calc_BE(
                    adata,
                    integrate_key="integrate_unit",
                    control_dict={ctrl_group_label: train_units},
                    var_cutoff=var_be,
                )
                adata = safe_calc_TE(adata, integrate_key="integrate_unit", var_cutoff=var_te)
                denoised_ho = np.asarray(adata.layers["denoised"], dtype=np.float32)
                pca_ho_full = compute_pca_float32(denoised_ho[:, hvg_mask], n_comps=n_pcs, seed=seed)
                obs_ho = adata.obs.iloc[comb_idx].copy()
                obs_ho.to_parquet(V2_M3_DIR / f"{dataset_label}_{run_scope}_heldout_obs.parquet", index=True)
                np.savez_compressed(
                    V2_M3_DIR / f"{dataset_label}_{run_scope}_heldout_arrays.npz",
                    pca_cellanova_heldout=pca_ho_full[comb_idx, :].astype(np.float32),
                    x_denoised_heldout=denoised_ho[ho_idx, :].astype(np.float32),
                    x_lognorm_heldout=(
                        x_lognorm_full[ho_idx, :].toarray().astype(np.float32)
                        if sparse.issparse(x_lognorm_full)
                        else np.asarray(x_lognorm_full[ho_idx, :], dtype=np.float32)
                    ),
                    pca_uncorr_comb=pca_uncorr_comb.astype(np.float32),
                    pca_harmony_comb=pca_harmony_comb.astype(np.float32),
                )
                del denoised_ho, pca_ho_full
                gc.collect()

    out_prefix = V2_M3_DIR / f"bundle_{dataset_label}_{run_scope}"
    save_scope_bundle(
        out_prefix=out_prefix,
        obs_eval=obs_eval,
        var_df=adata.var,
        pca_uncorr=pca_uncorr_eval,
        pca_harmony=pca_harmony_eval,
        pca_cellanova=pca_cellanova_eval,
        x_lognorm_eval=x_lognorm_eval,
        x_denoised_eval=x_denoised_eval,
        donor_meta_uncorr=donor_meta_uncorr,
        donor_mat_uncorr=donor_mat_uncorr,
        donor_meta_cellanova=donor_meta_ca,
        donor_mat_cellanova=donor_mat_ca,
        extra_arrays=extra_arrays,
        oobnn_group=oobnn_group,
        oobnn_ct=oobnn_ct,
    )
    del adata
    gc.collect()

    wall = round(time.monotonic() - t0, 2)
    rss = get_max_rss_gb()
    print(f"[v2_m3_run] Completed {dataset_label} :: {run_scope} in {wall}s (peak RSS {rss:.3f} GB)")

    return {
        "dataset": dataset_label,
        "run_scope": run_scope,
        "n_cells": n_cells,
        "n_genes_input": n_genes_input,
        "n_hvgs": n_hvgs,
        "n_control_pool_donors": n_ctrl_pool_donors if run_cellanova else 0,
        "n_batches": n_batches,
        "hyperparams_json": json.dumps(
            {
                "n_pcs": n_pcs,
                "dim_ME": dim_me if run_cellanova else None,
                "var_cutoff_BE": var_be if run_cellanova else None,
                "var_cutoff_TE": var_te if run_cellanova else None,
                "harmony_vars": harmony_vars,
                "integrate_key": "integrate_unit" if run_cellanova else None,
                "heldout_ctrl_donors": heldout_ctrl_donors or [],
            }
        ),
        "status": "COMPLETED",
        "validity_assessment": (
            "VALID_RESTRICTED_CONTROL_POOL"
            if (dataset_label == "E-MTAB-10026" and run_scope == "restricted_cambridge_ncl")
            else (
                "FULL_COHORT_BASELINE_SANGER_NO_CTRL"
                if (dataset_label == "E-MTAB-10026" and run_scope == "full_cohort_uncorrected_harmony")
                else (
                    "FEASIBILITY_BENCHMARK"
                    if "feasibility" in run_scope
                    else (
                        "VALID_PRIMARY_SMALL_PER_BATCH_POOLS"
                        if run_scope == "primary_MS2_vs_HI2"
                        else "VALID_SECONDARY_WITH_MS1_TREATED_AND_CHEMISTRY_CONF"
                    )
                )
            )
        ),
        "wall_seconds": wall,
        "max_rss_gb": rss,
        "notes": (
            "Sanger excluded from CellANOVA (0 CTRL donors); Uncorrected & Harmony run on full 81 vs 23 cohort."
            if run_scope == "full_cohort_uncorrected_harmony"
            else (
                "Primary Restricted CellANOVA on Cambridge + Ncl (70 COVID vs 23 CTRL)."
                if run_scope == "restricted_cambridge_ncl"
                else (
                    "Primary treatment-naive female MS2 vs HI2; integrate_unit=donor__V_10X; 1-2 HI2/batch."
                    if run_scope == "primary_MS2_vs_HI2"
                    else (
                        "Secondary MS1+MS2 vs HI1+HI2 (MS1 previously treated, mixed sex, V2+V3)."
                        if run_scope == "secondary_MS1_MS2_vs_HI1_HI2"
                        else "Balanced ~15k subsample engineering & hyperparameter feasibility test."
                    )
                )
            )
        ),
    }


def run_hyperparam_sensitivity(h5ad_path: Path, dataset_label: str, ctrl_group_label: str, batch_key: str) -> list[dict]:
    """Domain 8: vary n_pcs / dim_ME / var_cutoff on balanced ~15k subsample (never tuning on DEGs/GSE137143)."""
    from sklearn.metrics import silhouette_score

    adata_base = ad.read_h5ad(h5ad_path)
    hvg_mask = adata_base.var["highly_variable"].to_numpy(dtype=bool)
    gene_names = adata_base.var_names.astype(str).tolist()
    x_lognorm = adata_base.X.copy()
    scale_dense = scale_sparse_to_float32_layer(adata_base, max_value=None)
    ctrl_units = sorted(
        adata_base.obs.loc[adata_base.obs["group"] == ctrl_group_label, "integrate_unit"].astype(str).unique().tolist()
    )
    control_dict = {ctrl_group_label: ctrl_units}

    # Load V1 raw-count pseudobulk logFC + IFN alpha genes for concordance check (not optimization!)
    v1_pb_file = RESULTS_DIR / ("m1_de_covid.tsv" if dataset_label == "E-MTAB-10026" else "m1_de_ms_primary.tsv")
    v1_pb = pd.read_csv(v1_pb_file, sep="\t")
    v1_map = dict(zip(v1_pb["gene_symbol"], v1_pb["logFC"]))

    panel_df = pd.read_csv(V2_M3_DIR / "v2_m3_panel_genes.tsv", sep="\t", dtype=str)
    ifn_genes = [
        g for g in panel_df.loc[panel_df["signature_name"].isin(["IFN_alpha", "IFN_gamma"]), "gene_symbol"].unique()
        if g in gene_names
    ]
    ifn_idx = [gene_names.index(g) for g in ifn_genes]

    configs = [
        ("pcs30_me30_be0.90_te0.70", 30, 30, 0.90, 0.70),
        ("pcs50_me50_be0.90_te0.70", 50, 50, 0.90, 0.70),
        ("pcs70_me70_be0.90_te0.70", 70, 70, 0.90, 0.70),
        ("pcs50_me30_be0.90_te0.70", 50, 30, 0.90, 0.70),
        ("pcs50_me50_be0.80_te0.60", 50, 50, 0.80, 0.60),
        ("pcs50_me50_be0.95_te0.80", 50, 50, 0.95, 0.80),
    ]

    # Reference V1 IFN sign (COVID > CTRL is positive; MS2 vs HI2 in V1 singscore: IFN_alpha slightly negative, IFN_gamma slightly positive or near zero)
    from scipy.stats import spearmanr

    results: list[dict] = []
    obs_df = adata_base.obs
    batch_labels = obs_df[batch_key].astype(str).to_numpy()
    ct_labels = obs_df["canonical_cell_type"].astype(str).to_numpy()
    donors = obs_df["donor_id"].astype(str).to_numpy()
    donor_group = obs_df.groupby("donor_id", observed=True)["group"].first().to_dict()

    for pid, n_pcs, dim_me, v_be, v_te in configs:
        a = ad.AnnData(X=scale_dense.copy(), obs=obs_df.copy(), var=adata_base.var.copy())
        a.layers["lognorm"] = x_lognorm
        a.layers["scale"] = a.X
        a = ca.model.calc_ME(a, integrate_key="integrate_unit", k_harmony=n_pcs, dim_ME=dim_me)
        a = safe_calc_BE(a, integrate_key="integrate_unit", control_dict=control_dict, var_cutoff=v_be)
        a = safe_calc_TE(a, integrate_key="integrate_unit", var_cutoff=v_te)
        denoised = np.asarray(a.layers["denoised"], dtype=np.float32)
        pca_ca = compute_pca_float32(denoised[:, hvg_mask], n_comps=min(50, n_pcs), seed=20261202)

        asw_batch = float(silhouette_score(pca_ca, batch_labels, sample_size=min(10000, len(pca_ca)), random_state=20261202))
        asw_ct = float(silhouette_score(pca_ca, ct_labels, sample_size=min(10000, len(pca_ca)), random_state=20261202))

        # Donor-level continuous difference (case - ctrl) across shared genes vs V1 raw PB logFC
        u_donors = sorted(np.unique(donors))
        case_label = "COVID" if dataset_label == "E-MTAB-10026" else "MS"
        d_means = np.vstack([denoised[donors == d, :].mean(axis=0) for d in u_donors])
        is_case = np.array([donor_group[d] == case_label for d in u_donors], dtype=bool)
        ca_diff = d_means[is_case, :].mean(axis=0) - d_means[~is_case, :].mean(axis=0)

        shared_idx = [i for i, g in enumerate(gene_names) if g in v1_map]
        rho = float(spearmanr(ca_diff[shared_idx], [v1_map[gene_names[i]] for i in shared_idx]).statistic)

        # IFN signature direction preservation
        ifn_donor_scores = d_means[:, ifn_idx].mean(axis=1)
        ifn_diff = float(ifn_donor_scores[is_case].mean() - ifn_donor_scores[~is_case].mean())
        if dataset_label == "E-MTAB-10026":
            ifn_preserved = "TRUE" if ifn_diff > 0 else "FALSE"
        else:
            # In MS, V1 IFN signal is weak/null; check non-distortion (|diff| small or same sign as V1 IFN_gamma/alpha)
            ifn_preserved = "TRUE" if abs(ifn_diff) < 0.25 else "FALSE"

        results.append(
            {
                "dataset": dataset_label,
                "run_scope": "feasibility_subsample",
                "param_set_id": pid,
                "n_pcs": n_pcs,
                "n_neighbors_or_me_dim": dim_me,
                "batch_asw": round(asw_batch, 6),
                "celltype_asw": round(asw_ct, 6),
                "pseudobulk_logfc_spearman": round(rho, 6),
                "ifn_sig_preserved": ifn_preserved,
                "notes": f"var_cutoff_BE={v_be}, var_cutoff_TE={v_te}, ifn_mean_diff={ifn_diff:.4f}; evaluated on 15k balanced subsample without DEG tuning.",
            }
        )
        del a, denoised, pca_ca
        gc.collect()

    return results


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", required=True, choices=["feasibility", "covid", "ms"])
    parser.add_argument("--seed", type=int, default=20261202)
    args = parser.parse_args()

    if args.mode == "feasibility":
        records = []
        records.append(
            execute_scope(
                V2_M3_DIR / "covid_feasibility.h5ad",
                dataset_label="E-MTAB-10026",
                run_scope="feasibility_subsample",
                batch_key="site",
                harmony_vars=["site"],
                ctrl_group_label="CTRL",
                run_cellanova=True,
                heldout_ctrl_donors=["CV0902", "MH8919176"],
                n_pcs=50,
                dim_me=50,
                seed=args.seed,
            )
        )
        records.append(
            execute_scope(
                V2_M3_DIR / "ms_feasibility.h5ad",
                dataset_label="GSE144744",
                run_scope="feasibility_subsample",
                batch_key="exp_name",
                harmony_vars=["exp_name", "V_10X"],
                ctrl_group_label="HI",
                run_cellanova=True,
                heldout_ctrl_donors=["HH-OX-08", "HH-OX-24"],
                n_pcs=50,
                dim_me=50,
                seed=args.seed,
            )
        )
        atomic_write_json(records, V2_M3_DIR / "run_records_feasibility.json")

        hp_rows = run_hyperparam_sensitivity(
            V2_M3_DIR / "covid_feasibility.h5ad", "E-MTAB-10026", "CTRL", "site"
        ) + run_hyperparam_sensitivity(
            V2_M3_DIR / "ms_feasibility.h5ad", "GSE144744", "HI", "exp_name"
        )
        atomic_write_tsv(pd.DataFrame(hp_rows), RESULTS_DIR / "v2_m3_cellanova_hyperparam_sensitivity.tsv")
        print(f"[v2_m3_run] Wrote hyperparam sensitivity: {len(hp_rows)} rows")

    elif args.mode == "covid":
        records = []
        records.append(
            execute_scope(
                V2_M3_DIR / "covid_full_uncorrected.h5ad",
                dataset_label="E-MTAB-10026",
                run_scope="full_cohort_uncorrected_harmony",
                batch_key="site",
                harmony_vars=["site"],
                ctrl_group_label="CTRL",
                run_cellanova=False,
                n_pcs=50,
                dim_me=50,
                seed=args.seed,
            )
        )
        records.append(
            execute_scope(
                V2_M3_DIR / "covid_restricted_cambridge_ncl.h5ad",
                dataset_label="E-MTAB-10026",
                run_scope="restricted_cambridge_ncl",
                batch_key="site",
                harmony_vars=["site"],
                ctrl_group_label="CTRL",
                run_cellanova=True,
                heldout_ctrl_donors=["CV0902", "MH8919176", "newcastle65"],
                n_pcs=50,
                dim_me=50,
                seed=args.seed,
            )
        )
        atomic_write_json(records, V2_M3_DIR / "run_records_covid.json")

    elif args.mode == "ms":
        records = []
        records.append(
            execute_scope(
                V2_M3_DIR / "ms_primary_ms2_hi2.h5ad",
                dataset_label="GSE144744",
                run_scope="primary_MS2_vs_HI2",
                batch_key="exp_name",
                harmony_vars=["exp_name", "V_10X"],
                ctrl_group_label="HI",
                run_cellanova=True,
                heldout_ctrl_donors=["HH-OX-08", "HH-OX-16"],
                n_pcs=50,
                dim_me=50,
                seed=args.seed,
            )
        )
        records.append(
            execute_scope(
                V2_M3_DIR / "ms_secondary_all.h5ad",
                dataset_label="GSE144744",
                run_scope="secondary_MS1_MS2_vs_HI1_HI2",
                batch_key="exp_name",
                harmony_vars=["exp_name", "V_10X"],
                ctrl_group_label="HI",
                run_cellanova=True,
                heldout_ctrl_donors=["HH-OX-08", "HH-OX-24", "HH-OX-36"],
                n_pcs=50,
                dim_me=50,
                seed=args.seed,
            )
        )
        atomic_write_json(records, V2_M3_DIR / "run_records_ms.json")


if __name__ == "__main__":
    main()
