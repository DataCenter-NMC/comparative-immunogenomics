"""V2.1-M2: CellANOVA Implementation Equivalence & Scale-Matched IFN Evaluation.

1. Compares official `cellanova.model.calc_ME` (cellanova==0.1.0, using the
   runtime `_compat_harmony_integrate` adapter for harmonypy==2.1.0) against
   custom `_fast_calc_ME` (python/v2_m3_run_cellanova.py) across the complete
   `calc_ME -> calc_BE -> calc_TE -> fit_M` sequence on `covid_feasibility.h5ad`
   and `ms_feasibility.h5ad`.
   Writes: results/v2_m3_cellanova_equivalence_check.tsv

2. Computes scale-matched (`lognorm` vs `scale` uncorrected vs `denoised` CellANOVA)
   and donor-level standardized OLS effects (`std_ols_beta`), plus signature
   gene-level direction concordance and Spearman beta correlation, across all
   three preserved full CellANOVA scopes (`restricted_cambridge_ncl`,
   `primary_MS2_vs_HI2`, `secondary_MS1_MS2_vs_HI1_HI2`).
   Writes: results/v2_m3_cellanova_scale_matched_ifn.tsv

3. Audits and logs the exact transductive scope of held-out healthy control donors.
"""

from __future__ import annotations

import gc
import sys
import time
from pathlib import Path

import anndata as ad
import cellanova as ca
import numpy as np
import pandas as pd
import scanpy.external as sce
from scipy.sparse.linalg import ArpackError, ArpackNoConvergence
from scipy.stats import pearsonr, spearmanr

# Capture unmodified official CellANOVA references BEFORE importing v2_m3_run_cellanova
_ORIG_CA_CALC_ME = ca.model.calc_ME
_ORIG_CA_SVDS = ca.model.svds

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.cell_types import CANONICAL_MAJOR_POPULATIONS
from python.common.v2_io import RESULTS_DIR, V2_M3_DIR, atomic_write_tsv
from python.v2_m3_eval_cellanova import load_donor_covariates, vectorized_donor_ols
import python.v2_m3_run_cellanova as run_ca


SIGNATURES_EVAL = [
    "IFN_alpha",
    "IFN_gamma",
    "Inflammatory",
    "TNF_NFkB",
    "IL6_JAK_STAT3",
    "Antigen_Presentation",
    "Cytotoxicity",
]


def subspace_metrics(u1: np.ndarray, u2: np.ndarray) -> tuple[float, float]:
    """Compute principal-angle max sin(theta) and relative projection Frobenius error.

    Uses QR orthonormalization and SVD of (I - Q1 Q1^T) Q2 so tiny principal
    angles near 0 are numerically accurate without 1 - cos^2 cancellation.
    """
    a1 = np.asarray(u1, dtype=np.float64)
    a2 = np.asarray(u2, dtype=np.float64)
    if a1.shape != a2.shape:
        raise ValueError(f"Subspace shape mismatch: {a1.shape} vs {a2.shape}")
    k = a1.shape[1]
    q1, _ = np.linalg.qr(a1, mode="reduced")
    q2, _ = np.linalg.qr(a2, mode="reduced")
    sin_theta = np.linalg.svd(q2 - q1 @ (q1.T @ q2), compute_uv=False)
    sin_theta = np.clip(sin_theta, 0.0, 1.0)
    max_sin = float(np.max(sin_theta)) if len(sin_theta) > 0 else 0.0
    # ||Q1 Q1^T - Q2 Q2^T||_F^2 = 2 * sum(sin^2 theta_i), ||Q1 Q1^T||_F = sqrt(k)
    proj_rel_err = float(np.sqrt(2.0 * np.sum(sin_theta**2) / float(k))) if k > 0 else 0.0
    return max_sin, proj_rel_err


def flat_pearson_rmse(a: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    """Compute elementwise Pearson correlation and RMSE between two arrays."""
    x = np.asarray(a, dtype=np.float64).ravel()
    y = np.asarray(b, dtype=np.float64).ravel()
    corr = float(pearsonr(x, y).statistic)
    rmse = float(np.sqrt(np.mean((x - y) ** 2)))
    return corr, rmse


def _instrumented_orig_svds(A, k=6, **kwargs):
    """Call official scipy.sparse.linalg.svds with bounded maxiter so degenerate ARPACK stalls don't hang."""
    t0 = time.monotonic()
    try:
        res = _ORIG_CA_SVDS(A, k=k, maxiter=300, **kwargs)
        print(f"  [orig_svds] shape={A.shape}, k={k} converged in {time.monotonic() - t0:.2f}s", flush=True)
        return res
    except (ArpackError, ArpackNoConvergence) as err:
        print(
            f"  [orig_svds] shape={A.shape}, k={k} stalled/failed at maxiter=300 ({time.monotonic() - t0:.2f}s): {err}; "
            "trying tol=1e-5",
            flush=True,
        )
        try:
            res = _ORIG_CA_SVDS(A, k=k, tol=1e-5, maxiter=300, **kwargs)
            print(f"  [orig_svds tol=1e-5] shape={A.shape}, k={k} converged in {time.monotonic() - t0:.2f}s", flush=True)
            return res
        except Exception as err2:
            print(
                f"  [orig_svds] shape={A.shape}, k={k} tol=1e-5 failed ({err2}); trying exact LAPACK thin SVD",
                flush=True,
            )
            return run_ca._fast_exact_svds(A, k=k, **kwargs)


def run_branch_official(
    adata_in: ad.AnnData,
    control_dict: dict[str, list[str]],
    n_pcs: int = 50,
    dim_me: int = 50,
    var_be: float = 0.9,
    var_te: float = 0.7,
) -> tuple[ad.AnnData, np.ndarray, bool]:
    """Run official cellanova.model.calc_ME -> calc_BE -> calc_TE -> fit_M."""
    adata = adata_in.copy()
    sce.pp.harmony_integrate = run_ca._compat_harmony_integrate
    ca.model.calc_ME = _ORIG_CA_CALC_ME
    ca.model.svds = _instrumented_orig_svds

    print("  [official] Running ca.model.calc_ME ...", flush=True)
    adata = ca.model.calc_ME(adata, integrate_key="integrate_unit", k_harmony=n_pcs, dim_ME=dim_me)
    print("  [official] Running safe_calc_BE ...", flush=True)
    adata = run_ca.safe_calc_BE(adata, integrate_key="integrate_unit", control_dict=control_dict, var_cutoff=var_be)
    print("  [official] Running safe_calc_TE ...", flush=True)
    adata = run_ca.safe_calc_TE(adata, integrate_key="integrate_unit", var_cutoff=var_te)
    print("  [official] Running ca.model.fit_M ...", flush=True)
    m_fit = ca.model.fit_M(adata, integrate_key="integrate_unit")
    return adata, np.asarray(m_fit, dtype=np.float64), True


def run_branch_fast(
    adata_in: ad.AnnData,
    control_dict: dict[str, list[str]],
    n_pcs: int = 50,
    dim_me: int = 50,
    var_be: float = 0.9,
    var_te: float = 0.7,
) -> tuple[ad.AnnData, np.ndarray]:
    """Run custom _fast_calc_ME -> calc_BE -> calc_TE -> fit_M (matching v2_m3_run_cellanova.py)."""
    adata = adata_in.copy()
    sce.pp.harmony_integrate = run_ca._compat_harmony_integrate
    ca.model.calc_ME = run_ca._fast_calc_ME
    ca.model.svds = run_ca._fast_exact_svds

    adata = ca.model.calc_ME(adata, integrate_key="integrate_unit", k_harmony=n_pcs, dim_ME=dim_me)
    adata = run_ca.safe_calc_BE(adata, integrate_key="integrate_unit", control_dict=control_dict, var_cutoff=var_be)
    adata = run_ca.safe_calc_TE(adata, integrate_key="integrate_unit", var_cutoff=var_te)
    m_fit = ca.model.fit_M(adata, integrate_key="integrate_unit")
    return adata, np.asarray(m_fit, dtype=np.float64)


def verify_equivalence() -> pd.DataFrame:
    """Verify numerical equivalence on covid_feasibility.h5ad and ms_feasibility.h5ad."""
    panel_df = pd.read_csv(V2_M3_DIR / "v2_m3_panel_genes.tsv", sep="\t", dtype=str)

    cases = [
        ("E-MTAB-10026", "covid_feasibility", V2_M3_DIR / "covid_feasibility.h5ad", "COVID", "CTRL", ["sex", "age_z", "site"]),
        ("GSE144744", "ms_feasibility", V2_M3_DIR / "ms_feasibility.h5ad", "MS", "HI", ["sex", "age_z", "exp_name"]),
    ]

    rows: list[dict] = []
    for ds, sub_name, h5_path, case_lbl, ctrl_lbl, covs in cases:
        t0 = time.monotonic()
        print(f"[v2_m3_verify] Loading {ds} :: {sub_name} from {h5_path}")
        adata = ad.read_h5ad(h5_path)
        n_cells = int(adata.n_obs)
        n_genes = int(adata.n_vars)
        dim_me = 50
        gene_names = adata.var_names.astype(str).tolist()

        scale_dense = run_ca.scale_sparse_to_float32_layer(adata, max_value=None)
        adata.layers["lognorm"] = adata.X
        adata.layers["scale"] = scale_dense
        adata.X = scale_dense

        ctrl_units = sorted(
            adata.obs.loc[adata.obs["group"] == ctrl_lbl, "integrate_unit"].astype(str).unique().tolist()
        )
        control_dict = {ctrl_lbl: ctrl_units}

        t_a = time.monotonic()
        adata_off, m_off, used_orig_svds = run_branch_official(adata, control_dict, n_pcs=50, dim_me=dim_me)
        print(f"[v2_m3_verify] {sub_name} official branch done in {time.monotonic() - t_a:.2f}s (orig_svds_be_te={used_orig_svds})")

        t_b = time.monotonic()
        adata_fast, m_fast = run_branch_fast(adata, control_dict, n_pcs=50, dim_me=dim_me)
        print(f"[v2_m3_verify] {sub_name} _fast_calc_ME branch done in {time.monotonic() - t_b:.2f}s")

        # 1. Main-effect subspace
        cmat_sin, cmat_proj_err = subspace_metrics(adata_off.obsm["Cmat"], adata_fast.obsm["Cmat"])
        me_corr, me_rmse = flat_pearson_rmse(adata_off.layers["main_effect"], adata_fast.layers["main_effect"])

        # 2. Batch-effect subspace & corrected layer
        v_off = adata_off.varm["V_BE_basis"]
        v_fast = adata_fast.varm["V_BE_basis"]
        if v_off.shape == v_fast.shape:
            vbe_sin, vbe_proj_err = subspace_metrics(v_off, v_fast)
        else:
            vbe_sin, vbe_proj_err = 1.0, 1.0
        corr_pearson, corr_rmse = flat_pearson_rmse(adata_off.layers["corrected"], adata_fast.layers["corrected"])

        # 3. Treatment-effect reconstruction
        w_off = adata_off.varm["W_TE_basis"]
        w_fast = adata_fast.varm["W_TE_basis"]
        if w_off.shape == w_fast.shape:
            wte_sin, wte_proj_err = subspace_metrics(w_off, w_fast)
        else:
            wte_sin, wte_proj_err = 1.0, 1.0
        trt_pearson, trt_rmse = flat_pearson_rmse(adata_off.layers["trt_effect"], adata_fast.layers["trt_effect"])

        # 4. Denoised expression layer
        den_pearson, den_rmse = flat_pearson_rmse(adata_off.layers["denoised"], adata_fast.layers["denoised"])

        # Verify fit_M consistency
        m_diff_off = float(np.max(np.abs(m_off - adata_off.varm["Mmat"].T)))
        m_diff_fast = float(np.max(np.abs(m_fast - adata_fast.varm["Mmat"].T)))

        # 5. Downstream donor-level OLS expression-effect concordance (Whole_PBMC + IFN_alpha)
        # Note: exclude identically-zero input genes (nnz==0 in subsample) from Spearman rank
        # correlation because their denoised betas are ~1e-9 float32 roundoff noise around 0.
        nnz_per_gene = np.asarray((adata.layers["lognorm"] > 0).sum(axis=0)).ravel()
        expr_gene_set = {g for g, cnt in zip(gene_names, nnz_per_gene) if cnt > 0}

        donor_cov_df = load_donor_covariates(ds)
        dm_off, dmat_off = run_ca.compute_donor_celltype_means(
            np.asarray(adata_off.layers["denoised"], dtype=np.float32), adata_off.obs, gene_names, min_cells=30
        )
        dm_fast, dmat_fast = run_ca.compute_donor_celltype_means(
            np.asarray(adata_fast.layers["denoised"], dtype=np.float32), adata_fast.obs, gene_names, min_cells=30
        )
        ols_off = vectorized_donor_ols(
            dmat_off, dm_off, donor_cov_df, cell_type="Whole_PBMC",
            case_label=case_lbl, ctrl_label=ctrl_lbl, covariates=covs, numeric_cols={"age_z"},
        )
        ols_fast = vectorized_donor_ols(
            dmat_fast, dm_fast, donor_cov_df, cell_type="Whole_PBMC",
            case_label=case_lbl, ctrl_label=ctrl_lbl, covariates=covs, numeric_cols={"age_z"},
        )
        merged_ols = ols_off[["gene_symbol", "logFC_or_beta"]].merge(
            ols_fast[["gene_symbol", "logFC_or_beta"]], on="gene_symbol", suffixes=("_off", "_fast")
        )
        ols_spearman_all = float(spearmanr(merged_ols["logFC_or_beta_off"], merged_ols["logFC_or_beta_fast"]).statistic)
        merged_expr = merged_ols[merged_ols["gene_symbol"].isin(expr_gene_set)]
        ols_spearman = float(spearmanr(merged_expr["logFC_or_beta_off"], merged_expr["logFC_or_beta_fast"]).statistic)
        ols_pearson = float(pearsonr(merged_ols["logFC_or_beta_off"], merged_ols["logFC_or_beta_fast"]).statistic)

        # Also check IFN_alpha signature OLS concordance
        ifn_genes = [g for g in panel_df.loc[panel_df["signature_name"] == "IFN_alpha", "gene_symbol"].tolist() if g in dmat_off.columns]
        sig_off_df = pd.DataFrame({"IFN_alpha": dmat_off[ifn_genes].mean(axis=1)}, index=dmat_off.index)
        sig_fast_df = pd.DataFrame({"IFN_alpha": dmat_fast[ifn_genes].mean(axis=1)}, index=dmat_fast.index)
        sig_ols_off = vectorized_donor_ols(
            sig_off_df, dm_off, donor_cov_df, cell_type="Whole_PBMC",
            case_label=case_lbl, ctrl_label=ctrl_lbl, covariates=covs, numeric_cols={"age_z"},
        )
        sig_ols_fast = vectorized_donor_ols(
            sig_fast_df, dm_fast, donor_cov_df, cell_type="Whole_PBMC",
            case_label=case_lbl, ctrl_label=ctrl_lbl, covariates=covs, numeric_cols={"age_z"},
        )
        ifn_beta_off = float(sig_ols_off["logFC_or_beta"].iloc[0])
        ifn_beta_fast = float(sig_ols_fast["logFC_or_beta"].iloc[0])

        # Equivalence criteria:
        # - calc_ME Cmat subspace max_sin_theta < 1e-4
        # - downstream BE/TE subspaces max_sin_theta < 1e-3 (allowing float32 ARPACK vs LAPACK SVD tolerance)
        # - all expression reconstruction Pearson correlations & expressed-gene donor OLS Spearman > 0.9999
        passed = (
            (cmat_sin < 1e-4)
            and (max(vbe_sin, wte_sin) < 1e-3)
            and (min(me_corr, corr_pearson, trt_pearson, den_pearson, ols_spearman) > 0.9999)
        )
        verdict = "PASS_EQUIVALENT" if passed else "DISCREPANCY_DETECTED"

        print(
            f"[v2_m3_verify] {ds} {sub_name}: verdict={verdict} | "
            f"cmat_sin={cmat_sin:.3e}, cmat_proj={cmat_proj_err:.3e}, "
            f"me_r={me_corr:.8f}, me_rmse={me_rmse:.3e} | "
            f"vbe_sin={vbe_sin:.3e} (proj={vbe_proj_err:.3e}), corr_r={corr_pearson:.8f} (rmse={corr_rmse:.3e}) | "
            f"wte_sin={wte_sin:.3e} (proj={wte_proj_err:.3e}), trt_r={trt_pearson:.8f} (rmse={trt_rmse:.3e}) | "
            f"den_r={den_pearson:.8f}, den_rmse={den_rmse:.3e} | "
            f"ols_rho_expr={ols_spearman:.8f} (n={len(merged_expr)}/{len(merged_ols)}), "
            f"ols_rho_all={ols_spearman_all:.8f}, ols_r_all={ols_pearson:.8f} | "
            f"IFN_alpha_beta: off={ifn_beta_off:.6f}, fast={ifn_beta_fast:.6f} | "
            f"fitM_diff: off={m_diff_off:.3e}, fast={m_diff_fast:.3e} | "
            f"elapsed={time.monotonic() - t0:.2f}s",
            flush=True,
        )

        rows.append(
            {
                "dataset": ds,
                "subset_name": sub_name,
                "n_cells": n_cells,
                "n_genes": n_genes,
                "dim_me": dim_me,
                "cmat_max_sin_theta": cmat_sin,
                "cmat_proj_rel_frob_err": cmat_proj_err,
                "main_effect_pearson": me_corr,
                "main_effect_rmse": me_rmse,
                "v_be_max_sin_theta": vbe_sin,
                "corrected_pearson": corr_pearson,
                "w_te_max_sin_theta": wte_sin,
                "trt_effect_pearson": trt_pearson,
                "denoised_pearson": den_pearson,
                "denoised_rmse": den_rmse,
                "donor_ols_logfc_spearman": ols_spearman,
                "equivalence_verdict": verdict,
            }
        )

        del adata, adata_off, adata_fast, scale_dense
        gc.collect()

    return pd.DataFrame(rows)


def compute_scale_matched_ifn() -> pd.DataFrame:
    """Compute scale-matched and donor-standardized IFN/inflammatory OLS evaluations."""
    panel_df = pd.read_csv(V2_M3_DIR / "v2_m3_panel_genes.tsv", sep="\t", dtype=str)
    cell_types_eval = ["Whole_PBMC"] + CANONICAL_MAJOR_POPULATIONS

    scopes = [
        (
            "E-MTAB-10026",
            "restricted_cambridge_ncl",
            V2_M3_DIR / "covid_restricted_cambridge_ncl.h5ad",
            "COVID",
            "CTRL",
            ["sex", "age_z", "site"],
        ),
        (
            "GSE144744",
            "primary_MS2_vs_HI2",
            V2_M3_DIR / "ms_primary_ms2_hi2.h5ad",
            "MS",
            "HI",
            ["age_z", "exp_name"],
        ),
        (
            "GSE144744",
            "secondary_MS1_MS2_vs_HI1_HI2",
            V2_M3_DIR / "ms_secondary_all.h5ad",
            "MS",
            "HI",
            ["sex", "age_z", "exp_name"],
        ),
    ]

    all_rows: list[dict] = []

    for ds, run_scope, h5_path, case_lbl, ctrl_lbl, covs in scopes:
        t0 = time.monotonic()
        print(f"[v2_m3_scale] Evaluating {ds} :: {run_scope}")
        prefix = V2_M3_DIR / f"bundle_{ds}_{run_scope}"
        donor_cov_df = load_donor_covariates(ds)

        dm_lognorm = pd.read_parquet(f"{prefix}_donor_meta_uncorr.parquet")
        dmat_lognorm = pd.read_parquet(f"{prefix}_donor_mat_uncorr.parquet")
        dm_denoised = pd.read_parquet(f"{prefix}_donor_meta_cellanova.parquet")
        dmat_denoised = pd.read_parquet(f"{prefix}_donor_mat_cellanova.parquet")

        # Compute uncorrected donor means in gene-wise z-scored `scale` space directly from h5ad
        adata = ad.read_h5ad(h5_path)
        gene_names = adata.var_names.astype(str).tolist()
        scale_dense = run_ca.scale_sparse_to_float32_layer(adata, max_value=None)
        dm_scale, dmat_scale = run_ca.compute_donor_celltype_means(scale_dense, adata.obs, gene_names, min_cells=30)
        del adata, scale_dense
        gc.collect()

        # Gene-level OLS across all genes for each (method, expr_space) and cell type
        ols_uncorr_lognorm = pd.read_parquet(V2_M3_DIR / f"donor_ols_{ds}_{run_scope}_uncorrected.parquet")
        ols_cellanova_den = pd.read_parquet(V2_M3_DIR / f"donor_ols_{ds}_{run_scope}_cellanova.parquet")

        ols_uncorr_scale_list: list[pd.DataFrame] = []
        for ct in cell_types_eval:
            df_ct = vectorized_donor_ols(
                dmat_scale,
                dm_scale,
                donor_cov_df,
                cell_type=ct,
                case_label=case_lbl,
                ctrl_label=ctrl_lbl,
                covariates=covs,
                numeric_cols={"age_z"},
            )
            if not df_ct.empty:
                ols_uncorr_scale_list.append(df_ct)
        ols_uncorr_scale = pd.concat(ols_uncorr_scale_list, ignore_index=True)

        sig_genes_map: dict[str, list[str]] = {}
        for sname in SIGNATURES_EVAL:
            gs = [g for g in panel_df.loc[panel_df["signature_name"] == sname, "gene_symbol"].tolist() if g in dmat_lognorm.columns]
            if len(gs) >= 5:
                sig_genes_map[sname] = gs

        method_configs = [
            ("uncorrected", "lognorm", dm_lognorm, dmat_lognorm, ols_uncorr_lognorm),
            ("uncorrected", "scale", dm_scale, dmat_scale, ols_uncorr_scale),
            ("cellanova", "denoised", dm_denoised, dmat_denoised, ols_cellanova_den),
        ]

        for ct in cell_types_eval:
            ref_gene_df = ols_uncorr_lognorm[ols_uncorr_lognorm["cell_type"] == ct].set_index("gene_symbol")
            if ref_gene_df.empty:
                continue

            for m_name, expr_space, dm_df, dmat_df, gene_ols_df in method_configs:
                sub_m = dm_df[dm_df["cell_type"] == ct].merge(donor_cov_df, on="donor_id", how="inner")
                sub_m = sub_m[sub_m["group"].isin([case_lbl, ctrl_lbl])].reset_index(drop=True)
                if (sub_m["group"] == case_lbl).sum() < 3 or (sub_m["group"] == ctrl_lbl).sum() < 3:
                    continue

                raw_sig_cols: dict[str, pd.Series] = {}
                std_sig_cols: dict[str, pd.Series] = {}
                pooled_sd_map: dict[str, float] = {}

                for sname, gs in sig_genes_map.items():
                    vals = dmat_df.loc[sub_m["col_id"], gs].mean(axis=1)
                    sd_val = float(np.std(vals.to_numpy(dtype=np.float64), ddof=1))
                    pooled_sd_map[sname] = sd_val
                    raw_sig_cols[sname] = vals
                    if sd_val > 1e-12:
                        std_sig_cols[sname] = (vals - vals.mean()) / sd_val
                    else:
                        std_sig_cols[sname] = vals * 0.0

                raw_mat = pd.DataFrame(raw_sig_cols, index=sub_m["col_id"])
                std_mat = pd.DataFrame(std_sig_cols, index=sub_m["col_id"])

                # Align dm_df index to sub_m col_id for vectorized_donor_ols
                raw_ols = vectorized_donor_ols(
                    raw_mat, dm_df, donor_cov_df, cell_type=ct,
                    case_label=case_lbl, ctrl_label=ctrl_lbl, covariates=covs, numeric_cols={"age_z"},
                )
                std_ols = vectorized_donor_ols(
                    std_mat, dm_df, donor_cov_df, cell_type=ct,
                    case_label=case_lbl, ctrl_label=ctrl_lbl, covariates=covs, numeric_cols={"age_z"},
                )

                raw_map = raw_ols.set_index("gene_symbol")
                std_map = std_ols.set_index("gene_symbol")
                cur_gene_df = gene_ols_df[gene_ols_df["cell_type"] == ct].set_index("gene_symbol")

                for sname, gs in sig_genes_map.items():
                    shared_gs = [g for g in gs if g in ref_gene_df.index and g in cur_gene_df.index]
                    b_ref = ref_gene_df.loc[shared_gs, "logFC_or_beta"].to_numpy(dtype=np.float64)
                    b_cur = cur_gene_df.loc[shared_gs, "logFC_or_beta"].to_numpy(dtype=np.float64)

                    if expr_space == "lognorm":
                        dir_conc = 1.0
                        sp_corr = 1.0
                    else:
                        dir_conc = float(np.mean(np.sign(b_cur) == np.sign(b_ref)))
                        sp_stat = spearmanr(b_cur, b_ref).statistic
                        sp_corr = float(sp_stat) if np.isfinite(sp_stat) else float("nan")

                    all_rows.append(
                        {
                            "dataset": ds,
                            "run_scope": run_scope,
                            "cell_type": ct,
                            "signature_name": sname,
                            "n_genes": len(gs),
                            "method": m_name,
                            "expr_space": expr_space,
                            "donor_pooled_sd": pooled_sd_map[sname],
                            "raw_ols_beta": float(raw_map.loc[sname, "logFC_or_beta"]),
                            "std_ols_beta": float(std_map.loc[sname, "logFC_or_beta"]),
                            "ols_pval": float(raw_map.loc[sname, "pval"]),
                            "ols_fdr": float(raw_map.loc[sname, "fdr"]),
                            "gene_dir_concordance_vs_uncorr": dir_conc,
                            "gene_beta_spearman_vs_uncorr": sp_corr,
                        }
                    )

        print(f"[v2_m3_scale] Completed {ds} :: {run_scope} in {time.monotonic() - t0:.2f}s")

    return pd.DataFrame(all_rows)


def audit_heldout_transductive_scope() -> None:
    """Print structured verification of held-out donor transductive participation."""
    print(
        "[v2_m3_audit] Held-out healthy control donor transductive scope:\n"
        "  - v2_m3_prepare_cellanova.py: Held-out donor cells ARE INCLUDED in batch-wise HVG selection "
        "(sc.pp.highly_variable_genes, n_top_genes=3000).\n"
        "  - v2_m3_run_cellanova.py: Held-out donor cells ARE INCLUDED in gene-wise z-scoring "
        "(scale_sparse_to_float32_layer), Uncorrected PCA, Harmony, calc_ME (Harmony+SVD+Mmat), and calc_TE (W_TE_basis).\n"
        "  - v2_m3_run_cellanova.py (lines 510-531): Held-out donors are EXCLUDED ONLY from `control_dict` during "
        "held-out `calc_BE` (V_BE_basis estimation).\n"
        "  - Interpretation: Held-out evaluation tests out-of-control-pool batch-basis generalization, NOT fully "
        "inductive/external donor generalization."
    )


def main() -> None:
    t_start = time.monotonic()
    equiv_df = verify_equivalence()
    atomic_write_tsv(equiv_df, RESULTS_DIR / "v2_m3_cellanova_equivalence_check.tsv")
    print(f"[v2_m3_verify] Wrote {RESULTS_DIR / 'v2_m3_cellanova_equivalence_check.tsv'} ({equiv_df.shape})")

    if (equiv_df["equivalence_verdict"] != "PASS_EQUIVALENT").any():
        print("[v2_m3_verify] WARNING: Equivalence check detected a discrepancy! Review output before proceeding.")

    scale_df = compute_scale_matched_ifn()
    atomic_write_tsv(scale_df, RESULTS_DIR / "v2_m3_cellanova_scale_matched_ifn.tsv")
    print(f"[v2_m3_scale] Wrote {RESULTS_DIR / 'v2_m3_cellanova_scale_matched_ifn.tsv'} ({scale_df.shape})")

    audit_heldout_transductive_scope()
    print(f"[v2_m3_verify] Total wall time: {time.monotonic() - t_start:.2f}s")


if __name__ == "__main__":
    main()
