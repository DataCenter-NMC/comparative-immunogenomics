"""V2-M3 CellANOVA Comprehensive Evaluation (Domains 1-7 & 9) and UMAP Export.

Reads compact evaluation bundles and donor-level continuous expression tables
from $SCRATCH_ROOT/intermediates/v2/m3/ and writes:
  - results/v2_m3_cellanova_feasibility_and_runs.tsv
  - results/v2_m3_cellanova_eval_batch_identity.tsv
  - results/v2_m3_cellanova_eval_heldout_controls.tsv
  - results/v2_m3_cellanova_eval_expression_signatures.tsv
Plus exports donor-level continuous OLS tables for Domain 10 (GSE137143
corroboration in R) and UMAP coordinates for Figure 6.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import umap
from scipy.stats import spearmanr, t as student_t
from sklearn.metrics import roc_auc_score, silhouette_samples, silhouette_score
from sklearn.model_selection import StratifiedKFold
from sklearn.neighbors import KNeighborsClassifier, NearestNeighbors

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from python.common.cell_types import CANONICAL_MAJOR_POPULATIONS, CANONICAL_MARKERS
from python.common.v2_io import INTERMEDIATES_DIR, RESULTS_DIR, V2_M3_DIR, atomic_write_tsv


def compute_lisi_vec(embedding: np.ndarray, labels: np.ndarray, k: int = 30) -> np.ndarray:
    """Compute exact Simpson inverse diversity (LISI-style) over k nearest neighbors."""
    n = len(labels)
    k_use = min(k, max(2, n - 1))
    nn = NearestNeighbors(n_neighbors=k_use + 1, algorithm="auto").fit(embedding)
    idx = nn.kneighbors(embedding, return_distance=False)[:, 1:]
    _, inv = np.unique(labels, return_inverse=True)
    n_cats = int(inv.max()) + 1
    out = np.empty(n, dtype=np.float64)
    for i in range(n):
        counts = np.bincount(inv[idx[i]], minlength=n_cats).astype(np.float64)
        probs = counts / float(k_use)
        denom = float(np.sum(probs * probs))
        out[i] = 1.0 / denom if denom > 0 else 1.0
    return out


def compute_lisi_query(ref_emb: np.ndarray, ref_labels: np.ndarray, query_emb: np.ndarray, k: int = 30) -> np.ndarray:
    """Compute LISI for query points relative to reference neighborhood."""
    k_use = min(k, max(2, len(ref_labels) - 1))
    nn = NearestNeighbors(n_neighbors=k_use, algorithm="auto").fit(ref_emb)
    idx = nn.kneighbors(query_emb, return_distance=False)
    _, inv = np.unique(ref_labels, return_inverse=True)
    n_cats = int(inv.max()) + 1
    out = np.empty(len(query_emb), dtype=np.float64)
    for i in range(len(query_emb)):
        counts = np.bincount(inv[idx[i]], minlength=n_cats).astype(np.float64)
        probs = counts / float(k_use)
        denom = float(np.sum(probs * probs))
        out[i] = 1.0 / denom if denom > 0 else 1.0
    return out


def safe_silhouette(emb: np.ndarray, labels: np.ndarray, max_n: int = 15000, seed: int = 20261202) -> float:
    """Compute silhouette_score if >=2 distinct labels with >=2 cells each."""
    u, counts = np.unique(labels, return_counts=True)
    if len(u) < 2 or np.any(counts < 2):
        return float("nan")
    sample_sz = min(max_n, len(labels)) if len(labels) > max_n else None
    return float(silhouette_score(emb, labels, sample_size=sample_sz, random_state=seed))


def knn_cv_accuracy(emb: np.ndarray, labels: np.ndarray, k: int = 15, seed: int = 20261202) -> float:
    """5-fold stratified kNN classification accuracy for cell-type identity preservation."""
    u, counts = np.unique(labels, return_counts=True)
    if len(u) < 2 or int(counts.min()) < 5:
        return float("nan")
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
    accs: list[float] = []
    for tr, te in skf.split(emb, labels):
        clf = KNeighborsClassifier(n_neighbors=min(k, len(tr) - 1))
        clf.fit(emb[tr], labels[tr])
        preds = clf.predict(emb[te])
        accs.append(float(np.mean(preds == labels[te])))
    return float(np.mean(accs))


def pca_oob_knn_accuracy(emb: np.ndarray, batch_labels: np.ndarray, ct_labels: np.ndarray, k: int = 15) -> float:
    """Leave-one-batch-out kNN cell-type accuracy directly on PCA embeddings."""
    batches = np.unique(batch_labels)
    if len(batches) < 2:
        return float("nan")
    correct = 0
    total = 0
    for b in batches:
        m_te = batch_labels == b
        m_tr = ~m_te
        if not np.any(m_te) or int(m_tr.sum()) <= k:
            continue
        clf = KNeighborsClassifier(n_neighbors=min(k, int(m_tr.sum()) - 1))
        clf.fit(emb[m_tr], ct_labels[m_tr])
        preds = clf.predict(emb[m_te])
        correct += int(np.sum(preds == ct_labels[m_te]))
        total += int(np.sum(m_te))
    return float(correct / total) if total > 0 else float("nan")


def batch_var_r2(emb: np.ndarray, batch_labels: np.ndarray, n_pcs: int = 10) -> float:
    """Variance-weighted R^2 of batch factor across top n_pcs."""
    u = np.unique(batch_labels)
    if len(u) < 2 or len(batch_labels) <= len(u):
        return float("nan")
    pcs = emb[:, : min(n_pcs, emb.shape[1])].astype(np.float64)
    tot_vars = np.var(pcs, axis=0)
    tot_sum = float(np.sum(tot_vars))
    if tot_sum <= 0:
        return float("nan")
    grand_mean = np.mean(pcs, axis=0)
    between_ss = np.zeros(pcs.shape[1], dtype=np.float64)
    total_ss = tot_vars * len(pcs)
    for b in u:
        m = batch_labels == b
        nb = int(np.sum(m))
        if nb > 0:
            diff = np.mean(pcs[m], axis=0) - grand_mean
            between_ss += nb * (diff**2)
    r2_per_pc = np.where(total_ss > 0, between_ss / total_ss, 0.0)
    return float(np.sum(r2_per_pc * tot_vars) / tot_sum)


def compute_marker_metrics(
    expr_mat: np.ndarray,
    obs_df: pd.DataFrame,
    gene_names: list[str],
    ref_lineage_mat: np.ndarray | None = None,
) -> tuple[float, float, float, np.ndarray]:
    """Compute canonical marker AUROC, z-gap, and lineage-mean correlation vs reference."""
    ct_arr = obs_df["canonical_cell_type"].astype(str).to_numpy()
    gene_idx = {g: i for i, g in enumerate(gene_names)}

    pairs: list[tuple[str, str]] = []
    for pop in CANONICAL_MAJOR_POPULATIONS:
        for g in CANONICAL_MARKERS[pop]:
            if g in gene_idx:
                pairs.append((pop, g))

    aurocs: list[float] = []
    zgaps: list[float] = []
    lineage_means = np.zeros((len(CANONICAL_MAJOR_POPULATIONS), len(pairs)), dtype=np.float64)

    for j, (pop, g) in enumerate(pairs):
        vals = expr_mat[:, gene_idx[g]].astype(np.float64)
        y_true = (ct_arr == pop).astype(int)
        if 0 < y_true.sum() < len(y_true):
            aurocs.append(float(roc_auc_score(y_true, vals)))
            sd_all = float(np.std(vals))
            if sd_all > 0:
                zgaps.append(float((vals[y_true == 1].mean() - vals[y_true == 0].mean()) / sd_all))
        for i, ct in enumerate(CANONICAL_MAJOR_POPULATIONS):
            m = ct_arr == ct
            lineage_means[i, j] = float(vals[m].mean()) if np.any(m) else 0.0

    corr = 1.0
    if ref_lineage_mat is not None:
        corr = float(spearmanr(lineage_means.ravel(), ref_lineage_mat.ravel()).statistic)
    return float(np.mean(aurocs)), float(np.mean(zgaps)), corr, lineage_means


def build_safe_design_py(
    meta_df: pd.DataFrame,
    case_label: str,
    ctrl_label: str,
    covariates: list[str],
    numeric_cols: set[str],
) -> tuple[np.ndarray, int, str, str]:
    """Python counterpart of R build_safe_design() checking rank & residual df >= 2."""
    df = meta_df.copy().reset_index(drop=True)
    # Indicator 1 for case, 0 for control, plus intercept
    y_case = (df["group"].astype(str) == case_label).astype(float).to_numpy()
    if y_case.sum() < 2 or (len(df) - y_case.sum()) < 2:
        raise ValueError("Insufficient cases or controls for OLS")

    kept: list[str] = []
    notes: list[str] = []
    cov_blocks: dict[str, np.ndarray] = {}

    for cov in covariates:
        if cov not in df.columns:
            notes.append(f"{cov} dropped (missing)")
            continue
        if cov in numeric_cols:
            vals = pd.to_numeric(df[cov], errors="coerce").to_numpy(dtype=np.float64)
            if not np.all(np.isfinite(vals)) or np.std(vals) <= 1e-12:
                notes.append(f"{cov} dropped (missing/zero-var)")
                continue
            z = (vals - vals.mean()) / np.std(vals, ddof=1)
            cov_blocks[cov] = z[:, None]
            kept.append(cov)
        else:
            s = df[cov].astype(str)
            if s.isna().any() or (s == "NA").any() or (s == "").any():
                notes.append(f"{cov} dropped (NA/blank)")
                continue
            lvls = sorted(s.unique())
            if len(lvls) < 2:
                notes.append(f"{cov} dropped (<2 levels)")
                continue
            # Check overlap
            n_overlap = sum(
                (df.loc[s == lv, "group"] == case_label).any() and (df.loc[s == lv, "group"] == ctrl_label).any()
                for lv in lvls
            )
            if n_overlap < 1:
                notes.append(f"{cov} dropped (zero case-ctrl overlap)")
                continue
            # One-hot dropping first level
            cols = [((s == lv).astype(float).to_numpy()) for lv in lvls[1:]]
            cov_blocks[cov] = np.column_stack(cols)
            kept.append(cov)

    while True:
        blocks = [np.ones((len(df), 1), dtype=np.float64), y_case[:, None]]
        for cov in kept:
            blocks.append(cov_blocks[cov])
        x = np.hstack(blocks)
        rank = int(np.linalg.matrix_rank(x))
        resid_df = len(df) - rank
        if rank == x.shape[1] and resid_df >= 2:
            # Verify group column (index 1) is not collinear with remaining columns
            x_no_g = np.delete(x, 1, axis=1)
            if np.linalg.matrix_rank(x_no_g) < rank:
                break
        if not kept:
            x = np.column_stack([np.ones(len(df)), y_case])
            notes.append("unadjusted fallback")
            break
        dropped = kept.pop()
        notes.append(f"{dropped} dropped (rank/df)")

    formula = "~ group" + (f" + {' + '.join(kept)}" if kept else "")
    return x, 1, formula, "; ".join(notes) if notes else "all planned covariates retained"


def vectorized_donor_ols(
    mat_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    donor_cov_df: pd.DataFrame,
    cell_type: str,
    case_label: str,
    ctrl_label: str,
    covariates: list[str],
    numeric_cols: set[str],
) -> pd.DataFrame:
    """Run exact continuous donor-level OLS (never edgeR!) across all genes for one cell type."""
    sub_m = meta_df[meta_df["cell_type"] == cell_type].copy()
    sub_m = sub_m.merge(donor_cov_df, on="donor_id", how="inner")
    sub_m = sub_m[sub_m["group"].isin([case_label, ctrl_label])].reset_index(drop=True)
    n_cases = int((sub_m["group"] == case_label).sum())
    n_ctrls = int((sub_m["group"] == ctrl_label).sum())
    if n_cases < 3 or n_ctrls < 3:
        return pd.DataFrame()

    x, grp_col, formula, cov_notes = build_safe_design_py(
        sub_m, case_label=case_label, ctrl_label=ctrl_label, covariates=covariates, numeric_cols=numeric_cols
    )
    y = mat_df.loc[sub_m["col_id"]].to_numpy(dtype=np.float64)
    n, p = x.shape
    df_res = n - p
    xtx_inv = np.linalg.pinv(x.T @ x)
    beta = xtx_inv @ (x.T @ y)  # (p, n_genes)
    resid = y - x @ beta
    sigma2 = np.sum(resid**2, axis=0) / float(df_res)
    se_grp = np.sqrt(np.maximum(1e-18, sigma2 * float(xtx_inv[grp_col, grp_col])))
    est = beta[grp_col, :]
    t_stat = est / se_grp
    pval = 2.0 * student_t.sf(np.abs(t_stat), df=df_res)
    # Zero-variance genes get p=1
    zero_var = sigma2 <= 1e-18
    pval[zero_var] = 1.0
    t_stat[zero_var] = 0.0

    # BH FDR
    order = np.argsort(pval)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, len(pval) + 1)
    fdr_sorted = np.minimum.accumulate((pval[order] * len(pval) / np.arange(1, len(pval) + 1))[::-1])[::-1]
    fdr = np.empty_like(pval)
    fdr[order] = np.clip(fdr_sorted, 0.0, 1.0)

    return pd.DataFrame(
        {
            "gene_symbol": mat_df.columns.astype(str),
            "cell_type": cell_type,
            "n_cases": n_cases,
            "n_controls": n_ctrls,
            "logFC_or_beta": est,
            "se": se_grp,
            "t_stat": t_stat,
            "pval": pval,
            "fdr": fdr,
            "design_formula": formula,
            "covariate_notes": cov_notes,
        }
    )


def load_donor_covariates(dataset_label: str) -> pd.DataFrame:
    """Load donor-level covariates cleanly from V1 intermediates/m1 (read-only)."""
    m1_dir = INTERMEDIATES_DIR / "m1"
    if dataset_label == "E-MTAB-10026":
        df = pd.read_csv(m1_dir / "covid_whole_pbmc_donors.tsv", sep="\t", dtype=str)
        df["age_z"] = pd.to_numeric(df["age_mid"], errors="coerce")
        return df[["donor_id", "group", "sex", "age_z", "site"]].drop_duplicates("donor_id")
    df = pd.read_csv(m1_dir / "ms_whole_pbmc_donors.tsv", sep="\t", dtype=str)
    df["age_z"] = pd.to_numeric(df["age_sampling"], errors="coerce")
    df["group"] = np.where(df["group"].isin(["MS1", "MS2"]), "MS", "HI")
    return df[["donor_id", "group", "sex", "age_z", "exp_name", "V_10X"]].drop_duplicates("donor_id")


def evaluate_bundle(
    dataset_label: str,
    run_scope: str,
    batch_key: str,
    case_label: str,
    ctrl_label: str,
    covariates: list[str],
    min_ctrl_per_batch: int,
    has_cellanova: bool,
) -> tuple[list[dict], list[dict], list[dict]]:
    prefix = V2_M3_DIR / f"bundle_{dataset_label}_{run_scope}"
    obs_eval = pd.read_parquet(f"{prefix}_obs_eval.parquet")
    var_df = pd.read_parquet(f"{prefix}_var.parquet")
    arrays = np.load(f"{prefix}_arrays.npz")
    gene_names = var_df.index.astype(str).tolist()

    batch_arr = obs_eval[batch_key].astype(str).to_numpy()
    ct_arr = obs_eval["canonical_cell_type"].astype(str).to_numpy()
    grp_arr = obs_eval["group"].astype(str).to_numpy()

    batch_identity_rows: list[dict] = []
    methods = ["uncorrected", "harmony"] + (["cellanova"] if has_cellanova else [])

    # Reference lineage marker matrix from uncorrected lognorm
    _, _, _, ref_lineage_mat = compute_marker_metrics(arrays["x_lognorm_eval"], obs_eval, gene_names)

    # Export UMAP coordinates from eval bundle for Fig 6 (for main scopes)
    if run_scope in {"restricted_cambridge_ncl", "primary_MS2_vs_HI2"}:
        umap_df = obs_eval[["donor_id", "group", batch_key, "canonical_cell_type"]].copy()
        umap_df["barcode"] = obs_eval.index.astype(str)
        umap_df["dataset"] = dataset_label
        umap_df["run_scope"] = run_scope
        for m in methods:
            coords = umap.UMAP(n_neighbors=15, random_state=20261202).fit_transform(arrays[f"pca_{m}"])
            umap_df[f"umap1_{m}"] = coords[:, 0]
            umap_df[f"umap2_{m}"] = coords[:, 1]
        tag = "covid" if dataset_label == "E-MTAB-10026" else "ms"
        umap_df.to_csv(V2_M3_DIR / f"{tag}_cellanova_umap_viz.tsv.gz", sep="\t", index=False, compression="gzip")

    for m in methods:
        emb = arrays[f"pca_{m}"]

        # Domain 1: batch_mixing (within disease/control groups & within cell types)
        for grp_strata, mask_g in [
            ("all_cells", np.ones(len(obs_eval), dtype=bool)),
            (f"{ctrl_label}_only", grp_arr == ctrl_label),
            (f"{case_label}_only", grp_arr == case_label),
        ]:
            if np.sum(mask_g) < 50:
                continue
            asw_b = safe_silhouette(emb[mask_g], batch_arr[mask_g])
            ilisi_vals = compute_lisi_vec(emb[mask_g], batch_arr[mask_g], k=30)
            ilisi_med = float(np.median(ilisi_vals))
            batch_identity_rows.append(
                {
                    "dataset": dataset_label,
                    "run_scope": run_scope,
                    "method": m,
                    "metric_domain": "batch_mixing",
                    "metric_name": "ASW_batch_abs",
                    "stratum": grp_strata,
                    "value": round(abs(asw_b), 6) if np.isfinite(asw_b) else np.nan,
                    "higher_is_better": "FALSE",
                    "notes": f"Absolute silhouette width by {batch_key} on 50 PCs ({np.sum(mask_g)} eval cells).",
                }
            )
            batch_identity_rows.append(
                {
                    "dataset": dataset_label,
                    "run_scope": run_scope,
                    "method": m,
                    "metric_domain": "batch_mixing",
                    "metric_name": "iLISI_median",
                    "stratum": grp_strata,
                    "value": round(ilisi_med, 6),
                    "higher_is_better": "TRUE",
                    "notes": f"Median inverse Simpson batch diversity (k=30) across {batch_key}.",
                }
            )

        # Within-celltype mean |ASW_batch|
        ct_asw_vals = []
        for ct in CANONICAL_MAJOR_POPULATIONS:
            cm = ct_arr == ct
            if np.sum(cm) >= 50:
                val = safe_silhouette(emb[cm], batch_arr[cm])
                if np.isfinite(val):
                    ct_asw_vals.append(abs(val))
        if ct_asw_vals:
            batch_identity_rows.append(
                {
                    "dataset": dataset_label,
                    "run_scope": run_scope,
                    "method": m,
                    "metric_domain": "batch_mixing",
                    "metric_name": "ASW_batch_abs",
                    "stratum": "within_celltype_mean",
                    "value": round(float(np.mean(ct_asw_vals)), 6),
                    "higher_is_better": "FALSE",
                    "notes": f"Mean |ASW_batch| across 6 canonical lineages.",
                }
            )

        # Domain 2: celltype_identity
        asw_ct = safe_silhouette(emb, ct_arr)
        clisi_med = float(np.median(compute_lisi_vec(emb, ct_arr, k=30)))
        knn_acc = knn_cv_accuracy(emb, ct_arr, k=15)
        oob_pca_acc = pca_oob_knn_accuracy(emb, batch_arr, ct_arr, k=15)
        for mname, val, hib, note in [
            ("ASW_celltype", asw_ct, "TRUE", "Silhouette width by canonical_cell_type (50 PCs)."),
            ("cLISI_median", clisi_med, "FALSE", "Median cell-type inverse Simpson index (ideal = 1.0)."),
            ("knn_celltype_accuracy", knn_acc, "TRUE", "5-fold stratified kNN (k=15) cell-type accuracy."),
            ("pca_oob_knn_celltype_accuracy", oob_pca_acc, "TRUE", f"Out-of-batch ({batch_key}) kNN cell-type accuracy."),
        ]:
            batch_identity_rows.append(
                {
                    "dataset": dataset_label,
                    "run_scope": run_scope,
                    "method": m,
                    "metric_domain": "celltype_identity",
                    "metric_name": mname,
                    "stratum": "all_cells",
                    "value": round(val, 6) if np.isfinite(val) else np.nan,
                    "higher_is_better": hib,
                    "notes": note,
                }
            )

        # Domain 3: marker_preservation
        if m == "harmony":
            for mname, hib in [
                ("marker_specificity_auroc", "TRUE"),
                ("marker_target_vs_nontarget_z", "TRUE"),
                ("marker_lineage_mean_corr", "TRUE"),
            ]:
                batch_identity_rows.append(
                    {
                        "dataset": dataset_label,
                        "run_scope": run_scope,
                        "method": "harmony",
                        "metric_domain": "marker_preservation",
                        "metric_name": mname,
                        "stratum": "6_major_lineages",
                        "value": np.nan,
                        "higher_is_better": hib,
                        "notes": "NA: harmonypy operates in PCA embedding space only (no gene-level expression matrix).",
                    }
                )
        else:
            x_expr = arrays["x_lognorm_eval"] if m == "uncorrected" else arrays["x_denoised_eval"]
            auroc_m, zgap_m, corr_m, _ = compute_marker_metrics(
                x_expr, obs_eval, gene_names, ref_lineage_mat=ref_lineage_mat
            )
            for mname, val, note in [
                ("marker_specificity_auroc", auroc_m, "Mean AUROC across canonical lineage markers (6 lineages)."),
                ("marker_target_vs_nontarget_z", zgap_m, "Mean standardized gap (target vs non-target lineage)."),
                ("marker_lineage_mean_corr", corr_m, "Spearman corr of 6-lineage x marker means vs uncorrected."),
            ]:
                batch_identity_rows.append(
                    {
                        "dataset": dataset_label,
                        "run_scope": run_scope,
                        "method": m,
                        "metric_domain": "marker_preservation",
                        "metric_name": mname,
                        "stratum": "6_major_lineages",
                        "value": round(val, 6),
                        "higher_is_better": "TRUE",
                        "notes": note,
                    }
                )

        # Domain 5: control_representativeness
        r2_ctrl = batch_var_r2(emb[grp_arr == ctrl_label], batch_arr[grp_arr == ctrl_label], n_pcs=10)
        r2_case = batch_var_r2(emb[grp_arr == case_label], batch_arr[grp_arr == case_label], n_pcs=10)
        batch_identity_rows.append(
            {
                "dataset": dataset_label,
                "run_scope": run_scope,
                "method": m,
                "metric_domain": "control_representativeness",
                "metric_name": "batch_var_r2_top10pcs",
                "stratum": f"{ctrl_label}_only",
                "value": round(r2_ctrl, 6) if np.isfinite(r2_ctrl) else np.nan,
                "higher_is_better": "FALSE",
                "notes": f"Variance-weighted R^2 of {batch_key} across top 10 PCs in {ctrl_label}.",
            }
        )
        batch_identity_rows.append(
            {
                "dataset": dataset_label,
                "run_scope": run_scope,
                "method": m,
                "metric_domain": "control_representativeness",
                "metric_name": "batch_var_r2_top10pcs",
                "stratum": f"{case_label}_only",
                "value": round(r2_case, 6) if np.isfinite(r2_case) else np.nan,
                "higher_is_better": "FALSE",
                "notes": f"Variance-weighted R^2 of {batch_key} across top 10 PCs in {case_label}.",
            }
        )

    # CellANOVA calc_oobNN & calc_BE variance explained metrics
    if has_cellanova:
        if "ctrl_be_var_explained" in arrays:
            batch_identity_rows.append(
                {
                    "dataset": dataset_label,
                    "run_scope": run_scope,
                    "method": "cellanova",
                    "metric_domain": "control_representativeness",
                    "metric_name": "control_pool_var_explained_be",
                    "stratum": f"{ctrl_label}_pool",
                    "value": round(float(arrays["ctrl_be_var_explained"][0]), 6),
                    "higher_is_better": "TRUE",
                    "notes": "Fraction of control-pool residual variance captured by V_BE_basis.",
                }
            )
        batch_identity_rows.append(
            {
                "dataset": dataset_label,
                "run_scope": run_scope,
                "method": "cellanova",
                "metric_domain": "control_representativeness",
                "metric_name": "min_controls_per_batch",
                "stratum": batch_key,
                "value": float(min_ctrl_per_batch),
                "higher_is_better": "TRUE",
                "notes": f"Minimum healthy control donors in any included {batch_key} stratum.",
            }
        )

        oob_g_path = Path(f"{prefix}_oobnn_group.parquet")
        oob_ct_path = Path(f"{prefix}_oobnn_ct.parquet")
        if oob_g_path.exists():
            oob_g = pd.read_parquet(oob_g_path)
            for m in ["uncorrected", "cellanova"]:
                sub = oob_g[oob_g["method"] == m]
                # Proportion of out-of-batch neighbors matching own group (disease vs control separation across batches)
                match_prop = np.where(sub["true_label"] == case_label, sub[case_label], sub[ctrl_label])
                batch_identity_rows.append(
                    {
                        "dataset": dataset_label,
                        "run_scope": run_scope,
                        "method": m,
                        "metric_domain": "control_representativeness",
                        "metric_name": "oobnn_same_group_prop",
                        "stratum": "all_cells",
                        "value": round(float(np.mean(match_prop)), 6),
                        "higher_is_better": "TRUE",
                        "notes": "cellanova.utils.calc_oobNN out-of-batch same-condition neighbor proportion.",
                    }
                )
        if oob_ct_path.exists():
            oob_c = pd.read_parquet(oob_ct_path)
            for m in ["uncorrected", "cellanova"]:
                sub = oob_c[oob_c["method"] == m]
                cats = [c for c in sub.columns if c not in {"barcode", "true_label", "batch", "method"}]
                preds = sub[cats].to_numpy().argmax(axis=1)
                pred_labels = np.array([cats[i] for i in preds])
                acc = float(np.mean(pred_labels == sub["true_label"].to_numpy()))
                batch_identity_rows.append(
                    {
                        "dataset": dataset_label,
                        "run_scope": run_scope,
                        "method": m,
                        "metric_domain": "celltype_identity",
                        "metric_name": "cellanova_oobnn_celltype_acc",
                        "stratum": "all_cells",
                        "value": round(acc, 6),
                        "higher_is_better": "TRUE",
                        "notes": "cellanova.utils.calc_oobNN out-of-batch cell-type classification accuracy.",
                    }
                )

    # Domain 4: Held-out healthy-control donor assessment
    heldout_rows: list[dict] = []
    ho_obs_path = V2_M3_DIR / f"{dataset_label}_{run_scope}_heldout_obs.parquet"
    ho_arr_path = V2_M3_DIR / f"{dataset_label}_{run_scope}_heldout_arrays.npz"
    if has_cellanova and ho_obs_path.exists() and ho_arr_path.exists():
        obs_ho = pd.read_parquet(ho_obs_path)
        arr_ho = np.load(ho_arr_path)
        ho_donors_all = sorted(
            obs_ho.loc[
                obs_ho["group"] == ctrl_label,
                "donor_id",
            ].unique().tolist()
        )
        # Identify heldout donors by checking which donors exist in x_lognorm_heldout vs comb
        # We stored heldout donors in run_records hyperparams_json
        # Recover heldout donor list via obs_ho rows not in eval_obs or directly from run_records
        run_recs = []
        for jf in ["run_records_feasibility.json", "run_records_covid.json", "run_records_ms.json"]:
            jp = V2_M3_DIR / jf
            if jp.exists():
                run_recs.extend(json.loads(jp.read_text()))
        ho_list: list[str] = []
        for rr in run_recs:
            if rr["dataset"] == dataset_label and rr["run_scope"] == run_scope:
                ho_list = json.loads(rr["hyperparams_json"]).get("heldout_ctrl_donors", [])
                break

        ho_mask_comb = obs_ho["donor_id"].isin(ho_list).to_numpy()
        obs_ho_only = obs_ho.loc[ho_mask_comb].copy()
        ctrl_train_mask = (obs_ho["group"].to_numpy() == ctrl_label) & (~ho_mask_comb)
        all_train_mask = ~ho_mask_comb

        # Uncorrected reference lineage profile for heldout donors
        _, _, _, ho_ref_lin = compute_marker_metrics(arr_ho["x_lognorm_heldout"], obs_ho_only, gene_names)

        for d in ho_list:
            d_mask_comb = obs_ho["donor_id"].to_numpy() == d
            d_mask_only = obs_ho_only["donor_id"].to_numpy() == d
            n_d = int(np.sum(d_mask_only))
            b_lvl = str(obs_ho_only.loc[d_mask_only, batch_key].iloc[0]) if n_d > 0 else "NA"
            feasible = n_d >= 20

            for m_key, emb_key in [
                ("uncorrected", "pca_uncorr_comb"),
                ("harmony", "pca_harmony_comb"),
                ("cellanova", "pca_cellanova_heldout"),
            ]:
                emb_comb = arr_ho[emb_key]
                # Evaluate heldout donor's cells relative to training control / all training cells
                eval_sub_mask = ctrl_train_mask | d_mask_comb
                # Bound reference training pool to <= 10,000 cells for O(N^2) silhouette memory safety
                train_pos_sub = np.flatnonzero(ctrl_train_mask)
                if len(train_pos_sub) > 10000:
                    rng_ho = np.random.default_rng(20261202)
                    train_pos_sub = np.sort(rng_ho.choice(train_pos_sub, size=10000, replace=False))
                sil_b_idx = np.sort(np.concatenate([train_pos_sub, np.flatnonzero(d_mask_comb)]))
                sil_b = float("nan")
                if feasible and len(np.unique(obs_ho.iloc[sil_b_idx][batch_key])) >= 2:
                    s_all = silhouette_samples(emb_comb[sil_b_idx], obs_ho.iloc[sil_b_idx][batch_key].astype(str).to_numpy())
                    d_local = np.isin(sil_b_idx, np.flatnonzero(d_mask_comb))
                    sil_b = float(np.mean(s_all[d_local]))

                train_ct_sub = np.flatnonzero(all_train_mask)
                if len(train_ct_sub) > 10000:
                    rng_ho2 = np.random.default_rng(20261202)
                    train_ct_sub = np.sort(rng_ho2.choice(train_ct_sub, size=10000, replace=False))
                sil_ct_idx = np.sort(np.concatenate([train_ct_sub, np.flatnonzero(d_mask_comb)]))
                sil_ct = float("nan")
                if feasible and len(np.unique(obs_ho.iloc[sil_ct_idx]["canonical_cell_type"])) >= 2:
                    s_ct = silhouette_samples(emb_comb[sil_ct_idx], obs_ho.iloc[sil_ct_idx]["canonical_cell_type"].astype(str).to_numpy())
                    d_local_ct = np.isin(sil_ct_idx, np.flatnonzero(d_mask_comb))
                    sil_ct = float(np.mean(s_ct[d_local_ct]))

                lisi_b = float(
                    np.median(
                        compute_lisi_query(
                            emb_comb[ctrl_train_mask],
                            obs_ho.loc[ctrl_train_mask, batch_key].astype(str).to_numpy(),
                            emb_comb[d_mask_comb],
                            k=30,
                        )
                    )
                ) if feasible else float("nan")
                lisi_ct = float(
                    np.median(
                        compute_lisi_query(
                            emb_comb[all_train_mask],
                            obs_ho.loc[all_train_mask, "canonical_cell_type"].astype(str).to_numpy(),
                            emb_comb[d_mask_comb],
                            k=30,
                        )
                    )
                ) if feasible else float("nan")

                if m_key == "harmony":
                    m_corr = float("nan")
                else:
                    x_ho_mat = arr_ho["x_lognorm_heldout"] if m_key == "uncorrected" else arr_ho["x_denoised_heldout"]
                    _, _, m_corr, _ = compute_marker_metrics(
                        x_ho_mat[d_mask_only],
                        obs_ho_only.loc[d_mask_only],
                        gene_names,
                        ref_lineage_mat=ho_ref_lin,
                    )

                heldout_rows.append(
                    {
                        "dataset": dataset_label,
                        "run_scope": run_scope,
                        "heldout_donor_id": d,
                        "batch_level": b_lvl,
                        "method": m_key,
                        "n_cells": n_d,
                        "silhouette_batch": round(sil_b, 6) if np.isfinite(sil_b) else np.nan,
                        "silhouette_celltype": round(sil_ct, 6) if np.isfinite(sil_ct) else np.nan,
                        "lisi_batch": round(lisi_b, 6) if np.isfinite(lisi_b) else np.nan,
                        "lisi_celltype": round(lisi_ct, 6) if np.isfinite(lisi_ct) else np.nan,
                        "marker_corr": round(m_corr, 6) if np.isfinite(m_corr) else np.nan,
                        "feasible": "TRUE" if feasible else "FALSE",
                        "notes": "Donor excluded from CellANOVA control_dict during calc_BE; evaluated against training pool.",
                    }
                )

    # Domains 6, 7, 9: Expression & Signatures (continuous donor-level OLS, NEVER edgeR)
    expr_rows: list[dict] = []
    if run_scope != "feasibility_subsample":
        donor_cov_df = load_donor_covariates(dataset_label)
        donor_meta_u = pd.read_parquet(f"{prefix}_donor_meta_uncorr.parquet")
        donor_mat_u = pd.read_parquet(f"{prefix}_donor_mat_uncorr.parquet")

        panel_df = pd.read_csv(V2_M3_DIR / "v2_m3_panel_genes.tsv", sep="\t", dtype=str)
        sig_genes_map: dict[str, list[str]] = {}
        for sname in ["IFN_alpha", "IFN_gamma", "Inflammatory", "TNF_NFkB", "IL6_JAK_STAT3", "Antigen_Presentation", "Cytotoxicity"]:
            gs = [g for g in panel_df.loc[panel_df["signature_name"] == sname, "gene_symbol"].tolist() if g in donor_mat_u.columns]
            if len(gs) >= 5:
                sig_genes_map[sname] = gs

        key_targets = [
            "ISG15", "MX1", "IFIT1", "IFIT3", "OAS1", "STAT1", "IRF7", "IFI44L",
            "S100A8", "S100A9", "CD14", "FCGR3A", "HLA-DRA", "NKG7", "PRF1",
            "CD3D", "CD4", "CD8A", "MS4A1", "ARHGEF25",
        ]

        # Load V1 raw-count pseudobulk reference DE tables for Domain 9 concordance
        v1_whole_path = RESULTS_DIR / ("m1_de_covid.tsv" if dataset_label == "E-MTAB-10026" else "m1_de_ms_primary.tsv")
        v1_ct_path = RESULTS_DIR / ("m2_celltype_de_covid.tsv" if dataset_label == "E-MTAB-10026" else "m2_celltype_de_ms_primary.tsv")
        v1_whole_df = pd.read_csv(v1_whole_path, sep="\t")
        v1_ct_df = pd.read_csv(v1_ct_path, sep="\t")

        v1_ref_by_ct: dict[str, pd.DataFrame] = {"Whole_PBMC": v1_whole_df}
        for ct in CANONICAL_MAJOR_POPULATIONS:
            v1_ref_by_ct[ct] = v1_ct_df[v1_ct_df["cell_type"] == ct]

        cell_types_eval = ["Whole_PBMC"] + CANONICAL_MAJOR_POPULATIONS
        num_cols = {"age_z"}

        # Harmony NA records for expression recovery
        for ct in cell_types_eval:
            expr_rows.append(
                {
                    "dataset": dataset_label,
                    "run_scope": run_scope,
                    "cell_type": ct,
                    "method": "harmony",
                    "evaluation_type": "pseudobulk_concordance",
                    "target_name": "all_shared_genes",
                    "effect_or_corr": np.nan,
                    "pval": np.nan,
                    "fdr": np.nan,
                    "spearman_vs_v1_raw_pb": np.nan,
                    "sign_agreement_vs_v1_raw_pb": np.nan,
                    "notes": "NA: harmonypy outputs PCA embeddings only (no gene-level expression recovery).",
                }
            )

        method_pairs = [("uncorrected", donor_meta_u, donor_mat_u)]
        if has_cellanova:
            donor_meta_c = pd.read_parquet(f"{prefix}_donor_meta_cellanova.parquet")
            donor_mat_c = pd.read_parquet(f"{prefix}_donor_mat_cellanova.parquet")
            method_pairs.append(("cellanova", donor_meta_c, donor_mat_c))

        for m_name, dm_df, dmat_df in method_pairs:
            ols_all_cts: list[pd.DataFrame] = []
            for ct in cell_types_eval:
                ols_df = vectorized_donor_ols(
                    dmat_df,
                    dm_df,
                    donor_cov_df,
                    cell_type=ct,
                    case_label=case_label,
                    ctrl_label=ctrl_label,
                    covariates=covariates,
                    numeric_cols=num_cols,
                )
                if ols_df.empty:
                    continue
                ols_all_cts.append(ols_df)

                # Domain 9: Pseudobulk concordance vs V1 raw-count edgeR DE
                v1_sub = v1_ref_by_ct[ct][["gene_symbol", "logFC", "FDR"]].dropna()
                merged = ols_df.merge(v1_sub, on="gene_symbol", how="inner")
                if len(merged) >= 20:
                    sp = spearmanr(merged["logFC_or_beta"], merged["logFC"])
                    rho = float(sp.statistic)
                    sp_p = float(sp.pvalue)
                    sign_agree = float(np.mean(np.sign(merged["logFC_or_beta"]) == np.sign(merged["logFC"])))
                    expr_rows.append(
                        {
                            "dataset": dataset_label,
                            "run_scope": run_scope,
                            "cell_type": ct,
                            "method": m_name,
                            "evaluation_type": "pseudobulk_concordance",
                            "target_name": f"all_shared_genes_n{len(merged)}",
                            "effect_or_corr": round(rho, 6),
                            "pval": sp_p,
                            "fdr": np.nan,
                            "spearman_vs_v1_raw_pb": round(rho, 6),
                            "sign_agreement_vs_v1_raw_pb": round(sign_agree, 6),
                            "notes": f"Donor-level continuous OLS vs V1 raw-count edgeR logFC across {len(merged)} shared genes.",
                        }
                    )

                # Domain 6: Key immune & marker genes (supplementary_continuous_expression)
                v1_map_fc = dict(zip(v1_sub["gene_symbol"], v1_sub["logFC"]))
                sub_targets = ols_df[ols_df["gene_symbol"].isin(key_targets)]
                for _, r in sub_targets.iterrows():
                    g = r["gene_symbol"]
                    v1_fc = v1_map_fc.get(g, np.nan)
                    s_ag = float(np.sign(r["logFC_or_beta"]) == np.sign(v1_fc)) if np.isfinite(v1_fc) else np.nan
                    expr_rows.append(
                        {
                            "dataset": dataset_label,
                            "run_scope": run_scope,
                            "cell_type": ct,
                            "method": m_name,
                            "evaluation_type": "supplementary_continuous_expression",
                            "target_name": g,
                            "effect_or_corr": round(float(r["logFC_or_beta"]), 6),
                            "pval": float(r["pval"]),
                            "fdr": float(r["fdr"]),
                            "spearman_vs_v1_raw_pb": np.nan,
                            "sign_agreement_vs_v1_raw_pb": s_ag,
                            "notes": f"Supplementary continuous donor-level OLS ({r['design_formula']}); NOT edgeR.",
                        }
                    )

                # Domain 7: Donor-level IFN & inflammatory signature preservation
                sig_cols = {}
                for sname, gs in sig_genes_map.items():
                    sig_cols[sname] = dmat_df[gs].mean(axis=1)
                sig_mat_df = pd.DataFrame(sig_cols, index=dmat_df.index)
                sig_ols = vectorized_donor_ols(
                    sig_mat_df,
                    dm_df,
                    donor_cov_df,
                    cell_type=ct,
                    case_label=case_label,
                    ctrl_label=ctrl_label,
                    covariates=covariates,
                    numeric_cols=num_cols,
                )
                for _, sr in sig_ols.iterrows():
                    expr_rows.append(
                        {
                            "dataset": dataset_label,
                            "run_scope": run_scope,
                            "cell_type": ct,
                            "method": m_name,
                            "evaluation_type": "donor_ifn_signature",
                            "target_name": sr["gene_symbol"],
                            "effect_or_corr": round(float(sr["logFC_or_beta"]), 6),
                            "pval": float(sr["pval"]),
                            "fdr": float(sr["fdr"]),
                            "spearman_vs_v1_raw_pb": np.nan,
                            "sign_agreement_vs_v1_raw_pb": np.nan,
                            "notes": f"Donor-level mean signature OLS ({sr['design_formula']}); n_genes={len(sig_genes_map[sr['gene_symbol']])}.",
                        }
                    )

            if ols_all_cts:
                ols_comb = pd.concat(ols_all_cts, ignore_index=True)
                ols_comb.to_parquet(V2_M3_DIR / f"donor_ols_{dataset_label}_{run_scope}_{m_name}.parquet", index=False)
                ols_comb.to_csv(
                    V2_M3_DIR / f"donor_ols_{dataset_label}_{run_scope}_{m_name}.tsv.gz",
                    sep="\t",
                    index=False,
                    compression="gzip",
                )

    return batch_identity_rows, heldout_rows, expr_rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=20261202)
    args = parser.parse_args()

    # 1. Assemble feasibility_and_runs.tsv
    run_rows = []
    for jf in ["run_records_feasibility.json", "run_records_covid.json", "run_records_ms.json"]:
        jp = V2_M3_DIR / jf
        if jp.exists():
            run_rows.extend(json.loads(jp.read_text()))
    runs_df = pd.DataFrame(run_rows)
    atomic_write_tsv(runs_df, RESULTS_DIR / "v2_m3_cellanova_feasibility_and_runs.tsv")
    print(f"[v2_m3_eval] Wrote feasibility_and_runs: {runs_df.shape}")

    # 2. Evaluate all completed scopes
    scopes = [
        ("E-MTAB-10026", "full_cohort_uncorrected_harmony", "site", "COVID", "CTRL", ["sex", "age_z", "site"], 0, False),
        ("E-MTAB-10026", "restricted_cambridge_ncl", "site", "COVID", "CTRL", ["sex", "age_z", "site"], 11, True),
        ("GSE144744", "primary_MS2_vs_HI2", "exp_name", "MS", "HI", ["age_z", "exp_name"], 1, True),
        ("GSE144744", "secondary_MS1_MS2_vs_HI1_HI2", "exp_name", "MS", "HI", ["sex", "age_z", "exp_name"], 1, True),
    ]

    all_bi: list[dict] = []
    all_ho: list[dict] = []
    all_ex: list[dict] = []

    for ds, sc_name, bkey, case_l, ctrl_l, covs, min_cb, has_ca in scopes:
        bundle_check = V2_M3_DIR / f"bundle_{ds}_{sc_name}_obs_eval.parquet"
        if not bundle_check.exists():
            print(f"[v2_m3_eval] Skipping missing bundle: {bundle_check}")
            continue
        bi, ho, ex = evaluate_bundle(ds, sc_name, bkey, case_l, ctrl_l, covs, min_cb, has_ca)
        all_bi.extend(bi)
        all_ho.extend(ho)
        all_ex.extend(ex)

    atomic_write_tsv(pd.DataFrame(all_bi), RESULTS_DIR / "v2_m3_cellanova_eval_batch_identity.tsv")
    atomic_write_tsv(pd.DataFrame(all_ho), RESULTS_DIR / "v2_m3_cellanova_eval_heldout_controls.tsv")
    atomic_write_tsv(pd.DataFrame(all_ex), RESULTS_DIR / "v2_m3_cellanova_eval_expression_signatures.tsv")
    print(f"[v2_m3_eval] Wrote batch_identity={len(all_bi)}, heldout={len(all_ho)}, expr_sig={len(all_ex)} rows.")


if __name__ == "__main__":
    main()
