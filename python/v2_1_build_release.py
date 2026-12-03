#!/usr/bin/env python3
"""Build V2.1 collaborator release bundle in $SCRATCH_ROOT/releases/v2.1-collaborator-release/
and compact persistent archive copy in /dartfs-hpc/rc/home/c/f008hzc/archives/comparative-immunogenomics-v2.1/
without overwriting V1.0 or V2.0 archives.
"""

import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import zipfile

REPO_ROOT = Path(os.environ.get("REPO_ROOT", Path(__file__).resolve().parents[1])).resolve()
SCRATCH_ROOT = Path(
    os.environ.get(
        "SCRATCH_ROOT",
        "/dartfs-hpc/scratch/f008hzc/comparative-immunogenomics",
    )
).resolve()
PERSISTENT_ARCHIVE = Path(
    os.environ.get(
        "V2_1_PERSISTENT_ARCHIVE",
        "/dartfs-hpc/rc/home/c/f008hzc/archives/comparative-immunogenomics-v2.1",
    )
).resolve()

RELEASE_DIR = SCRATCH_ROOT / "releases" / "v2.1-collaborator-release"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def git_head_sha() -> str:
    res = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=str(REPO_ROOT),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
    )
    return res.stdout.strip() if res.returncode == 0 else "UNKNOWN"


def build_release_guide(main_stems, supp_files) -> str:
    head_sha = git_head_sha()
    supp_lines = "\n".join(f"  - `{p}`" for p in sorted(supp_files))
    main_lines = "\n".join(f"  - `figures/v2_main/{s}.{{pdf,png}}`" for s in sorted(main_stems))
    return f"""# Comparative Immunogenomics — Collaborator Release Guide (v2.1)

**Project:** Cross-Modality Comparative Immunogenomics of Acute COVID-19 and Treatment-Naive Multiple Sclerosis  
**Branch:** `research/immunogenomics-v2` (HEAD `{head_sha}`)  
**V2.0 Baseline:** `476296a01db0b3048e2271b606361984011a235b` (preserved in `v2.0-collaborator-release`)  
**Frozen V1 Baseline:** `v1.0-release` (`a2b4f3182d58f6cddba71ae96c135de4da42e57e`; `main` untouched at `8a068679fdcfd44d6210b7605d8db744a25d74c5`)  

---

## 1. Key V2.1 Remediations Included

- **Reconciled Unique Donor Accounting (`results/v2_donor_accounting_reconciled.tsv`):** `336` unique donors audited (`215` primary unique participants: `130` COVID-19 [`104` primary + `26` excluded, `10` repeats], `62` MS scRNA-seq [`22` primary + `19` secondary-only + `21` excluded, `9` repeats, `204` lanes], `144` MS sorted bulk [`89` primary + `55` excluded, `247` eligible profiles across `76`/`6`/`7` donors, `427` libraries]).
- **Cross-Modality Replication & Exploratory Highlights (`results/v2_m6_exploratory_candidate_highlights.tsv`):** Both primary (`11v11`) and secondary (`20v21`) scRNA-vs-bulk comparisons with gene universes; exploratory top-50 candidates (`BRD4`, `TNFRSF9`, `RNF26`, `FBXO7`, `DAG1`) with `n=50` BH scope; `ARHGEF25` tested nonsignificant in `CD4`/`CD8` vs filtered/untested in `CD14`; two-dimensional synthesis separating within-cohort robustness from cross-cohort corroboration.
- **CellANOVA Equivalence & Scale-Matched IFN (`results/v2_m3_cellanova_equivalence_check.tsv`, `results/v2_m3_cellanova_scale_matched_ifn.tsv`):** Slurm-verified numerical equivalence (`PASS_EQUIVALENT`, `denoised` Pearson `>= 0.9999999`), scale-matched IFN decomposition (`~1.6x` z-score scaling + `~2.2x` standardized attenuation; `75%–86.5%` gene direction concordance), and transductive held-out control scope.
- **Reference Mapping Reconciliation (`m3b_mapping_metrics.tsv`, `m6_m3b_donor_uncertainty.tsv`, `m6_m3b_other_pbmc_routing.tsv`):** Restored bidirectional `Seurat` v5 UMAPs and confusion matrices (`93.5%–94.7%` matched 6-pop vs `91.4%`/`86.1%` all-qualifying; `98.5%`/`93.7%` open-set `Other_PBMC` routing).
- **Collaborator-Facing Narrative & Redesigned Figures:** Executive Brief (`3–4` pages) and Full Report organized around the 7 scientific questions with full methodological citations (`report/v2_references.bib`).

---

## 2. Contents of the Collaborator Archive (`comparative-immunogenomics_collaborator_release_v2.1.zip`)

- `RELEASE_GUIDE.md` — Archive manifest and provenance summary.
- `V2_PROTOCOL.md` — Frozen pre-analysis V2 protocol plus dated V2.1 remediation addendum.
- `README.md`, `AUDIT.md`, `PRESERVATION.md` — Overview, independent audit guide, and archival preservation plan.
- **Executive Brief (`report/v2_executive_brief.pdf`, `report/v2_executive_brief.html`):** 3–4 page collaborator-facing scientific brief.
- **Full Technical Report (`report/v2_report.pdf`, `report/v2_report.html`):** Complete three-cohort manuscript organized around the 7 scientific questions with technical appendix and references.
- **Main Figures (`figures/v2_main/` — PDF + 400 DPI PNG):**
{main_lines}
- **Key Summary Tables (`results/`):** Reconciled donor accounting, CellANOVA equivalence & scale-matched IFN, exploratory candidates, two-dimensional 5-tier synthesis, reference mapping, GSVA, PROGENy/CollecTRI, and fine MS subcluster summaries.

---

## 3. Companion Complete Figure Bundle (`comparative-immunogenomics_figures_bundle_v2.1.zip`)

Provides all V2.1 main figures and all V2.1 hierarchical supplementary figures in **three formats (`PDF`, `SVG`, `400 DPI PNG`)**:

- `v2_main/` ({len(main_stems)} main figures)
- `v2_supplementary/` ({len(supp_files)} supplementary figure suites across 7 topic directories):
{supp_lines}
"""


def main():
    RELEASE_DIR.mkdir(parents=True, exist_ok=True)
    main_dir = REPO_ROOT / "figures" / "v2_main"
    supp_dir = REPO_ROOT / "figures" / "v2_supplementary"

    main_pdfs = sorted(main_dir.glob("*.pdf"))
    main_stems = [p.stem for p in main_pdfs]
    supp_rel_stems = sorted(
        {
            str(p.relative_to(supp_dir).with_suffix(""))
            for p in supp_dir.rglob("*.pdf")
        }
    )

    guide_path = RELEASE_DIR / "RELEASE_GUIDE.md"
    guide_path.write_text(build_release_guide(main_stems, supp_rel_stems), encoding="utf-8")

    collab_zip = RELEASE_DIR / "comparative-immunogenomics_collaborator_release_v2.1.zip"
    figs_zip = RELEASE_DIR / "comparative-immunogenomics_figures_bundle_v2.1.zip"

    collab_items = [
        (guide_path, "RELEASE_GUIDE.md"),
        (REPO_ROOT / "V2_PROTOCOL.md", "V2_PROTOCOL.md"),
        (REPO_ROOT / "README.md", "README.md"),
        (REPO_ROOT / "AUDIT.md", "AUDIT.md"),
        (REPO_ROOT / "PRESERVATION.md", "PRESERVATION.md"),
        (REPO_ROOT / "report" / "v2_executive_brief.pdf", "report/v2_executive_brief.pdf"),
        (REPO_ROOT / "report" / "v2_executive_brief.html", "report/v2_executive_brief.html"),
        (REPO_ROOT / "report" / "v2_report.pdf", "report/v2_report.pdf"),
        (REPO_ROOT / "report" / "v2_report.html", "report/v2_report.html"),
    ]
    for stem in main_stems:
        for ext in ("pdf", "png"):
            p = main_dir / f"{stem}.{ext}"
            if p.exists():
                collab_items.append((p, f"figures/v2_main/{stem}.{ext}"))

    key_tables = [
        "v2_donor_accounting_reconciled.tsv",
        "v2_cohort_summary.tsv",
        "v2_provenance_manifest.tsv",
        "v2_environment_manifest.tsv",
        "v2_m1_gse137143_de_summary.tsv",
        "v2_m1_gse137143_kim2021_comparison.tsv",
        "v2_m2_ms_broad_vs_fine_comparison.tsv",
        "v2_m2_ms_subcluster_composition_tests.tsv",
        "v2_m3_cellanova_batch_audit.tsv",
        "v2_m3_cellanova_feasibility_and_runs.tsv",
        "v2_m3_cellanova_equivalence_check.tsv",
        "v2_m3_cellanova_scale_matched_ifn.tsv",
        "v2_m3_cellanova_eval_batch_identity.tsv",
        "v2_m3_cellanova_eval_heldout_controls.tsv",
        "v2_m3_cellanova_eval_expression_signatures.tsv",
        "v2_m3_cellanova_ms_gse137143_corroboration.tsv",
        "v2_m4_gsva_cross_cohort_concordance.tsv",
        "v2_m5_pathway_tf_synthesis.tsv",
        "v2_m6_ms_cross_modality_gene_replication.tsv",
        "v2_m6_exploratory_candidate_highlights.tsv",
        "v2_m6_ms_cross_modality_pathway_replication.tsv",
        "v2_m6_arhgef25_replication_check.tsv",
        "v2_m6_five_tier_evidence_synthesis.tsv",
        "v2_m6_covid_vs_ms_synthesis.tsv",
        "m3b_mapping_metrics.tsv",
        "m6_m3b_donor_uncertainty.tsv",
        "m6_m3b_other_pbmc_routing.tsv",
        "m3d_metaneighbor_auroc.tsv",
    ]
    for tbl in key_tables:
        p = REPO_ROOT / "results" / tbl
        if not p.exists():
            raise FileNotFoundError(f"Missing required summary table: {p}")
        collab_items.append((p, f"results/{tbl}"))

    with zipfile.ZipFile(collab_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for src, arc in collab_items:
            if not src.exists():
                raise FileNotFoundError(f"Missing required collaborator release artifact: {src}")
            zf.write(src, arcname=arc)

    with zipfile.ZipFile(figs_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(main_dir.glob("*")):
            if p.is_file() and p.suffix.lower() in (".pdf", ".svg", ".png"):
                zf.write(p, arcname=f"v2_main/{p.name}")
        for p in sorted(supp_dir.rglob("*")):
            if p.is_file() and p.suffix.lower() in (".pdf", ".svg", ".png"):
                rel = p.relative_to(supp_dir)
                zf.write(p, arcname=f"v2_supplementary/{rel}")

    sha_lines = []
    for f in (collab_zip, figs_zip, guide_path):
        sha_lines.append(f"{sha256_file(f)}  {f.name}")
    sha_path = RELEASE_DIR / "SHA256SUMS.txt"
    sha_path.write_text("\n".join(sha_lines) + "\n", encoding="utf-8")

    # Compact persistent backup copy under home archives if quota permits
    total_bytes = sum(f.stat().st_size for f in (collab_zip, figs_zip, guide_path, sha_path))
    usage = shutil.disk_usage(PERSISTENT_ARCHIVE.parent if PERSISTENT_ARCHIVE.parent.exists() else Path.home())
    if usage.free > total_bytes + 500 * 1024 * 1024:  # require >= 500 MB safety margin
        PERSISTENT_ARCHIVE.mkdir(parents=True, exist_ok=True)
        for f in (collab_zip, figs_zip, guide_path, sha_path):
            shutil.copy2(f, PERSISTENT_ARCHIVE / f.name)
        print(f"[v2_1_build_release] Backed up to {PERSISTENT_ARCHIVE} (free before copy: {usage.free / (1024**3):.2f} GB)")
    else:
        print(f"[v2_1_build_release] Skipped home archive copy due to limited free quota ({usage.free / (1024**2):.1f} MB)")

    print(f"[v2_1_build_release] Built {RELEASE_DIR}")
    for f in (collab_zip, figs_zip, guide_path, sha_path):
        print(f"  {f.name}: {f.stat().st_size:,} bytes")


if __name__ == "__main__":
    main()
