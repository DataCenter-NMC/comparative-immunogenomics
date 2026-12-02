"""Canonical 6-population + Other_PBMC cell-type harmonizer and marker dictionary."""

from __future__ import annotations

CANONICAL_MAJOR_POPULATIONS = [
    "CD4_T",
    "CD8_T",
    "B",
    "NK",
    "Classical_Mono",
    "Nonclassical_Mono",
]

CANONICAL_ALL_PBMC = CANONICAL_MAJOR_POPULATIONS + ["Other_PBMC"]

# Canonical markers verified in M2
CANONICAL_MARKERS: dict[str, list[str]] = {
    "CD4_T": ["CD3D", "CD3E", "CD4", "IL7R", "CCR7"],
    "CD8_T": ["CD3D", "CD3E", "CD8A", "CD8B", "GZMK"],
    "B": ["MS4A1", "CD79A", "CD79B", "CD19"],
    "NK": ["NKG7", "GNLY", "NCAM1", "KLRD1", "PRF1"],
    "Classical_Mono": ["CD14", "LYZ", "S100A8", "S100A9", "VCAN"],
    "Nonclassical_Mono": ["FCGR3A", "MS4A7", "LST1", "LILRB2"],
}

# Verified data-driven mapping for Kaufmann et al. (GSE144744) cluster_names
MS_CLUSTER_TO_CANONICAL: dict[str, str] = {
    "T02": "CD4_T",
    "T06": "CD4_T",
    "T07": "CD4_T",
    "T09": "CD4_T",
    "T10": "CD4_T",
    "T01": "CD8_T",
    "T03": "CD8_T",
    "T04": "CD8_T",
    "T05": "CD8_T",
    "T08": "CD8_T",
    "T11": "CD8_T",
    "B01": "B",
    "NK01": "NK",
    "NK02": "NK",
    "M01": "Classical_Mono",
    "M02": "Classical_Mono",
    "M04": "Classical_Mono",
    "M05": "Classical_Mono",
    "M06": "Classical_Mono",
    "M07": "Classical_Mono",
    "M03": "Nonclassical_Mono",
    "CDC01": "Other_PBMC",
    "PDC01": "Other_PBMC",
    "PLC01": "Other_PBMC",
    "PT01": "Excluded_NonPBMC",
}


def harmonize_covid_label(label: str) -> str:
    """
    Map Stephenson et al. (E-MTAB-10026) full_clustering annotations into the
    6 canonical immune populations, Other_PBMC, or Excluded_NonPBMC.
    """
    if label is None:
        return "Excluded_NonPBMC"
    s = str(label).strip()
    sl = s.lower()

    if sl in {"", "na", "nan", "none", "unassigned", "unknown"}:
        return "Excluded_NonPBMC"
    if any(k in sl for k in ["platelet", "rbc", "erythro", "doublet", "b_malignant"]):
        return "Excluded_NonPBMC"

    if sl == "treg" or sl.startswith("cd4.") or sl.startswith("cd4_") or sl in {"cd4", "cd4 t", "cd4_t"}:
        return "CD4_T"
    if sl.startswith("cd8.") or sl.startswith("cd8_") or sl in {"cd8", "cd8 t", "cd8_t"}:
        return "CD8_T"
    if sl in {"b", "b_cell", "b cell", "b cells"} or sl.startswith("b_"):
        return "B"
    if sl in {"nk", "nk_cell", "nk cell"} or sl.startswith("nk_") or sl.startswith("nk ") or "natural killer" in sl:
        return "NK"
    if sl in {"cd14_mono", "cd83_cd14_mono"} or ("cd14" in sl and "mono" in sl) or ("classical" in sl and "non" not in sl):
        return "Classical_Mono"
    if sl in {"cd16_mono", "c1_cd16_mono"} or "cd16" in sl or "non-classical" in sl or "nonclassical" in sl:
        return "Nonclassical_Mono"

    return "Other_PBMC"


def harmonize_ms_label(label: str) -> str:
    """
    Map Kaufmann et al. (GSE144744) cluster_names / basictype annotations into the
    6 canonical immune populations, Other_PBMC, or Excluded_NonPBMC.
    """
    if label is None:
        return "Excluded_NonPBMC"
    s = str(label).strip()
    if s in MS_CLUSTER_TO_CANONICAL:
        return MS_CLUSTER_TO_CANONICAL[s]
    if ":" in s:
        tail = s.split(":")[-1].strip()
        if tail in MS_CLUSTER_TO_CANONICAL:
            return MS_CLUSTER_TO_CANONICAL[tail]

    sl = s.lower()
    if sl in {"", "na", "nan", "none", "unassigned", "unknown"}:
        return "Excluded_NonPBMC"
    if any(k in sl for k in ["platelet", "megakaryo", "rbc", "erythro", "doublet", "multiplet", "low_qc", "low qc"]):
        return "Excluded_NonPBMC"

    if "cd4" in sl:
        return "CD4_T"
    if "cd8" in sl:
        return "CD8_T"
    if sl in {"b", "b_cell", "b cell", "b cells", "b_cells"} or sl.startswith("b_"):
        return "B"
    if sl in {"nk", "nk_cells"} or sl.startswith("nk ") or sl.startswith("nk_") or "natural killer" in sl:
        return "NK"
    if ("cd14" in sl or "classical" in sl) and "non" not in sl:
        return "Classical_Mono"
    if "cd16" in sl or "non-classical" in sl or "nonclassical" in sl or "nc_mono" in sl:
        return "Nonclassical_Mono"
    return "Other_PBMC"


def map_author_cell_type(label: str, dataset: str = "covid") -> str:
    """Deterministic dispatcher mapping author cell-type labels to canonical populations."""
    ds = str(dataset).lower()
    if "ms" in ds or "144744" in ds:
        return harmonize_ms_label(label)
    return harmonize_covid_label(label)


def canonicalize_cell_type(label: str, dataset: str = "covid") -> str:
    """Alias for map_author_cell_type."""
    return map_author_cell_type(label, dataset=dataset)
