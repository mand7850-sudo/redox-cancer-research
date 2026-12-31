"""Load and validate UCSC Xena Toil harmonized TCGA + GTEx expression and phenotype data."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Literal

import pandas as pd

from .config import ALL_GENES, MIN_NORMAL_SAMPLES, TUMOR_NORMAL_MAP, TumorMapping

NormalMode = Literal["pooled", "gtex_only", "tcga_adjacent_only"]

PRIMARY_TUMOR_TYPES = {
    "Primary Tumor",
    "Primary Blood Derived Cancer - Peripheral Blood",
}


@dataclass
class CohortData:
    mapping: TumorMapping
    tumor_expr: pd.DataFrame   # samples x genes (log2(tpm + 0.001))
    normal_expr: pd.DataFrame  # samples x genes (log2(tpm + 0.001))
    n_normal_gtex: int
    n_normal_tcga: int


def load_expression_matrix(expr_path: Path) -> pd.DataFrame:
    """Load the 32-gene RSEM TPM matrix and return samples x genes DataFrame."""
    raw = pd.read_csv(expr_path, sep="\t")
    if "gene" not in raw.columns:
        raise ValueError("Expression file missing 'gene' column")
    missing = sorted(set(ALL_GENES) - set(raw["gene"]))
    if missing:
        raise ValueError(f"Expression matrix missing required genes: {missing}")

    expr = raw.drop(columns=["ensembl_id"], errors="ignore").set_index("gene").T
    expr = expr[ALL_GENES].apply(pd.to_numeric, errors="coerce")
    expr.index.name = "sample"
    return expr


def load_phenotype(pheno_path: Path, category_path: Path | None = None) -> pd.DataFrame:
    """Load UCSC Xena Toil phenotype table and optionally merge TCGA_GTEX_category."""
    pheno = pd.read_csv(pheno_path, sep="\t", encoding="latin1")
    required = {"sample", "primary disease or tissue", "_primary_site", "_sample_type", "_study"}
    missing = required - set(pheno.columns)
    if missing:
        raise ValueError(f"Phenotype file missing columns: {missing}")
    if category_path is not None and category_path.exists():
        cat = pd.read_csv(category_path, sep="\t")
        pheno = pheno.merge(cat, on="sample", how="left")
    return pheno


def build_cohorts(
    expr: pd.DataFrame,
    pheno: pd.DataFrame,
    normal_mode: NormalMode = "pooled",
    min_normal: int = MIN_NORMAL_SAMPLES,
    mappings: List[TumorMapping] = TUMOR_NORMAL_MAP,
) -> Dict[str, CohortData]:
    """Assemble matched tumor vs. normal expression DataFrames per TCGA tumor type."""
    valid_samples = set(expr.index)
    ph = pheno[pheno["sample"].isin(valid_samples)].copy()

    cohorts: Dict[str, CohortData] = {}
    for m in mappings:
        t_mask = (
            (ph["_study"] == "TCGA")
            & (ph["primary disease or tissue"] == m.tcga_disease)
            & (ph["_sample_type"].isin(PRIMARY_TUMOR_TYPES))
        )
        t_samples = ph.loc[t_mask, "sample"].tolist()

        gtex_samples: List[str] = []
        if normal_mode in ("pooled", "gtex_only") and m.gtex_site is not None:
            g_mask = (
                (ph["_study"] == "GTEX")
                & (ph["_sample_type"] == "Normal Tissue")
                & (ph["_primary_site"] == m.gtex_site)
            )
            gtex_samples = ph.loc[g_mask, "sample"].tolist()

        tcga_adj_samples: List[str] = []
        if normal_mode in ("pooled", "tcga_adjacent_only") and m.include_tcga_adjacent:
            a_mask = (
                (ph["_study"] == "TCGA")
                & (ph["primary disease or tissue"] == m.tcga_disease)
                & (ph["_sample_type"] == "Solid Tissue Normal")
            )
            tcga_adj_samples = ph.loc[a_mask, "sample"].tolist()

        n_samples = gtex_samples + tcga_adj_samples
        if len(t_samples) == 0 or len(n_samples) < min_normal:
            continue

        cohorts[m.code] = CohortData(
            mapping=m,
            tumor_expr=expr.loc[t_samples].dropna(how="any"),
            normal_expr=expr.loc[n_samples].dropna(how="any"),
            n_normal_gtex=len(gtex_samples),
            n_normal_tcga=len(tcga_adj_samples),
        )

    return cohorts
