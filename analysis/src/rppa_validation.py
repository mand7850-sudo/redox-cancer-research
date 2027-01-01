"""TCGA Pan-Cancer RPPA protein-level validation for the 32-gene MARNOX redox panel.

Quantifies antibody coverage of the 32-gene MARNOX panel in UCSC Xena PanCanAtlas
TCGA-RPPA-pancan-clean.xena (Synapse syn4216793.3; 258 antibodies, 7,744 TCGA samples),
and evaluates sample-level and cohort-level mRNA-vs-protein concordance for all covered genes.

Crucial methodological notes:
  - PanCanAtlas RPPA covers primary tumors only (no GTEx normal tissues), so it can test
    absolute tumor mRNA vs. absolute tumor protein abundance, not tumor-vs-normal ratios.
  - Only 5 of 32 MARNOX genes (15.6%) and 3 of 17 primary composite index genes (17.6%)
    have antibody coverage: PRDX1, G6PD, TFRC (full coverage), plus NRF2 (NFE2L2) and
    KEAP1 (sparse coverage: 629/7,744 samples). Catalase (CAT), PRDX2-6, GPX1-4, TXN,
    TXNRD1, STEAP3, SLC40A1, and TLR2 are absent.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .config import ALL_GENES, CLEARANCE_GENES, GENE_GROUPS, IRON_PRIMARY_SIGNS
from .data_loader import CohortData

RPPA_XENA_HUB = "https://pancanatlas.xenahubs.net"
RPPA_XENA_DATASET = "TCGA-RPPA-pancan-clean.xena"

# Exact verified mapping from MARNOX gene symbol -> TCGA-RPPA-pancan-clean.xena antibody name
RPPA_GENE_TO_ANTIBODY: Dict[str, str] = {
    "PRDX1": "PRDX1",
    "G6PD": "G6PD",
    "TFRC": "TFRC",
    "NFE2L2": "NRF2",
    "KEAP1": "KEAP1",
}

PRIMARY_INDEX_GENES = set(CLEARANCE_GENES) | set(IRON_PRIMARY_SIGNS.keys())


def build_rppa_coverage_table() -> pd.DataFrame:
    """Return a 32-row table documenting RPPA coverage for every MARNOX panel gene."""
    rows = []
    for gene in ALL_GENES:
        ab = RPPA_GENE_TO_ANTIBODY.get(gene)
        rows.append(
            {
                "gene": gene,
                "gene_group": GENE_GROUPS[gene],
                "in_primary_redox_index": gene in PRIMARY_INDEX_GENES,
                "rppa_covered": ab is not None,
                "rppa_antibody": ab if ab is not None else "",
            }
        )
    return pd.DataFrame(rows)


def fetch_or_load_rppa_matrix(cache_path: Path) -> pd.DataFrame:
    """Load cached 5-protein RPPA matrix (samples x gene_symbols) or fetch from UCSC Xena."""
    if cache_path.exists():
        df = pd.read_csv(cache_path, sep="	", index_col="sample")
        return df.apply(pd.to_numeric, errors="coerce")

    import xenaPython as xena

    samples = xena.dataset_samples(RPPA_XENA_HUB, RPPA_XENA_DATASET, None)
    genes = list(RPPA_GENE_TO_ANTIBODY.keys())
    antibodies = [RPPA_GENE_TO_ANTIBODY[g] for g in genes]
    rows = xena.dataset_fetch(RPPA_XENA_HUB, RPPA_XENA_DATASET, samples, antibodies)

    data = {g: pd.to_numeric(pd.Series(vals, index=samples), errors="coerce") for g, vals in zip(genes, rows)}
    df = pd.DataFrame(data, index=samples)
    df.index.name = "sample"
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(cache_path, sep="	", compression="gzip" if cache_path.name.endswith(".gz") else None)
    return df


def evaluate_rppa_concordance(
    cohorts: Dict[str, CohortData],
    rppa_df: pd.DataFrame,
    baseline_summary: pd.DataFrame,
    min_cohort_samples: int = 10,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, object]]:
    """Compare Toil tumor mRNA against TCGA-RPPA protein abundance at sample and cohort levels.

    Returns:
      - gene_concordance_df: per-protein sample-level and cohort-level Spearman/Pearson metrics
      - cohort_rppa_df: per-cohort mRNA and RPPA medians, ranks, and rank disagreements
      - summary_meta: structured summary dictionary including sparsity and proxy-index comparison
    """
    genes = list(RPPA_GENE_TO_ANTIBODY.keys())

    # Assemble matched primary tumor samples across all 27 cohorts
    sample_rows = []
    for code in sorted(cohorts.keys()):
        c = cohorts[code]
        shared = c.tumor_expr.index.intersection(rppa_df.index)
        if len(shared) == 0:
            continue
        sub = pd.DataFrame({"sample": shared, "tumor_code": code})
        for g in genes:
            sub[f"mrna_{g}"] = c.tumor_expr.loc[shared, g].to_numpy(dtype=float)
            sub[f"rppa_{g}"] = rppa_df.loc[shared, g].to_numpy(dtype=float)
        sample_rows.append(sub)

    matched = pd.concat(sample_rows, ignore_index=True)

    # Per-cohort medians and sample counts
    cohort_rows = []
    for code in sorted(cohorts.keys()):
        sub = matched[matched["tumor_code"] == code]
        row: Dict[str, object] = {
            "tumor_code": code,
            "n_toil_tumor": len(cohorts[code].tumor_expr),
            "n_rppa_matched": len(sub),
        }
        for g in genes:
            valid = sub[[f"mrna_{g}", f"rppa_{g}"]].dropna()
            row[f"n_valid_{g}"] = len(valid)
            if len(valid) >= min_cohort_samples:
                row[f"mrna_med_{g}"] = float(valid[f"mrna_{g}"].median())
                row[f"rppa_med_{g}"] = float(valid[f"rppa_{g}"].median())
                rho_w, p_w = stats.spearmanr(valid[f"mrna_{g}"], valid[f"rppa_{g}"])
                row[f"within_cohort_rho_{g}"] = float(rho_w)
                row[f"within_cohort_p_{g}"] = float(p_w)
            else:
                row[f"mrna_med_{g}"] = np.nan
                row[f"rppa_med_{g}"] = np.nan
                row[f"within_cohort_rho_{g}"] = np.nan
                row[f"within_cohort_p_{g}"] = np.nan
        cohort_rows.append(row)

    cohort_df = pd.DataFrame(cohort_rows)
    cohort_df = cohort_df.merge(
        baseline_summary[["tumor_code", "redox_expression_index_median", "rank_redox_index"]],
        on="tumor_code",
        how="left",
    )

    # Per-protein concordance summary (sample-level & cohort-level)
    gene_rows = []
    for g in genes:
        ab = RPPA_GENE_TO_ANTIBODY[g]
        valid_s = matched[[f"mrna_{g}", f"rppa_{g}"]].dropna()
        s_rho, s_p = stats.spearmanr(valid_s[f"mrna_{g}"], valid_s[f"rppa_{g}"]) if len(valid_s) >= 3 else (np.nan, np.nan)
        s_r, s_rp = stats.pearsonr(valid_s[f"mrna_{g}"], valid_s[f"rppa_{g}"]) if len(valid_s) >= 3 else (np.nan, np.nan)

        valid_c = cohort_df[["tumor_code", f"mrna_med_{g}", f"rppa_med_{g}"]].dropna()
        n_c = len(valid_c)
        if n_c >= 3:
            c_rho, c_p = stats.spearmanr(valid_c[f"mrna_med_{g}"], valid_c[f"rppa_med_{g}"])
            c_r, c_rp = stats.pearsonr(valid_c[f"mrna_med_{g}"], valid_c[f"rppa_med_{g}"])
            # Compute cohort rank shifts (rank 1 = highest expression/protein)
            mrna_rk = stats.rankdata(-valid_c[f"mrna_med_{g}"].to_numpy(), method="min")
            rppa_rk = stats.rankdata(-valid_c[f"rppa_med_{g}"].to_numpy(), method="min")
            diff = rppa_rk - mrna_rk
            cohort_df.loc[valid_c.index, f"rank_mrna_{g}"] = mrna_rk
            cohort_df.loc[valid_c.index, f"rank_rppa_{g}"] = rppa_rk
            cohort_df.loc[valid_c.index, f"rank_diff_rppa_minus_mrna_{g}"] = diff
            worst_idx = np.argsort(-np.abs(diff))[:5]
            biggest_disagreements = [
                f"{valid_c.iloc[j]['tumor_code']} (mRNA #{int(mrna_rk[j])} vs RPPA #{int(rppa_rk[j])}, diff={int(diff[j]):+d})"
                for j in worst_idx
            ]
        else:
            c_rho, c_p, c_r, c_rp = np.nan, np.nan, np.nan, np.nan
            biggest_disagreements = []

        # Median within-cohort Spearman rho across cohorts with >= min_cohort_samples
        within_vals = cohort_df[f"within_cohort_rho_{g}"].dropna()
        gene_rows.append(
            {
                "gene": g,
                "rppa_antibody": ab,
                "gene_group": GENE_GROUPS[g],
                "in_primary_redox_index": g in PRIMARY_INDEX_GENES,
                "n_matched_samples": int(len(valid_s)),
                "n_cohorts_with_ge10": int(n_c),
                "sample_spearman_rho": float(s_rho),
                "sample_spearman_p": float(s_p),
                "sample_pearson_r": float(s_r),
                "sample_pearson_p": float(s_rp),
                "median_within_cohort_rho": float(within_vals.median()) if len(within_vals) else np.nan,
                "cohort_median_spearman_rho": float(c_rho),
                "cohort_median_spearman_p": float(c_p),
                "cohort_median_pearson_r": float(c_r),
                "top_cohort_rank_disagreements": "; ".join(biggest_disagreements),
            }
        )

    gene_df = pd.DataFrame(gene_rows)

    # Partial 3-protein absolute proxy index: 0.5 * Z(-mean(PRDX1, G6PD)) + 0.5 * Z(+TFRC)
    # Computed on matched primary tumor samples with non-null PRDX1, G6PD, TFRC
    core3 = matched[["tumor_code", "mrna_PRDX1", "mrna_G6PD", "mrna_TFRC", "rppa_PRDX1", "rppa_G6PD", "rppa_TFRC"]].dropna().copy()
    def _z(s: pd.Series) -> pd.Series:
        sd = float(s.std(ddof=0))
        return (s - float(s.mean())) / sd if sd > 0 else pd.Series(0.0, index=s.index)

    core3["mrna_3gene_abs_proxy"] = (
        0.5 * _z(-0.5 * (core3["mrna_PRDX1"] + core3["mrna_G6PD"])) + 0.5 * _z(core3["mrna_TFRC"])
    )
    core3["rppa_3prot_abs_proxy"] = (
        0.5 * _z(-0.5 * (core3["rppa_PRDX1"] + core3["rppa_G6PD"])) + 0.5 * _z(core3["rppa_TFRC"])
    )

    proxy_c = core3.groupby("tumor_code").agg(
        n_core3=("mrna_3gene_abs_proxy", "size"),
        mrna_3gene_abs_med=("mrna_3gene_abs_proxy", "median"),
        rppa_3prot_abs_med=("rppa_3prot_abs_proxy", "median"),
    ).reset_index()
    proxy_c = proxy_c[proxy_c["n_core3"] >= min_cohort_samples].copy()
    proxy_c["rank_mrna_3gene_abs"] = stats.rankdata(-proxy_c["mrna_3gene_abs_med"], method="min").astype(int)
    proxy_c["rank_rppa_3prot_abs"] = stats.rankdata(-proxy_c["rppa_3prot_abs_med"], method="min").astype(int)
    proxy_c["rank_diff_3prot_minus_3mrna"] = proxy_c["rank_rppa_3prot_abs"] - proxy_c["rank_mrna_3gene_abs"]

    cohort_df = cohort_df.merge(
        proxy_c[["tumor_code", "mrna_3gene_abs_med", "rppa_3prot_abs_med", "rank_mrna_3gene_abs", "rank_rppa_3prot_abs", "rank_diff_3prot_minus_3mrna"]],
        on="tumor_code",
        how="left",
    )

    proxy_valid = cohort_df.dropna(subset=["mrna_3gene_abs_med", "rppa_3prot_abs_med", "redox_expression_index_median"])
    rho_3m_3p, p_3m_3p = stats.spearmanr(proxy_valid["mrna_3gene_abs_med"], proxy_valid["rppa_3prot_abs_med"])
    rho_full_3p, p_full_3p = stats.spearmanr(proxy_valid["redox_expression_index_median"], proxy_valid["rppa_3prot_abs_med"])
    rho_full_3m, p_full_3m = stats.spearmanr(proxy_valid["redox_expression_index_median"], proxy_valid["mrna_3gene_abs_med"])

    summary_meta: Dict[str, object] = {
        "rppa_dataset": RPPA_XENA_DATASET,
        "rppa_hub": RPPA_XENA_HUB,
        "total_panel_genes": len(ALL_GENES),
        "covered_panel_genes": len(RPPA_GENE_TO_ANTIBODY),
        "panel_coverage_pct": float(100.0 * len(RPPA_GENE_TO_ANTIBODY) / len(ALL_GENES)),
        "primary_index_genes_total": len(PRIMARY_INDEX_GENES),
        "primary_index_genes_covered": len(PRIMARY_INDEX_GENES & set(RPPA_GENE_TO_ANTIBODY.keys())),
        "primary_index_coverage_pct": float(
            100.0 * len(PRIMARY_INDEX_GENES & set(RPPA_GENE_TO_ANTIBODY.keys())) / len(PRIMARY_INDEX_GENES)
        ),
        "missing_critical_genes": ["CAT", "PRDX2", "PRDX3", "PRDX4", "PRDX5", "PRDX6", "GPX1", "GPX2", "GPX3", "GPX4", "TXN", "TXNRD1", "STEAP3", "SLC40A1", "TLR2"],
        "n_matched_primary_tumors": int(len(matched)),
        "n_cohorts_with_ge10_core3_rppa": int(len(proxy_valid)),
        "cohorts_missing_rppa": sorted(set(cohorts.keys()) - set(proxy_valid["tumor_code"])),
        "proxy_3gene_mrna_vs_3prot_rppa_spearman": {"n": int(len(proxy_valid)), "rho": float(rho_3m_3p), "pvalue": float(p_3m_3p)},
        "baseline_17gene_index_vs_3prot_rppa_spearman": {"n": int(len(proxy_valid)), "rho": float(rho_full_3p), "pvalue": float(p_full_3p)},
        "baseline_17gene_index_vs_3gene_mrna_spearman": {"n": int(len(proxy_valid)), "rho": float(rho_full_3m), "pvalue": float(p_full_3m)},
    }

    return gene_df, cohort_df.sort_values("rank_redox_index").reset_index(drop=True), summary_meta
