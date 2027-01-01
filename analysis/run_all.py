#!/usr/bin/env python3
"""Single deterministic entry point for the Project MARNOX computational characterization.

Reproduces everything end-to-end:
  1. Downloads (or verifies checksums of) harmonized UCSC Xena Toil TCGA + GTEx data.
  2. Computes per-gene tumor-vs-normal differential expression for all 32 genes across 27 cohorts.
  3. Computes per-sample and cohort-level Predicted Redox Window scores, dispersion, and TLR2 overlap.
  4. Runs sensitivity checks (GTEx-only normal, TCGA-adjacent-only normal, CAT-weighted, ferritin-included).
  5. Writes tabular outputs to results/ and publication-quality PNG + SVG figures to figures/.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from scipy import stats

from src.config import EXCLUDED_TUMORS, RANDOM_SEED
from src.data_loader import build_cohorts, load_expression_matrix, load_phenotype
from src.download_data import DATA_DIR, main as download_main
from src.plotting import plot_gene_heatmap, plot_redox_ranking, plot_redox_vs_tlr2
from src.scoring import compute_differential_expression, compute_sample_scores, summarize_cohorts

ANALYSIS_DIR = Path(__file__).resolve().parent
RESULTS_DIR = ANALYSIS_DIR / "results"
FIGURES_DIR = ANALYSIS_DIR / "figures"


def run_pipeline(force_download: bool = False) -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Data acquisition & checksum manifest
    download_main(force=force_download)

    # 2. Load data
    expr = load_expression_matrix(DATA_DIR / "toil_32genes_rsem_tpm.tsv.gz")
    pheno = load_phenotype(
        DATA_DIR / "TcgaTargetGTEX_phenotype.txt.gz",
        DATA_DIR / "TCGA_GTEX_category.txt",
    )

    # 3. Primary analysis (pooled GTEx + TCGA adjacent normal)
    cohorts = build_cohorts(expr, pheno, normal_mode="pooled")
    de_df = compute_differential_expression(cohorts)
    sample_scores = compute_sample_scores(cohorts)
    summary = summarize_cohorts(cohorts, sample_scores, seed=RANDOM_SEED)

    de_df.to_csv(RESULTS_DIR / "differential_expression_32genes.csv", index=False)
    summary.to_csv(RESULTS_DIR / "cohort_summary.csv", index=False)

    # 4. Sensitivity analyses
    gtex_cohorts = build_cohorts(expr, pheno, normal_mode="gtex_only")
    gtex_summary = summarize_cohorts(
        gtex_cohorts, compute_sample_scores(gtex_cohorts), seed=RANDOM_SEED
    )
    gtex_summary.to_csv(RESULTS_DIR / "sensitivity_gtex_only.csv", index=False)

    adj_cohorts = build_cohorts(expr, pheno, normal_mode="tcga_adjacent_only")
    adj_summary = summarize_cohorts(
        adj_cohorts, compute_sample_scores(adj_cohorts), seed=RANDOM_SEED
    )
    adj_summary.to_csv(RESULTS_DIR / "sensitivity_tcga_adjacent.csv", index=False)

    m_gtex = summary.merge(gtex_summary, on="tumor_code", suffixes=("_pooled", "_gtex"))
    r_gtex, p_gtex = stats.spearmanr(m_gtex["redox_median_pooled"], m_gtex["redox_median_gtex"])

    m_adj = summary.merge(adj_summary, on="tumor_code", suffixes=("_pooled", "_adj"))
    r_adj, p_adj = stats.spearmanr(m_adj["redox_median_pooled"], m_adj["redox_median_adj"])

    r_cat, p_cat = stats.spearmanr(summary["redox_median"], summary["redox_cat_weighted_median"])
    r_fer, p_fer = stats.spearmanr(summary["redox_median"], summary["redox_with_ferritin_median"])

    sensitivity_meta = {
        "random_seed": RANDOM_SEED,
        "n_primary_cohorts": len(summary),
        "n_primary_tumor_samples": int(summary["n_tumor"].sum()),
        "excluded_cohorts": EXCLUDED_TUMORS,
        "cohort_median_cutoffs": {
            "redox_median": float(summary["redox_median"].median()),
            "tlr2_median": float(summary["tlr2_median"].median()),
            "redox_top_tertile": float(summary["redox_median"].quantile(2.0 / 3.0)),
            "tlr2_top_tertile": float(summary["tlr2_median"].quantile(2.0 / 3.0)),
        },
        "spearman_sensitivity": {
            "pooled_vs_gtex_only": {"n": len(m_gtex), "rho": float(r_gtex), "pvalue": float(p_gtex)},
            "pooled_vs_tcga_adjacent_only": {"n": len(m_adj), "rho": float(r_adj), "pvalue": float(p_adj)},
            "primary_vs_cat_weighted": {"n": len(summary), "rho": float(r_cat), "pvalue": float(p_cat)},
            "primary_vs_with_ferritin": {"n": len(summary), "rho": float(r_fer), "pvalue": float(p_fer)},
        },
    }
    (RESULTS_DIR / "sensitivity_summary.json").write_text(
        json.dumps(sensitivity_meta, indent=2) + "\n"
    )

    # 5. Figures (PNG + SVG)
    f1 = plot_redox_ranking(summary, FIGURES_DIR / "fig1_redox_window_ranking")
    f2 = plot_gene_heatmap(de_df, summary, FIGURES_DIR / "fig2_gene_heatmap")
    f3 = plot_redox_vs_tlr2(summary, FIGURES_DIR / "fig3_redox_vs_tlr2_overlap")

    print("Pipeline complete.")
    print(f"  Cohorts analyzed: {len(summary)} ({int(summary['n_tumor'].sum())} primary tumor samples)")
    print(f"  Results written to: {RESULTS_DIR}")
    print(f"  Figures written:")
    for pair in (f1, f2, f3):
        print(f"    - {pair[0].name}, {pair[1].name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run Project MARNOX TCGA+GTEx characterization.")
    parser.add_argument("--force-download", action="store_true", help="Re-download raw files from UCSC Xena.")
    args = parser.parse_args()
    run_pipeline(force_download=args.force_download)
