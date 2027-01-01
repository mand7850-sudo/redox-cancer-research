#!/usr/bin/env python3
"""Sensitivity Analysis 3: Within-TCGA Tumor vs. Adjacent Normal (Platform Confound).

Tests the peer-reviewer objection that TCGA and GTEx differ in library prep,
collection (post-mortem ischemia vs surgical resection), and batch, so tumor-vs-
normal differences in the pooled TCGA+GTEx comparison are partly technical.

Method:
  - Uses the cached 32-gene UCSC Xena Toil dataset and phenotype table, seed = 42.
  - Reports exact counts (n_tumor, n_normal_gtex, n_normal_tcga, n_matched_patients)
    for all 27 cohorts, explicitly documenting the 11 cohorts excluded for having
    fewer than 10 TCGA Solid Tissue Normal samples (without forcing them).
  - For all 16 qualifying cohorts (n_normal_tcga >= 10), re-runs the exact scoring
    pipeline using ONLY TCGA Solid Tissue Normal samples (normal_mode="tcga_adjacent_only").
  - Also performs a patient-paired check (within-patient tumor minus matched adjacent
    normal on 12-character TCGA patient barcode TCGA-XX-YYYY) for every cohort with
    >= 10 paired patients.
  - Compares within-TCGA rankings against pooled TCGA+GTEx rankings (both on the
    16-cohort common subset and against full 27-cohort ranks), including what happens
    to the Redox x TLR2 intersection (KIRC, HNSC, CESC, LUSC).

Does not modify any existing pipeline files. Fixed seed = 42.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from src.config import CLEARANCE_GENES, IRON_PRIMARY_SIGNS, MIN_NORMAL_SAMPLES, RANDOM_SEED, TUMOR_NORMAL_MAP
from src.data_loader import PRIMARY_TUMOR_TYPES, build_cohorts, load_expression_matrix, load_phenotype
from src.scoring import compute_sample_scores, summarize_cohorts

ANALYSIS_DIR = Path(__file__).resolve().parent
DATA_DIR = ANALYSIS_DIR / "data"
RESULTS_DIR = ANALYSIS_DIR / "results"
FOCUS_COHORTS = ("KIRC", "HNSC", "CESC", "LUSC")


def main() -> None:
    np.random.seed(RANDOM_SEED)

    expr = load_expression_matrix(DATA_DIR / "toil_32genes_rsem_tpm.tsv.gz")
    pheno = load_phenotype(
        DATA_DIR / "TcgaTargetGTEX_phenotype.txt.gz",
        DATA_DIR / "TCGA_GTEX_category.txt",
    )
    valid_samples = set(expr.index)
    ph = pheno[pheno["sample"].isin(valid_samples)].copy()
    ph["patient_id"] = ph["sample"].str.slice(0, 12)

    # 1. Inventory all 27 cohorts for TCGA adjacent normal & matched-patient counts
    count_rows = []
    paired_stats = {}
    for m in TUMOR_NORMAL_MAP:
        t_df = ph[
            (ph["_study"] == "TCGA")
            & (ph["primary disease or tissue"] == m.tcga_disease)
            & (ph["_sample_type"].isin(PRIMARY_TUMOR_TYPES))
        ]
        a_df = ph[
            (ph["_study"] == "TCGA")
            & (ph["primary disease or tissue"] == m.tcga_disease)
            & (ph["_sample_type"] == "Solid Tissue Normal")
        ]
        g_df = (
            ph[
                (ph["_study"] == "GTEX")
                & (ph["_sample_type"] == "Normal Tissue")
                & (ph["_primary_site"] == m.gtex_site)
            ]
            if m.gtex_site is not None
            else ph.iloc[0:0]
        )

        # Patient-level paired tumor & adjacent normal (deduplicate to first sample per patient deterministically)
        t_pat = t_df.sort_values("sample").drop_duplicates("patient_id").set_index("patient_id")["sample"]
        a_pat = a_df.sort_values("sample").drop_duplicates("patient_id").set_index("patient_id")["sample"]
        common_pats = sorted(set(t_pat.index) & set(a_pat.index))

        qualifies = (len(a_df) >= MIN_NORMAL_SAMPLES) and m.include_tcga_adjacent
        count_rows.append(
            {
                "tumor_code": m.code,
                "tcga_disease": m.tcga_disease,
                "n_tumor": len(t_df),
                "n_normal_gtex": len(g_df),
                "n_normal_tcga_adj": len(a_df),
                "n_matched_patients": len(common_pats),
                "qualifies_within_tcga_ge10": qualifies,
                "exclusion_reason": "" if qualifies else f"Only n={len(a_df)} TCGA Solid Tissue Normal (< {MIN_NORMAL_SAMPLES})",
            }
        )

        if len(common_pats) >= MIN_NORMAL_SAMPLES:
            t_mat = expr.loc[t_pat.loc[common_pats].tolist()].reset_index(drop=True)
            a_mat = expr.loc[a_pat.loc[common_pats].tolist()].reset_index(drop=True)
            diff = t_mat - a_mat
            paired_clear_def = (-diff[CLEARANCE_GENES]).mean(axis=1)
            paired_cat_def = -diff["CAT"]
            paired_iron = pd.concat([sgn * diff[g] for g, sgn in IRON_PRIMARY_SIGNS.items()], axis=1).mean(axis=1)
            paired_stats[m.code] = {
                "n_pairs": len(common_pats),
                "paired_clear_deficit_median": float(paired_clear_def.median()),
                "paired_cat_deficit_median": float(paired_cat_def.median()),
                "paired_iron_shift_median": float(paired_iron.median()),
            }

    counts_df = pd.DataFrame(count_rows).sort_values("n_normal_tcga_adj", ascending=False).reset_index(drop=True)
    counts_df.to_csv(RESULTS_DIR / "sensitivity_within_tcga_all27_counts.csv", index=False)

    # 2. Run baseline pooled vs within-TCGA adjacent-only
    cohorts_pooled = build_cohorts(expr, pheno, normal_mode="pooled")
    scores_pooled = compute_sample_scores(cohorts_pooled)
    sum_pooled = summarize_cohorts(cohorts_pooled, scores_pooled, seed=RANDOM_SEED)

    cohorts_adj = build_cohorts(expr, pheno, normal_mode="tcga_adjacent_only")
    scores_adj = compute_sample_scores(cohorts_adj)
    sum_adj = summarize_cohorts(cohorts_adj, scores_adj, seed=RANDOM_SEED)

    # Restrict pooled summary to the same 16 cohorts and compute 16-cohort relative ranks
    p16 = sum_pooled[sum_pooled["tumor_code"].isin(sum_adj["tumor_code"])].copy()
    p16["pooled_rank16_redox"] = p16["redox_median"].rank(ascending=False, method="min").astype(int)
    p16["pooled_rank16_clear"] = p16["clearance_deficit_median"].rank(ascending=False, method="min").astype(int)
    p16["pooled_rank16_tlr2"] = p16["tlr2_median"].rank(ascending=False, method="min").astype(int)

    merged = sum_adj.merge(
        p16[[
            "tumor_code", "rank_redox", "pooled_rank16_redox", "redox_median",
            "clearance_deficit_median", "pooled_rank16_clear", "cat_deficit_median",
            "iron_shift_median", "rank_tlr2", "pooled_rank16_tlr2", "n_normal_gtex",
        ]],
        on="tumor_code",
        suffixes=("_tcga_adj", "_pooled"),
    )
    merged["tcga_adj_rank_clear"] = merged["clearance_deficit_median_tcga_adj"].rank(ascending=False, method="min").astype(int)
    merged["rank16_shift_redox"] = merged["rank_redox_tcga_adj"] - merged["pooled_rank16_redox"]
    merged["rank16_shift_clear"] = merged["tcga_adj_rank_clear"] - merged["pooled_rank16_clear"]

    # Add patient-paired stats
    merged["n_matched_patients"] = merged["tumor_code"].map(lambda c: paired_stats.get(c, {}).get("n_pairs", 0))
    merged["paired_clear_deficit_median"] = merged["tumor_code"].map(lambda c: paired_stats.get(c, {}).get("paired_clear_deficit_median", float("nan")))
    merged["paired_cat_deficit_median"] = merged["tumor_code"].map(lambda c: paired_stats.get(c, {}).get("paired_cat_deficit_median", float("nan")))
    merged["paired_iron_shift_median"] = merged["tumor_code"].map(lambda c: paired_stats.get(c, {}).get("paired_iron_shift_median", float("nan")))

    merged = merged.sort_values("rank_redox_tcga_adj").reset_index(drop=True)
    merged.to_csv(RESULTS_DIR / "sensitivity_within_tcga_16cohorts.csv", index=False)

    # Correlations across the 16 cohorts
    sp_redox = stats.spearmanr(merged["redox_median_pooled"], merged["redox_median_tcga_adj"])
    sp_clear = stats.spearmanr(merged["clearance_deficit_median_pooled"], merged["clearance_deficit_median_tcga_adj"])
    sp_cat = stats.spearmanr(merged["cat_deficit_median_pooled"], merged["cat_deficit_median_tcga_adj"])
    sp_iron = stats.spearmanr(merged["iron_shift_median_pooled"], merged["iron_shift_median_tcga_adj"])
    paired_sub = merged.dropna(subset=["paired_clear_deficit_median"])
    sp_paired_clear = stats.spearmanr(paired_sub["clearance_deficit_median_tcga_adj"], paired_sub["paired_clear_deficit_median"])

    summary_json = {
        "random_seed": RANDOM_SEED,
        "n_qualifying_cohorts": int(len(merged)),
        "n_excluded_cohorts": int((~counts_df["qualifies_within_tcga_ge10"]).sum()),
        "excluded_cohorts": counts_df[~counts_df["qualifies_within_tcga_ge10"]][
            ["tumor_code", "n_tumor", "n_normal_gtex", "n_normal_tcga_adj"]
        ].to_dict(orient="records"),
        "spearman_pooled_vs_within_tcga_n16": {
            "redox_composite": {"rho": float(sp_redox.statistic), "p": float(sp_redox.pvalue)},
            "clearance_deficit": {"rho": float(sp_clear.statistic), "p": float(sp_clear.pvalue)},
            "cat_deficit": {"rho": float(sp_cat.statistic), "p": float(sp_cat.pvalue)},
            "iron_shift": {"rho": float(sp_iron.statistic), "p": float(sp_iron.pvalue)},
        },
        "spearman_unpaired_adj_vs_patient_paired_clear": {
            "n": int(len(paired_sub)),
            "rho": float(sp_paired_clear.statistic),
            "p": float(sp_paired_clear.pvalue),
        },
        "within_tcga_top_tertile_both_cohorts": merged[merged["in_top_tertile_both"]]["tumor_code"].tolist(),
        "within_tcga_upper_right_quadrant_cohorts": merged[merged["in_upper_right_quadrant"]]["tumor_code"].tolist(),
    }
    (RESULTS_DIR / "sensitivity_within_tcga_summary.json").write_text(json.dumps(summary_json, indent=2) + "\n")

    print("=== WITHIN-TCGA (PLATFORM CONFOUND) SUMMARY ===")
    print(f"Qualifying cohorts (n_normal_tcga >= 10): {len(merged)} / 27")
    print(f"Excluded cohorts (< 10 TCGA adjacent normals): {(~counts_df['qualifies_within_tcga_ge10']).sum()} / 27")
    print("Excluded list:", counts_df[~counts_df["qualifies_within_tcga_ge10"]][["tumor_code", "n_normal_tcga_adj"]].to_dict(orient="records"))
    print(f"Spearman pooled vs within-TCGA (n=16): redox rho={sp_redox.statistic:.3f} (p={sp_redox.pvalue:.3e}), clearance rho={sp_clear.statistic:.3f} (p={sp_clear.pvalue:.3e}), CAT rho={sp_cat.statistic:.3f}, iron rho={sp_iron.statistic:.3f}")
    print(f"Spearman within-TCGA unpaired vs patient-paired clearance (n={len(paired_sub)}): rho={sp_paired_clear.statistic:.3f}")
    print(f"Within-TCGA top-tertile-both (Redox x TLR2): {summary_json['within_tcga_top_tertile_both_cohorts']}")
    print(f"Within-TCGA upper-right quadrant:            {summary_json['within_tcga_upper_right_quadrant_cohorts']}")

    print("\n--- 16 Qualifying Cohorts (sorted by within-TCGA redox rank) ---")
    cols = [
        "tumor_code", "n_tumor", "n_normal_tcga", "n_matched_patients",
        "rank_redox_tcga_adj", "pooled_rank16_redox", "rank_redox_pooled", "rank16_shift_redox",
        "redox_median_tcga_adj", "clearance_deficit_median_tcga_adj", "paired_clear_deficit_median",
        "cat_deficit_median_tcga_adj", "rank_tlr2_tcga_adj", "in_top_tertile_both", "in_upper_right_quadrant",
    ]
    print(merged[cols].to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
