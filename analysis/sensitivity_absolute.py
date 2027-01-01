#!/usr/bin/env python3
"""Sensitivity Analysis 2: Absolute Tumor Clearance Expression vs. Tumor-to-Normal Ratio.

Tests the peer-reviewer objection that KIRC (and other top cohorts) may rank high
on the redox clearance deficit only because normal kidney has among the highest
catalase / peroxide-clearance expression in the human body, making a tumor-minus-
normal difference look dramatic even if the tumor's own absolute clearance capacity
is unremarkable.

Method:
  - Uses the cached 32-gene UCSC Xena Toil dataset (log2(TPM + 0.001)), seed = 42.
  - Reports absolute normal-tissue expression (median log2(TPM+0.001) and linear
    TPM) for CAT and the 14-gene CLEARANCE_GENES module across all 27 cohorts so
    the tissue baseline is fully visible.
  - Re-ranks all 27 cohorts on:
      1. Absolute tumor 14-gene clearance mean (lowest expression = rank #1)
      2. Absolute tumor CAT expression alone (lowest expression = rank #1)
      3. Absolute tumor composite (Z(-abs_clearance) + Z(abs_iron), no normal subtraction)
    and compares directly against:
      4. Baseline ratio-based 14-gene clearance deficit (rank #1 = largest drop vs normal)
      5. Baseline ratio-based CAT deficit
      6. Baseline composite redox window score (rank_redox)

Does not modify any existing pipeline files. Fixed seed = 42.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from src.config import CLEARANCE_GENES, IRON_PRIMARY_SIGNS, RANDOM_SEED
from src.data_loader import build_cohorts, load_expression_matrix, load_phenotype
from src.scoring import compute_sample_scores, summarize_cohorts

ANALYSIS_DIR = Path(__file__).resolve().parent
DATA_DIR = ANALYSIS_DIR / "data"
RESULTS_DIR = ANALYSIS_DIR / "results"
FOCUS_COHORTS = ("KIRC", "HNSC", "CESC", "LUSC")


def _z(s: pd.Series) -> pd.Series:
    sd = float(s.std(ddof=0))
    return pd.Series(0.0, index=s.index) if sd == 0 else (s - float(s.mean())) / sd


def _lin_tpm(log2_val: float) -> float:
    return max(0.0, float(2.0 ** log2_val - 0.001))


def main() -> None:
    np.random.seed(RANDOM_SEED)

    expr = load_expression_matrix(DATA_DIR / "toil_32genes_rsem_tpm.tsv.gz")
    pheno = load_phenotype(
        DATA_DIR / "TcgaTargetGTEX_phenotype.txt.gz",
        DATA_DIR / "TCGA_GTEX_category.txt",
    )
    cohorts = build_cohorts(expr, pheno, normal_mode="pooled")
    sample_scores = compute_sample_scores(cohorts)
    baseline = summarize_cohorts(cohorts, sample_scores, seed=RANDOM_SEED)
    base_idx = baseline.set_index("tumor_code")

    # Compute sample-level absolute tumor clearance & absolute iron scores (no normal subtraction)
    frames = []
    normal_rows = []
    for code, c in cohorts.items():
        t = c.tumor_expr
        n = c.normal_expr

        t_clear_mean = t[CLEARANCE_GENES].mean(axis=1)
        t_cat = t["CAT"]
        t_iron = pd.concat(
            [sgn * t[g] for g, sgn in IRON_PRIMARY_SIGNS.items()], axis=1
        ).mean(axis=1)

        n_clear_mean = n[CLEARANCE_GENES].mean(axis=1)
        n_cat = n["CAT"]

        normal_rows.append(
            {
                "tumor_code": code,
                "normal_cat_median_log2": float(n_cat.median()),
                "normal_cat_median_tpm": _lin_tpm(float(n_cat.median())),
                "normal_clear14_median_log2": float(n_clear_mean.median()),
                "tumor_cat_median_log2": float(t_cat.median()),
                "tumor_cat_median_tpm": _lin_tpm(float(t_cat.median())),
                "tumor_clear14_median_log2": float(t_clear_mean.median()),
                "tumor_clear14_iqr": float(t_clear_mean.quantile(0.75) - t_clear_mean.quantile(0.25)),
            }
        )

        frames.append(
            pd.DataFrame(
                {
                    "sample": t.index,
                    "tumor_code": code,
                    "abs_clear_vuln": (-t_clear_mean).to_numpy(),
                    "abs_cat_vuln": (-t_cat).to_numpy(),
                    "abs_iron_score": t_iron.to_numpy(),
                }
            )
        )

    abs_samples = pd.concat(frames, ignore_index=True)
    abs_samples["abs_redox_composite"] = (
        0.5 * _z(abs_samples["abs_clear_vuln"]) + 0.5 * _z(abs_samples["abs_iron_score"])
    )

    df = pd.DataFrame(normal_rows)
    comp_med = abs_samples.groupby("tumor_code")["abs_redox_composite"].median()
    df["abs_redox_composite_median"] = df["tumor_code"].map(comp_med)

    # Merge baseline ratio-based metrics
    for col in [
        "n_tumor", "n_normal", "rank_redox", "redox_median",
        "clearance_deficit_median", "cat_deficit_median", "iron_shift_median",
        "rank_tlr2", "tlr2_median",
    ]:
        df[col] = df["tumor_code"].map(base_idx[col])

    # Rankings (1 = most vulnerable / highest baseline normal)
    df["rank_normal_cat_highest"] = df["normal_cat_median_log2"].rank(ascending=False, method="min").astype(int)
    df["rank_normal_clear14_highest"] = df["normal_clear14_median_log2"].rank(ascending=False, method="min").astype(int)

    df["rank_ratio_clear_deficit"] = df["clearance_deficit_median"].rank(ascending=False, method="min").astype(int)
    df["rank_ratio_cat_deficit"] = df["cat_deficit_median"].rank(ascending=False, method="min").astype(int)

    df["rank_abs_tumor_clear14_lowest"] = df["tumor_clear14_median_log2"].rank(ascending=True, method="min").astype(int)
    df["rank_abs_tumor_cat_lowest"] = df["tumor_cat_median_log2"].rank(ascending=True, method="min").astype(int)
    df["rank_abs_redox_composite"] = df["abs_redox_composite_median"].rank(ascending=False, method="min").astype(int)

    df["shift_clear14_abs_minus_ratio"] = df["rank_abs_tumor_clear14_lowest"] - df["rank_ratio_clear_deficit"]
    df["shift_cat_abs_minus_ratio"] = df["rank_abs_tumor_cat_lowest"] - df["rank_ratio_cat_deficit"]
    df["shift_composite_abs_minus_ratio"] = df["rank_abs_redox_composite"] - df["rank_redox"]

    df_sorted = df.sort_values("rank_abs_tumor_clear14_lowest").reset_index(drop=True)
    df_sorted.to_csv(RESULTS_DIR / "sensitivity_absolute_vs_ratio.csv", index=False)

    # Spearman correlations across 27 cohorts
    sp_clear = stats.spearmanr(df["clearance_deficit_median"], -df["tumor_clear14_median_log2"])
    sp_cat = stats.spearmanr(df["cat_deficit_median"], -df["tumor_cat_median_log2"])
    sp_comp = stats.spearmanr(df["redox_median"], df["abs_redox_composite_median"])
    sp_norm_vs_deficit_cat = stats.spearmanr(df["normal_cat_median_log2"], df["cat_deficit_median"])
    sp_norm_vs_deficit_c14 = stats.spearmanr(df["normal_clear14_median_log2"], df["clearance_deficit_median"])

    summary_json = {
        "random_seed": RANDOM_SEED,
        "spearman_n27": {
            "ratio_clear14_vs_abs_tumor_clear14": {"rho": float(sp_clear.statistic), "p": float(sp_clear.pvalue)},
            "ratio_cat_vs_abs_tumor_cat": {"rho": float(sp_cat.statistic), "p": float(sp_cat.pvalue)},
            "ratio_composite_vs_abs_composite": {"rho": float(sp_comp.statistic), "p": float(sp_comp.pvalue)},
            "normal_cat_baseline_vs_cat_deficit": {"rho": float(sp_norm_vs_deficit_cat.statistic), "p": float(sp_norm_vs_deficit_cat.pvalue)},
            "normal_clear14_baseline_vs_clear14_deficit": {"rho": float(sp_norm_vs_deficit_c14.statistic), "p": float(sp_norm_vs_deficit_c14.pvalue)},
        },
    }
    (RESULTS_DIR / "sensitivity_absolute_summary.json").write_text(json.dumps(summary_json, indent=2) + "\n")

    print("=== ABSOLUTE VS RATIO SENSITIVITY SUMMARY ===")
    print(f"Spearman (ratio 14-gene deficit vs absolute tumor 14-gene low clearance): rho={sp_clear.statistic:.3f} (p={sp_clear.pvalue:.2e})")
    print(f"Spearman (ratio CAT deficit vs absolute tumor low CAT):                   rho={sp_cat.statistic:.3f} (p={sp_cat.pvalue:.2e})")
    print(f"Spearman (baseline redox composite vs absolute redox composite):          rho={sp_comp.statistic:.3f} (p={sp_comp.pvalue:.2e})")
    print(f"Spearman (normal CAT baseline vs CAT deficit):                            rho={sp_norm_vs_deficit_cat.statistic:.3f} (p={sp_norm_vs_deficit_cat.pvalue:.2e})")
    print(f"Spearman (normal 14-gene baseline vs 14-gene deficit):                    rho={sp_norm_vs_deficit_c14.statistic:.3f} (p={sp_norm_vs_deficit_c14.pvalue:.2e})")

    print("\n--- Focus cohorts ---")
    fcols = [
        "tumor_code", "normal_cat_median_log2", "rank_normal_cat_highest",
        "tumor_cat_median_log2", "rank_ratio_cat_deficit", "rank_abs_tumor_cat_lowest",
        "normal_clear14_median_log2", "rank_normal_clear14_highest",
        "tumor_clear14_median_log2", "rank_ratio_clear_deficit", "rank_abs_tumor_clear14_lowest",
        "rank_redox", "rank_abs_redox_composite",
    ]
    print(df_sorted[df_sorted["tumor_code"].isin(FOCUS_COHORTS)][fcols].to_string(index=False, float_format=lambda x: f"{x:.2f}"))

    print("\n--- All 27 cohorts ranked by ABSOLUTE tumor 14-gene clearance (lowest = #1) ---")
    print(df_sorted[fcols].to_string(index=False, float_format=lambda x: f"{x:.2f}"))


if __name__ == "__main__":
    main()
