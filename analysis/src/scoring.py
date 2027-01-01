"""Differential expression, exploratory redox-expression index scoring, and sensitivity analyses.

Note (v1.1, 2026-12-31): Renamed primary composite from 'redox_window_score' (v1.0.1)
to 'redox_expression_index' so the label does not imply a validated therapeutic window.
The v1.0.1 column names ('redox_window_score', 'redox_median', 'rank_redox', etc.) are
preserved as explicit aliases for backward compatibility and Zenodo v1.0.1 traceability.
"""

from __future__ import annotations

from typing import Dict, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .config import (
    ALL_GENES,
    CLEARANCE_GENES,
    CLINICAL_BENCHMARK_CODES,
    EFFECTOR_GENES,
    GENE_GROUPS,
    IMMUNE_PRIMARY_GENE,
    IRON_PRIMARY_SIGNS,
    IRON_WITH_FERRITIN_SIGNS,
    N_BOOTSTRAP,
    RANDOM_SEED,
)
from .data_loader import CohortData


def benjamini_hochberg(pvalues: np.ndarray) -> np.ndarray:
    """Compute Benjamini-Hochberg FDR adjusted q-values."""
    p = np.asarray(pvalues, dtype=float)
    n = len(p)
    if n == 0:
        return p.copy()
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=float)
    out[order] = q
    return out


def hedges_g(x: np.ndarray, y: np.ndarray) -> float:
    """Small-sample-corrected standardized mean difference (x - y)."""
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2:
        return float("nan")
    vx = np.var(x, ddof=1)
    vy = np.var(y, ddof=1)
    sp = np.sqrt(((nx - 1) * vx + (ny - 1) * vy) / (nx + ny - 2))
    if sp == 0:
        return 0.0
    d = (np.mean(x) - np.mean(y)) / sp
    j = 1.0 - 3.0 / (4.0 * (nx + ny) - 9.0)
    return float(d * j)


def cliffs_delta_from_mwu(u_stat: float, nx: int, ny: int) -> float:
    """Exact Cliff's delta derived from Mann-Whitney U statistic for (x > y)."""
    return float(2.0 * u_stat / (nx * ny) - 1.0)


def bootstrap_median_ci(
    values: np.ndarray,
    rng: np.random.Generator,
    n_boot: int = N_BOOTSTRAP,
    alpha: float = 0.05,
) -> Tuple[float, float]:
    """Deterministic percentile bootstrap CI for the median."""
    arr = np.asarray(values, dtype=float)
    n = len(arr)
    if n == 0:
        return (float("nan"), float("nan"))
    idx = rng.integers(0, n, size=(n_boot, n))
    meds = np.median(arr[idx], axis=1)
    lo, hi = np.quantile(meds, [alpha / 2.0, 1.0 - alpha / 2.0])
    return float(lo), float(hi)


def compute_differential_expression(cohorts: Dict[str, CohortData]) -> pd.DataFrame:
    """Compute per-gene tumor vs. matched normal statistics for every cohort."""
    rows = []
    for code, c in cohorts.items():
        for gene in ALL_GENES:
            t_vals = c.tumor_expr[gene].to_numpy(dtype=float)
            n_vals = c.normal_expr[gene].to_numpy(dtype=float)

            t_med = float(np.median(t_vals))
            n_med = float(np.median(n_vals))
            t_q25, t_q75 = np.quantile(t_vals, [0.25, 0.75])
            n_q25, n_q75 = np.quantile(n_vals, [0.25, 0.75])

            mwu = stats.mannwhitneyu(t_vals, n_vals, alternative="two-sided")
            cdelta = cliffs_delta_from_mwu(float(mwu.statistic), len(t_vals), len(n_vals))

            rows.append(
                {
                    "tumor_code": code,
                    "tcga_disease": c.mapping.tcga_disease,
                    "gene": gene,
                    "gene_group": GENE_GROUPS[gene],
                    "n_tumor": len(t_vals),
                    "n_normal": len(n_vals),
                    "tumor_median": t_med,
                    "tumor_iqr": float(t_q75 - t_q25),
                    "tumor_mean": float(np.mean(t_vals)),
                    "tumor_sd": float(np.std(t_vals, ddof=1)),
                    "normal_median": n_med,
                    "normal_iqr": float(n_q75 - n_q25),
                    "normal_mean": float(np.mean(n_vals)),
                    "normal_sd": float(np.std(n_vals, ddof=1)),
                    "delta_median": t_med - n_med,
                    "hedges_g": hedges_g(t_vals, n_vals),
                    "cliffs_delta": cdelta,
                    "mwu_pvalue": float(mwu.pvalue),
                    "pct_tumor_below_norm_q25": float(100.0 * np.mean(t_vals < n_q25)),
                }
            )

    df = pd.DataFrame(rows)
    df["fdr_bh"] = benjamini_hochberg(df["mwu_pvalue"].to_numpy())
    return df


def compute_sample_scores(cohorts: Dict[str, CohortData]) -> pd.DataFrame:
    """Compute per-sample exploratory redox-expression index sub-scores and composites for all primary tumors.

    Scoring formula (all inputs in log2(TPM + 0.001)):
      1. clearance_deficit(i) = mean_{g in CLEARANCE_GENES} [ -(x_{i,g} - median_normal_{c,g}) ]
      2. cat_deficit(i)       = -(x_{i,CAT} - median_normal_{c,CAT})
      3. iron_shift(i)        = mean_{g in {TFRC+, STEAP3+, SLC40A1-}} [ sign(g) * (x_{i,g} - median_normal_{c,g}) ]
      4. iron_shift_ferritin  = same adding FTH1(-1), FTL(-1)
      5. Primary composite:
            redox_expression_index(i) = 0.5 * Z(clearance_deficit(i)) + 0.5 * Z(iron_shift(i))
         (v1.0.1 alias: redox_window_score; renamed 2026-12-31)
         where Z(.) standardizes across all primary tumor samples in the cohort (mean=0, sd=1).
      6. Sensitivity composites:
            redox_expression_index_cat_weighted(i) = (1/3)*Z(cat_deficit) + (1/3)*Z(clearance_deficit) + (1/3)*Z(iron_shift)
            redox_expression_index_with_ferritin(i) = 0.5*Z(clearance_deficit) + 0.5*Z(iron_shift_ferritin)
    """
    frames = []
    for code, c in cohorts.items():
        norm_med = c.normal_expr.median(axis=0)
        t = c.tumor_expr

        # Peroxide-clearance deficit: negative delta widens the window
        clear_diff = -(t[CLEARANCE_GENES].sub(norm_med[CLEARANCE_GENES], axis=1))
        clearance_deficit = clear_diff.mean(axis=1)
        cat_deficit = -(t["CAT"] - norm_med["CAT"])

        # Iron-availability shift: +TFRC, +STEAP3, -SLC40A1
        iron_cols = []
        for g, sgn in IRON_PRIMARY_SIGNS.items():
            iron_cols.append(sgn * (t[g] - norm_med[g]))
        iron_shift = pd.concat(iron_cols, axis=1).mean(axis=1)

        # Sensitivity iron shift including ferritin (-FTH1, -FTL)
        iron_fer_cols = []
        for g, sgn in IRON_WITH_FERRITIN_SIGNS.items():
            iron_fer_cols.append(sgn * (t[g] - norm_med[g]))
        iron_shift_ferritin = pd.concat(iron_fer_cols, axis=1).mean(axis=1)

        frame = pd.DataFrame(
            {
                "sample": t.index,
                "tumor_code": code,
                "tcga_disease": c.mapping.tcga_disease,
                "clearance_deficit": clearance_deficit.to_numpy(),
                "cat_deficit": cat_deficit.to_numpy(),
                "iron_shift": iron_shift.to_numpy(),
                "iron_shift_ferritin": iron_shift_ferritin.to_numpy(),
                "tlr2_expr": t[IMMUNE_PRIMARY_GENE].to_numpy(),
                "tlr2_delta": (t[IMMUNE_PRIMARY_GENE] - norm_med[IMMUNE_PRIMARY_GENE]).to_numpy(),
                "tlr4_expr": t["TLR4"].to_numpy(),
                **{f"{g.lower()}_expr": t[g].to_numpy() for g in EFFECTOR_GENES},
            }
        )
        frames.append(frame)

    all_samples = pd.concat(frames, ignore_index=True)

    def _z(s: pd.Series) -> pd.Series:
        sd = float(s.std(ddof=0))
        if sd == 0:
            return pd.Series(0.0, index=s.index)
        return (s - float(s.mean())) / sd

    all_samples["z_clearance_deficit"] = _z(all_samples["clearance_deficit"])
    all_samples["z_cat_deficit"] = _z(all_samples["cat_deficit"])
    all_samples["z_iron_shift"] = _z(all_samples["iron_shift"])
    all_samples["z_iron_shift_ferritin"] = _z(all_samples["iron_shift_ferritin"])

    all_samples["redox_expression_index"] = (
        0.5 * all_samples["z_clearance_deficit"] + 0.5 * all_samples["z_iron_shift"]
    )
    all_samples["redox_expression_index_cat_weighted"] = (
        (1.0 / 3.0) * all_samples["z_cat_deficit"]
        + (1.0 / 3.0) * all_samples["z_clearance_deficit"]
        + (1.0 / 3.0) * all_samples["z_iron_shift"]
    )
    all_samples["redox_expression_index_with_ferritin"] = (
        0.5 * all_samples["z_clearance_deficit"] + 0.5 * all_samples["z_iron_shift_ferritin"]
    )
    # Explicit v1.0.1 backward-compatible aliases (renamed 2026-12-31)
    all_samples["redox_window_score"] = all_samples["redox_expression_index"]
    all_samples["redox_window_cat_weighted"] = all_samples["redox_expression_index_cat_weighted"]
    all_samples["redox_window_with_ferritin"] = all_samples["redox_expression_index_with_ferritin"]

    eff_z = pd.concat([_z(all_samples[f"{g.lower()}_expr"]) for g in EFFECTOR_GENES], axis=1)
    all_samples["effector_context_score"] = eff_z.mean(axis=1)

    return all_samples


def summarize_cohorts(
    cohorts: Dict[str, CohortData],
    sample_scores: pd.DataFrame,
    seed: int = RANDOM_SEED,
) -> pd.DataFrame:
    """Aggregate per-sample scores into a ranked tumor-type summary table with dispersion & CIs."""
    rng = np.random.default_rng(seed)
    rows = []

    for code in sorted(cohorts.keys()):
        c = cohorts[code]
        sub = sample_scores[sample_scores["tumor_code"] == code]
        rw = sub["redox_expression_index"].to_numpy()
        tlr2 = sub["tlr2_expr"].to_numpy()
        cat_d = sub["cat_deficit"].to_numpy()

        rw_q10, rw_q25, rw_med, rw_q75, rw_q90 = np.quantile(rw, [0.10, 0.25, 0.50, 0.75, 0.90])
        rw_ci_lo, rw_ci_hi = bootstrap_median_ci(rw, rng)

        t_q25, t_med, t_q75 = np.quantile(tlr2, [0.25, 0.50, 0.75])
        t_ci_lo, t_ci_hi = bootstrap_median_ci(tlr2, rng)

        c_q25, c_med, c_q75 = np.quantile(cat_d, [0.25, 0.50, 0.75])

        # Linear TPM median for human readability: TPM = 2^x - 0.001
        tlr2_tpm_med = max(0.0, float(2.0 ** t_med - 0.001))

        rows.append(
            {
                "tumor_code": code,
                "tcga_disease": c.mapping.tcga_disease,
                "normal_source": (
                    f"GTEx {c.mapping.gtex_site} (n={c.n_normal_gtex}) + TCGA adj (n={c.n_normal_tcga})"
                    if c.n_normal_gtex > 0 and c.n_normal_tcga > 0
                    else (
                        f"GTEx {c.mapping.gtex_site} (n={c.n_normal_gtex})"
                        if c.n_normal_gtex > 0
                        else f"TCGA adj (n={c.n_normal_tcga})"
                    )
                ),
                "n_tumor": len(sub),
                "n_normal": len(c.normal_expr),
                "n_normal_gtex": c.n_normal_gtex,
                "n_normal_tcga": c.n_normal_tcga,
                "is_clinical_benchmark": code in CLINICAL_BENCHMARK_CODES,
                # Primary: Exploratory Redox-Expression Index (v1.1, renamed 2026-12-31)
                "redox_expression_index_median": float(rw_med),
                "redox_expression_index_ci95_lo": rw_ci_lo,
                "redox_expression_index_ci95_hi": rw_ci_hi,
                "redox_expression_index_iqr": float(rw_q75 - rw_q25),
                "redox_expression_index_sd": float(np.std(rw, ddof=1)),
                "redox_expression_index_q10": float(rw_q10),
                "redox_expression_index_q25": float(rw_q25),
                "redox_expression_index_q75": float(rw_q75),
                "redox_expression_index_q90": float(rw_q90),
                # Explicit v1.0.1 aliases preserved for Zenodo v1.0.1 traceability
                "redox_median": float(rw_med),
                "redox_ci95_lo": rw_ci_lo,
                "redox_ci95_hi": rw_ci_hi,
                "redox_iqr": float(rw_q75 - rw_q25),
                "redox_sd": float(np.std(rw, ddof=1)),
                "redox_q10": float(rw_q10),
                "redox_q25": float(rw_q25),
                "redox_q75": float(rw_q75),
                "redox_q90": float(rw_q90),
                # Sub-scores (log2 FC units)
                "clearance_deficit_median": float(sub["clearance_deficit"].median()),
                "clearance_deficit_iqr": float(
                    sub["clearance_deficit"].quantile(0.75) - sub["clearance_deficit"].quantile(0.25)
                ),
                "cat_deficit_median": float(c_med),
                "cat_deficit_iqr": float(c_q75 - c_q25),
                "iron_shift_median": float(sub["iron_shift"].median()),
                "iron_shift_iqr": float(
                    sub["iron_shift"].quantile(0.75) - sub["iron_shift"].quantile(0.25)
                ),
                # Sensitivity variants (v1.1 primary + v1.0.1 aliases)
                "redox_expression_index_cat_weighted_median": float(sub["redox_expression_index_cat_weighted"].median()),
                "redox_expression_index_with_ferritin_median": float(sub["redox_expression_index_with_ferritin"].median()),
                "redox_cat_weighted_median": float(sub["redox_expression_index_cat_weighted"].median()),
                "redox_with_ferritin_median": float(sub["redox_expression_index_with_ferritin"].median()),
                # Immune arm (TLR2 & effector context)
                "tlr2_median": float(t_med),
                "tlr2_ci95_lo": t_ci_lo,
                "tlr2_ci95_hi": t_ci_hi,
                "tlr2_iqr": float(t_q75 - t_q25),
                "tlr2_tpm_median": tlr2_tpm_med,
                "tlr2_delta_median": float(sub["tlr2_delta"].median()),
                "tlr4_median": float(sub["tlr4_expr"].median()),
                "effector_context_median": float(sub["effector_context_score"].median()),
            }
        )

    summary = pd.DataFrame(rows)
    summary["rank_redox_index"] = summary["redox_expression_index_median"].rank(ascending=False, method="min").astype(int)
    # Explicit v1.0.1 alias for rank_redox_index
    summary["rank_redox"] = summary["rank_redox_index"]
    summary["rank_tlr2"] = summary["tlr2_median"].rank(ascending=False, method="min").astype(int)
    summary["mean_rank"] = 0.5 * (summary["rank_redox"] + summary["rank_tlr2"])

    redox_med_cut = float(summary["redox_median"].median())
    tlr2_med_cut = float(summary["tlr2_median"].median())
    redox_top33_cut = float(summary["redox_median"].quantile(2.0 / 3.0))
    tlr2_top33_cut = float(summary["tlr2_median"].quantile(2.0 / 3.0))

    summary["in_upper_right_quadrant"] = (
        (summary["redox_median"] >= redox_med_cut) & (summary["tlr2_median"] >= tlr2_med_cut)
    )
    summary["in_top_tertile_both"] = (
        (summary["redox_median"] >= redox_top33_cut) & (summary["tlr2_median"] >= tlr2_top33_cut)
    )

    # Identify Pareto-efficient frontier (no other tumor is strictly better on both axes)
    pareto = []
    for idx, row in summary.iterrows():
        dominated = (
            (summary["redox_median"] >= row["redox_median"])
            & (summary["tlr2_median"] >= row["tlr2_median"])
            & (
                (summary["redox_median"] > row["redox_median"])
                | (summary["tlr2_median"] > row["tlr2_median"])
            )
        ).any()
        pareto.append(not dominated)
    summary["is_pareto_optimal"] = pareto

    return summary.sort_values("rank_redox").reset_index(drop=True)
