"""Permutation null tests and joint bootstrap uncertainty propagation for Project MARNOX.

Implements four complementary null models plus a joint stratified tumor+normal bootstrap,
rerunning the entire downstream scoring, global Z-standardization, ranking, and 2/3-quantile
tertile-intersection cutoff selection inside every iteration:

  1. Null 1A (within_cohort_tn): Within each cohort, pool tumor and normal samples and permute
     tumor/normal labels (preserving n_tumor and n_normal). Tests whether observed redox scores,
     ranks, and top-tertile intersections exceed chance when tumors do not differ from matched
     normal tissue.
  2. Null 1B (across_cohort_tumor): Permute cohort labels across all primary tumor samples
     (preserving each cohort's n_tumor) while keeping each cohort's matched normal reference fixed.
     Tests whether a cohort's tumor transcriptome is distinct from a random pan-cancer tumor given
     its organ's normal-tissue baseline (separating tumor-specific signal from normal-baseline drive).
  3. Null 1C (across_cohort_joint): Permute cohort labels across all primary tumor samples AND
     independently across all pooled normal samples (preserving every cohort's n_tumor and n_normal).
     Full tissue-identity exchangeability null; tests whether cohort rankings and 2D tertile
     intersections exceed chance when cohort labels carry zero biological information.
  4. Null 2 (random_gene_set): Draw size-matched random gene panels (14 negative-sign clearance
     proxies + 3 signed iron proxies: two +1, one -1) from a genome-wide expressed background pool
     in the same UCSC Xena Toil dataset, rerunning the full pipeline end-to-end. Tests whether the
     17-gene MARNOX redox panel itself is biologically special compared to random 17-gene panels.
  5. Joint Stratified Bootstrap (joint_bootstrap): Resample both tumors and matched normals with
     replacement within every cohort, rerunning global Z-scoring, cohort medians, ranks, 2/3
     quantile cutoffs, baseline top-tertile intersection, and (optionally) the multi-stage
     stress-test intersection (myeloid-adjusted TLR2 + absolute tumor redox composite).

Does not modify any existing pipeline module or archived results. Fixed seed = 42 by default.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .config import CLEARANCE_GENES, IMMUNE_PRIMARY_GENE, IRON_PRIMARY_SIGNS, RANDOM_SEED
from .data_loader import CohortData

IRON_GENES: Tuple[str, ...] = tuple(IRON_PRIMARY_SIGNS.keys())
IRON_SIGNS_ARR: np.ndarray = np.array([IRON_PRIMARY_SIGNS[g] for g in IRON_GENES], dtype=float)
CORE_MYELOID_GENES: Tuple[str, ...] = ("CD68", "CSF1R", "ITGAM", "AIF1")


@dataclass(frozen=True)
class PreparedCohortArrays:
    """Compact numpy representation of all cohorts for fast, exact vectorized resampling."""

    codes: List[str]
    tumor_clear: List[np.ndarray]      # each (n_t, 14)
    normal_clear: List[np.ndarray]     # each (n_n, 14)
    tumor_iron: List[np.ndarray]       # each (n_t, 3)
    normal_iron: List[np.ndarray]      # each (n_n, 3)
    tumor_tlr2: List[np.ndarray]       # each (n_t,)
    normal_tlr2: List[np.ndarray]      # each (n_n,)
    n_tumor: np.ndarray                # (C,)
    n_normal: np.ndarray               # (C,)
    n_normal_tcga: np.ndarray          # (C,)
    tumor_myeloid: Optional[List[np.ndarray]] = None  # each (n_t,) core myeloid mean


def prepare_cohort_arrays(
    cohorts: Dict[str, CohortData],
    myeloid_expr: Optional[pd.DataFrame] = None,
) -> PreparedCohortArrays:
    """Extract sorted cohort arrays matching scoring.py gene ordering."""
    codes = sorted(cohorts.keys())
    t_clear, n_clear, t_iron, n_iron, t_tlr2, n_tlr2 = [], [], [], [], [], []
    n_t, n_n, n_adj = [], [], []
    t_myeloid: Optional[List[np.ndarray]] = [] if myeloid_expr is not None else None

    for code in codes:
        c = cohorts[code]
        t_clear.append(c.tumor_expr[CLEARANCE_GENES].to_numpy(dtype=float))
        n_clear.append(c.normal_expr[CLEARANCE_GENES].to_numpy(dtype=float))
        t_iron.append(c.tumor_expr[list(IRON_GENES)].to_numpy(dtype=float))
        n_iron.append(c.normal_expr[list(IRON_GENES)].to_numpy(dtype=float))
        t_tlr2.append(c.tumor_expr[IMMUNE_PRIMARY_GENE].to_numpy(dtype=float))
        n_tlr2.append(c.normal_expr[IMMUNE_PRIMARY_GENE].to_numpy(dtype=float))
        n_t.append(len(c.tumor_expr))
        n_n.append(len(c.normal_expr))
        n_adj.append(c.n_normal_tcga)
        if t_myeloid is not None and myeloid_expr is not None:
            m_sub = myeloid_expr.loc[c.tumor_expr.index, list(CORE_MYELOID_GENES)].to_numpy(dtype=float)
            t_myeloid.append(m_sub.mean(axis=1))

    return PreparedCohortArrays(
        codes=codes,
        tumor_clear=t_clear,
        normal_clear=n_clear,
        tumor_iron=t_iron,
        normal_iron=n_iron,
        tumor_tlr2=t_tlr2,
        normal_tlr2=n_tlr2,
        n_tumor=np.array(n_t, dtype=int),
        n_normal=np.array(n_n, dtype=int),
        n_normal_tcga=np.array(n_adj, dtype=int),
        tumor_myeloid=t_myeloid,
    )


def _rank_desc_min(values: np.ndarray) -> np.ndarray:
    """Descending rank with method='min' (1 = highest), matching pandas rank(ascending=False, method='min')."""
    return stats.rankdata(-values, method="min").astype(int)


def _zscore_pop(arr: np.ndarray) -> np.ndarray:
    """Population Z-score (ddof=0), matching scoring.py::_z."""
    sd = float(np.std(arr, ddof=0))
    if sd == 0.0:
        return np.zeros_like(arr, dtype=float)
    return (arr - float(np.mean(arr))) / sd


def score_cohorts_fast(
    t_clear_list: Sequence[np.ndarray],
    n_clear_list: Sequence[np.ndarray],
    t_iron_list: Sequence[np.ndarray],
    n_iron_list: Sequence[np.ndarray],
    t_tlr2_list: Sequence[np.ndarray],
    iron_signs: np.ndarray = IRON_SIGNS_ARR,
) -> Dict[str, np.ndarray | float]:
    """Exact vectorized equivalent of compute_sample_scores + summarize_cohorts cutoffs/ranks.

    Returns cohort-level arrays aligned to the input list order:
      - redox_median: (C,)
      - tlr2_median: (C,)
      - rank_redox: (C,) int
      - rank_tlr2: (C,) int
      - in_top_tertile_redox: (C,) bool
      - in_top_tertile_tlr2: (C,) bool
      - in_top_tertile_both: (C,) bool
      - is_pareto_optimal: (C,) bool
      - redox_top33_cut: float
      - tlr2_top33_cut: float
    """
    n_cohorts = len(t_clear_list)
    counts = np.array([arr.shape[0] for arr in t_clear_list], dtype=int)
    total_t = int(counts.sum())

    all_clear = np.empty(total_t, dtype=float)
    all_iron = np.empty(total_t, dtype=float)
    tlr2_med = np.empty(n_cohorts, dtype=float)

    offsets = np.empty(n_cohorts + 1, dtype=int)
    offsets[0] = 0
    np.cumsum(counts, out=offsets[1:])

    for i in range(n_cohorts):
        s, e = offsets[i], offsets[i + 1]
        norm_c = np.median(n_clear_list[i], axis=0)
        norm_ir = np.median(n_iron_list[i], axis=0)
        all_clear[s:e] = -(t_clear_list[i] - norm_c).mean(axis=1)
        all_iron[s:e] = ((t_iron_list[i] - norm_ir) * iron_signs).mean(axis=1)
        tlr2_med[i] = float(np.median(t_tlr2_list[i]))

    redox_all = 0.5 * _zscore_pop(all_clear) + 0.5 * _zscore_pop(all_iron)

    redox_med = np.empty(n_cohorts, dtype=float)
    for i in range(n_cohorts):
        redox_med[i] = float(np.median(redox_all[offsets[i] : offsets[i + 1]]))

    rank_redox = _rank_desc_min(redox_med)
    rank_tlr2 = _rank_desc_min(tlr2_med)

    redox_top33_cut = float(np.quantile(redox_med, 2.0 / 3.0))
    tlr2_top33_cut = float(np.quantile(tlr2_med, 2.0 / 3.0))

    in_top_redox = redox_med >= redox_top33_cut
    in_top_tlr2 = tlr2_med >= tlr2_top33_cut
    in_top_both = in_top_redox & in_top_tlr2

    # Pareto frontier: no other cohort >= on both and > on at least one
    ge_r = redox_med[:, None] >= redox_med[None, :]
    ge_t = tlr2_med[:, None] >= tlr2_med[None, :]
    gt_either = (redox_med[:, None] > redox_med[None, :]) | (tlr2_med[:, None] > tlr2_med[None, :])
    dominated = (ge_r & ge_t & gt_either).any(axis=0)
    pareto = ~dominated

    return {
        "redox_median": redox_med,
        "tlr2_median": tlr2_med,
        "rank_redox": rank_redox,
        "rank_tlr2": rank_tlr2,
        "in_top_tertile_redox": in_top_redox,
        "in_top_tertile_tlr2": in_top_tlr2,
        "in_top_tertile_both": in_top_both,
        "is_pareto_optimal": pareto,
        "redox_top33_cut": redox_top33_cut,
        "tlr2_top33_cut": tlr2_top33_cut,
    }


def _summarize_null_runs(
    codes: List[str],
    obs: Dict[str, np.ndarray | float],
    null_redox: np.ndarray,      # (n_perm, C)
    null_ranks: np.ndarray,      # (n_perm, C)
    null_top_both: np.ndarray,   # (n_perm, C) bool
    null_top_redox: np.ndarray,  # (n_perm, C) bool
    null_top_tlr2: np.ndarray,   # (n_perm, C) bool
    null_name: str,
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """Compute per-cohort empirical p-values, percentiles, and global intersection null stats."""
    n_perm, n_cohorts = null_redox.shape
    obs_redox = np.asarray(obs["redox_median"], dtype=float)
    obs_rank = np.asarray(obs["rank_redox"], dtype=int)
    obs_top_both = np.asarray(obs["in_top_tertile_both"], dtype=bool)

    rows = []
    for i, code in enumerate(codes):
        dist = null_redox[:, i]
        r_dist = null_ranks[:, i]
        o_val = float(obs_redox[i])
        o_rk = int(obs_rank[i])

        # Empirical percentile of observed value within null distribution (0-100)
        pct_score = float(100.0 * np.mean(dist <= o_val))

        # Phipson & Smyth (2010) finite-sample empirical p-values: (count + 1) / (n_perm + 1)
        p_upper = float((np.sum(dist >= o_val) + 1) / (n_perm + 1))
        p_lower = float((np.sum(dist <= o_val) + 1) / (n_perm + 1))
        null_med = float(np.median(dist))
        p_two_sided = float((np.sum(np.abs(dist - null_med) >= abs(o_val - null_med)) + 1) / (n_perm + 1))

        # Rank empirical p-values (rank 1 = highest, rank 27 = lowest)
        p_rank_high = float((np.sum(r_dist <= o_rk) + 1) / (n_perm + 1))
        p_rank_low = float((np.sum(r_dist >= o_rk) + 1) / (n_perm + 1))

        rows.append(
            {
                "null_model": null_name,
                "tumor_code": code,
                "obs_redox_median": o_val,
                "obs_rank_redox": o_rk,
                "obs_in_top_tertile_both": bool(obs_top_both[i]),
                "null_redox_mean": float(np.mean(dist)),
                "null_redox_sd": float(np.std(dist, ddof=1)),
                "null_redox_q025": float(np.quantile(dist, 0.025)),
                "null_redox_median": null_med,
                "null_redox_q975": float(np.quantile(dist, 0.975)),
                "obs_percentile_in_null": pct_score,
                "emp_p_upper": p_upper,
                "emp_p_lower": p_lower,
                "emp_p_two_sided": p_two_sided,
                "null_rank_mean": float(np.mean(r_dist)),
                "null_rank_q025": float(np.quantile(r_dist, 0.025)),
                "null_rank_median": float(np.median(r_dist)),
                "null_rank_q975": float(np.quantile(r_dist, 0.975)),
                "emp_p_rank_as_high": p_rank_high,
                "emp_p_rank_as_low": p_rank_low,
                "null_prob_top_tertile_redox": float(np.mean(null_top_redox[:, i])),
                "null_prob_top_tertile_tlr2": float(np.mean(null_top_tlr2[:, i])),
                "null_prob_top_tertile_both": float(np.mean(null_top_both[:, i])),
            }
        )

    df = pd.DataFrame(rows).sort_values("obs_rank_redox").reset_index(drop=True)

    n_surv_per_perm = null_top_both.sum(axis=1)
    obs_n_surv = int(obs_top_both.sum())
    hnsc_idx = codes.index("HNSC") if "HNSC" in codes else None
    paad_idx = codes.index("PAAD") if "PAAD" in codes else None

    meta: Dict[str, object] = {
        "null_model": null_name,
        "n_permutations": int(n_perm),
        "n_cohorts": int(n_cohorts),
        "obs_n_surviving_top_tertile_both": obs_n_surv,
        "obs_survivors": [codes[i] for i in range(n_cohorts) if obs_top_both[i]],
        "null_prob_any_cohort_survives": float(np.mean(n_surv_per_perm >= 1)),
        "null_prob_at_least_obs_n_survive": float((np.sum(n_surv_per_perm >= obs_n_surv) + 1) / (n_perm + 1)),
        "null_n_survivors_mean": float(np.mean(n_surv_per_perm)),
        "null_n_survivors_sd": float(np.std(n_surv_per_perm, ddof=1)),
        "null_n_survivors_median": float(np.median(n_surv_per_perm)),
        "null_n_survivors_q025": float(np.quantile(n_surv_per_perm, 0.025)),
        "null_n_survivors_q975": float(np.quantile(n_surv_per_perm, 0.975)),
    }
    if hnsc_idx is not None:
        meta["hnsc_null_prob_top_tertile_both"] = float(np.mean(null_top_both[:, hnsc_idx]))
        meta["hnsc_emp_p_upper"] = float(df.loc[df["tumor_code"] == "HNSC", "emp_p_upper"].iloc[0])
        meta["hnsc_obs_percentile"] = float(df.loc[df["tumor_code"] == "HNSC", "obs_percentile_in_null"].iloc[0])
    if paad_idx is not None:
        meta["paad_emp_p_lower"] = float(df.loc[df["tumor_code"] == "PAAD", "emp_p_lower"].iloc[0])
        meta["paad_obs_percentile"] = float(df.loc[df["tumor_code"] == "PAAD", "obs_percentile_in_null"].iloc[0])
        meta["paad_null_rank_mean"] = float(df.loc[df["tumor_code"] == "PAAD", "null_rank_mean"].iloc[0])

    return df, meta


def run_null_within_cohort_tn(
    prep: PreparedCohortArrays,
    n_perm: int = 2000,
    seed: int = RANDOM_SEED,
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """Null 1A: Permute tumor vs. normal labels within each cohort, rerunning full pipeline."""
    rng = np.random.default_rng(seed)
    n_cohorts = len(prep.codes)
    obs = score_cohorts_fast(
        prep.tumor_clear, prep.normal_clear, prep.tumor_iron, prep.normal_iron, prep.tumor_tlr2
    )

    # Pre-concatenate tumor + normal per cohort
    pool_clear = [np.vstack([prep.tumor_clear[i], prep.normal_clear[i]]) for i in range(n_cohorts)]
    pool_iron = [np.vstack([prep.tumor_iron[i], prep.normal_iron[i]]) for i in range(n_cohorts)]
    pool_tlr2 = [np.concatenate([prep.tumor_tlr2[i], prep.normal_tlr2[i]]) for i in range(n_cohorts)]
    n_tot = [pool_clear[i].shape[0] for i in range(n_cohorts)]

    null_redox = np.empty((n_perm, n_cohorts), dtype=float)
    null_ranks = np.empty((n_perm, n_cohorts), dtype=int)
    null_top_both = np.empty((n_perm, n_cohorts), dtype=bool)
    null_top_redox = np.empty((n_perm, n_cohorts), dtype=bool)
    null_top_tlr2 = np.empty((n_perm, n_cohorts), dtype=bool)

    for b in range(n_perm):
        tc, nc, ti, ni, tt = [], [], [], [], []
        for i in range(n_cohorts):
            nt = int(prep.n_tumor[i])
            perm = rng.permutation(n_tot[i])
            t_idx = perm[:nt]
            n_idx = perm[nt:]
            tc.append(pool_clear[i][t_idx])
            nc.append(pool_clear[i][n_idx])
            ti.append(pool_iron[i][t_idx])
            ni.append(pool_iron[i][n_idx])
            tt.append(pool_tlr2[i][t_idx])
        res = score_cohorts_fast(tc, nc, ti, ni, tt)
        null_redox[b] = res["redox_median"]
        null_ranks[b] = res["rank_redox"]
        null_top_both[b] = res["in_top_tertile_both"]
        null_top_redox[b] = res["in_top_tertile_redox"]
        null_top_tlr2[b] = res["in_top_tertile_tlr2"]

    return _summarize_null_runs(
        prep.codes, obs, null_redox, null_ranks, null_top_both, null_top_redox, null_top_tlr2,
        null_name="within_cohort_tumor_normal_permutation",
    )


def run_null_across_cohort_tumor(
    prep: PreparedCohortArrays,
    n_perm: int = 2000,
    seed: int = RANDOM_SEED,
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """Null 1B: Permute cohort labels across all primary tumor samples, keeping normal references fixed."""
    rng = np.random.default_rng(seed)
    n_cohorts = len(prep.codes)
    obs = score_cohorts_fast(
        prep.tumor_clear, prep.normal_clear, prep.tumor_iron, prep.normal_iron, prep.tumor_tlr2
    )

    all_t_clear = np.vstack(prep.tumor_clear)
    all_t_iron = np.vstack(prep.tumor_iron)
    all_t_tlr2 = np.concatenate(prep.tumor_tlr2)
    total_t = all_t_clear.shape[0]
    offsets = np.concatenate([[0], np.cumsum(prep.n_tumor)])

    null_redox = np.empty((n_perm, n_cohorts), dtype=float)
    null_ranks = np.empty((n_perm, n_cohorts), dtype=int)
    null_top_both = np.empty((n_perm, n_cohorts), dtype=bool)
    null_top_redox = np.empty((n_perm, n_cohorts), dtype=bool)
    null_top_tlr2 = np.empty((n_perm, n_cohorts), dtype=bool)

    for b in range(n_perm):
        perm = rng.permutation(total_t)
        tc = [all_t_clear[perm[offsets[i] : offsets[i + 1]]] for i in range(n_cohorts)]
        ti = [all_t_iron[perm[offsets[i] : offsets[i + 1]]] for i in range(n_cohorts)]
        tt = [all_t_tlr2[perm[offsets[i] : offsets[i + 1]]] for i in range(n_cohorts)]
        res = score_cohorts_fast(tc, prep.normal_clear, ti, prep.normal_iron, tt)
        null_redox[b] = res["redox_median"]
        null_ranks[b] = res["rank_redox"]
        null_top_both[b] = res["in_top_tertile_both"]
        null_top_redox[b] = res["in_top_tertile_redox"]
        null_top_tlr2[b] = res["in_top_tertile_tlr2"]

    return _summarize_null_runs(
        prep.codes, obs, null_redox, null_ranks, null_top_both, null_top_redox, null_top_tlr2,
        null_name="across_cohort_tumor_label_permutation",
    )


def run_null_across_cohort_joint(
    prep: PreparedCohortArrays,
    n_perm: int = 2000,
    seed: int = RANDOM_SEED,
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """Null 1C: Permute cohort labels across all primary tumors AND across all pooled normals."""
    rng = np.random.default_rng(seed)
    n_cohorts = len(prep.codes)
    obs = score_cohorts_fast(
        prep.tumor_clear, prep.normal_clear, prep.tumor_iron, prep.normal_iron, prep.tumor_tlr2
    )

    all_t_clear = np.vstack(prep.tumor_clear)
    all_t_iron = np.vstack(prep.tumor_iron)
    all_t_tlr2 = np.concatenate(prep.tumor_tlr2)
    all_n_clear = np.vstack(prep.normal_clear)
    all_n_iron = np.vstack(prep.normal_iron)

    total_t = all_t_clear.shape[0]
    total_n = all_n_clear.shape[0]
    t_off = np.concatenate([[0], np.cumsum(prep.n_tumor)])
    n_off = np.concatenate([[0], np.cumsum(prep.n_normal)])

    null_redox = np.empty((n_perm, n_cohorts), dtype=float)
    null_ranks = np.empty((n_perm, n_cohorts), dtype=int)
    null_top_both = np.empty((n_perm, n_cohorts), dtype=bool)
    null_top_redox = np.empty((n_perm, n_cohorts), dtype=bool)
    null_top_tlr2 = np.empty((n_perm, n_cohorts), dtype=bool)

    for b in range(n_perm):
        tp = rng.permutation(total_t)
        np_ = rng.permutation(total_n)
        tc = [all_t_clear[tp[t_off[i] : t_off[i + 1]]] for i in range(n_cohorts)]
        ti = [all_t_iron[tp[t_off[i] : t_off[i + 1]]] for i in range(n_cohorts)]
        tt = [all_t_tlr2[tp[t_off[i] : t_off[i + 1]]] for i in range(n_cohorts)]
        nc = [all_n_clear[np_[n_off[i] : n_off[i + 1]]] for i in range(n_cohorts)]
        ni = [all_n_iron[np_[n_off[i] : n_off[i + 1]]] for i in range(n_cohorts)]
        res = score_cohorts_fast(tc, nc, ti, ni, tt)
        null_redox[b] = res["redox_median"]
        null_ranks[b] = res["rank_redox"]
        null_top_both[b] = res["in_top_tertile_both"]
        null_top_redox[b] = res["in_top_tertile_redox"]
        null_top_tlr2[b] = res["in_top_tertile_tlr2"]

    return _summarize_null_runs(
        prep.codes, obs, null_redox, null_ranks, null_top_both, null_top_redox, null_top_tlr2,
        null_name="across_cohort_joint_label_permutation",
    )


def run_null_random_gene_sets(
    cohorts: Dict[str, CohortData],
    background_expr: pd.DataFrame,
    n_perm: int = 2000,
    seed: int = RANDOM_SEED,
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """Null 2: Size-matched random gene-set permutation (14 clearance + 3 signed iron genes).

    Draws 17 distinct genes from background_expr (samples x M genes, log2(TPM+0.001)) in each
    iteration: 14 assigned sign -1 (matching CLEARANCE_GENES) and 3 assigned signs (+1, +1, -1)
    (matching IRON_PRIMARY_SIGNS), then runs the full scoring + ranking + top-tertile overlap
    pipeline end-to-end against observed TLR2.
    """
    rng = np.random.default_rng(seed)
    prep = prepare_cohort_arrays(cohorts)
    obs = score_cohorts_fast(
        prep.tumor_clear, prep.normal_clear, prep.tumor_iron, prep.normal_iron, prep.tumor_tlr2
    )

    codes = prep.codes
    n_cohorts = len(codes)
    n_bg_genes = background_expr.shape[1]
    if n_bg_genes < 17:
        raise ValueError(f"Background pool needs at least 17 genes, got {n_bg_genes}")

    # Pre-compute (tumor - normal_median) delta matrix for all background genes once per cohort!
    # Because each gene's normal median depends only on that gene, precomputing
    # delta_{c, i, g} = x_{c, i, g} - median_normal_{c, g} is mathematically IDENTICAL
    # to computing it inside the loop, while making 2,000 random gene-set draws ~50x faster.
    delta_list = []
    counts = []
    for code in codes:
        c = cohorts[code]
        t_bg = background_expr.loc[c.tumor_expr.index].to_numpy(dtype=float)
        n_bg = background_expr.loc[c.normal_expr.index].to_numpy(dtype=float)
        n_med = np.median(n_bg, axis=0)
        delta_list.append(t_bg - n_med)
        counts.append(t_bg.shape[0])

    all_delta = np.vstack(delta_list)  # (total_t, M)
    offsets = np.concatenate([[0], np.cumsum(counts)])
    tlr2_med = np.asarray(obs["tlr2_median"], dtype=float)
    tlr2_top33_cut = float(obs["tlr2_top33_cut"])
    in_top_tlr2 = tlr2_med >= tlr2_top33_cut

    null_redox = np.empty((n_perm, n_cohorts), dtype=float)
    null_ranks = np.empty((n_perm, n_cohorts), dtype=int)
    null_top_both = np.empty((n_perm, n_cohorts), dtype=bool)
    null_top_redox = np.empty((n_perm, n_cohorts), dtype=bool)
    null_top_tlr2 = np.broadcast_to(in_top_tlr2[None, :], (n_perm, n_cohorts)).copy()

    # Also track pan-cancer spread (range/SD of cohort medians) to test whether redox panel
    # separates cohorts more strongly than random 17-gene panels.
    obs_spread = float(np.std(obs["redox_median"], ddof=1))
    null_spreads = np.empty(n_perm, dtype=float)
    iron_signs = np.array([1.0, 1.0, -1.0], dtype=float)

    for b in range(n_perm):
        chosen = rng.choice(n_bg_genes, size=17, replace=False)
        c_idx = chosen[:14]
        i_idx = chosen[14:]

        clear_def = -all_delta[:, c_idx].mean(axis=1)
        iron_sh = (all_delta[:, i_idx] * iron_signs).mean(axis=1)
        redox_all = 0.5 * _zscore_pop(clear_def) + 0.5 * _zscore_pop(iron_sh)

        rm = np.empty(n_cohorts, dtype=float)
        for i in range(n_cohorts):
            rm[i] = float(np.median(redox_all[offsets[i] : offsets[i + 1]]))

        cut = float(np.quantile(rm, 2.0 / 3.0))
        top_r = rm >= cut

        null_redox[b] = rm
        null_ranks[b] = _rank_desc_min(rm)
        null_top_redox[b] = top_r
        null_top_both[b] = top_r & in_top_tlr2
        null_spreads[b] = float(np.std(rm, ddof=1))

    df, meta = _summarize_null_runs(
        codes, obs, null_redox, null_ranks, null_top_both, null_top_redox, null_top_tlr2,
        null_name="random_size_matched_gene_set_permutation",
    )
    meta["n_background_genes"] = int(n_bg_genes)
    meta["obs_cohort_median_sd"] = obs_spread
    meta["null_cohort_median_sd_mean"] = float(np.mean(null_spreads))
    meta["null_cohort_median_sd_q95"] = float(np.quantile(null_spreads, 0.95))
    meta["emp_p_cohort_spread_greater"] = float((np.sum(null_spreads >= obs_spread) + 1) / (n_perm + 1))
    return df, meta


def run_joint_bootstrap_stability(
    prep: PreparedCohortArrays,
    n_boot: int = 2000,
    seed: int = RANDOM_SEED,
) -> Tuple[pd.DataFrame, Dict[str, object]]:
    """Joint stratified tumor+normal bootstrap propagating uncertainty into cutoffs, ranks, and intersections.

    If prep.tumor_myeloid is provided, also propagates uncertainty through the multi-stage
    sensitivity screen from SENSITIVITY.md:
      1. Baseline top-tertile redox_expression_index AND top-tertile TLR2
      2. Myeloid-adjusted TLR2 (OLS residual on core_myeloid_sig across all primary tumors) in top tertile
      3. Absolute tumor redox composite (no normal subtraction) in top tertile
      4. Within-TCGA adjacent-normal verifiable (n_normal_tcga >= 10)
    """
    rng = np.random.default_rng(seed)
    n_cohorts = len(prep.codes)
    has_myeloid = prep.tumor_myeloid is not None
    obs = score_cohorts_fast(
        prep.tumor_clear, prep.normal_clear, prep.tumor_iron, prep.normal_iron, prep.tumor_tlr2
    )

    boot_redox = np.empty((n_boot, n_cohorts), dtype=float)
    boot_tlr2 = np.empty((n_boot, n_cohorts), dtype=float)
    boot_rank_redox = np.empty((n_boot, n_cohorts), dtype=int)
    boot_rank_tlr2 = np.empty((n_boot, n_cohorts), dtype=int)
    boot_top_redox = np.empty((n_boot, n_cohorts), dtype=bool)
    boot_top_tlr2 = np.empty((n_boot, n_cohorts), dtype=bool)
    boot_top_both = np.empty((n_boot, n_cohorts), dtype=bool)
    boot_pareto = np.empty((n_boot, n_cohorts), dtype=bool)
    boot_redox_cut = np.empty(n_boot, dtype=float)
    boot_tlr2_cut = np.empty(n_boot, dtype=float)

    boot_multistage = np.empty((n_boot, n_cohorts), dtype=bool) if has_myeloid else None
    boot_myeloid_top = np.empty((n_boot, n_cohorts), dtype=bool) if has_myeloid else None
    boot_abs_top = np.empty((n_boot, n_cohorts), dtype=bool) if has_myeloid else None
    tcga_verifiable = prep.n_normal_tcga >= 10

    offsets = np.concatenate([[0], np.cumsum(prep.n_tumor)])
    total_t = int(offsets[-1])

    for b in range(n_boot):
        tc, nc, ti, ni, tt = [], [], [], [], []
        tm = [] if has_myeloid else None
        for i in range(n_cohorts):
            nt = int(prep.n_tumor[i])
            nn = int(prep.n_normal[i])
            t_idx = rng.integers(0, nt, size=nt)
            n_idx = rng.integers(0, nn, size=nn)
            tc.append(prep.tumor_clear[i][t_idx])
            nc.append(prep.normal_clear[i][n_idx])
            ti.append(prep.tumor_iron[i][t_idx])
            ni.append(prep.normal_iron[i][n_idx])
            tt.append(prep.tumor_tlr2[i][t_idx])
            if tm is not None and prep.tumor_myeloid is not None:
                tm.append(prep.tumor_myeloid[i][t_idx])

        res = score_cohorts_fast(tc, nc, ti, ni, tt)
        boot_redox[b] = res["redox_median"]
        boot_tlr2[b] = res["tlr2_median"]
        boot_rank_redox[b] = res["rank_redox"]
        boot_rank_tlr2[b] = res["rank_tlr2"]
        boot_top_redox[b] = res["in_top_tertile_redox"]
        boot_top_tlr2[b] = res["in_top_tertile_tlr2"]
        boot_top_both[b] = res["in_top_tertile_both"]
        boot_pareto[b] = res["is_pareto_optimal"]
        boot_redox_cut[b] = float(res["redox_top33_cut"])
        boot_tlr2_cut[b] = float(res["tlr2_top33_cut"])

        if has_myeloid and tm is not None and boot_multistage is not None:
            # 1. Myeloid-adjusted TLR2 (OLS residual across all primary tumors)
            all_tlr2 = np.concatenate(tt)
            all_myel = np.concatenate(tm)
            mx = float(np.mean(all_myel))
            my = float(np.mean(all_tlr2))
            vx = float(np.sum((all_myel - mx) ** 2))
            slope = float(np.sum((all_myel - mx) * (all_tlr2 - my)) / vx) if vx > 0 else 0.0
            resid = all_tlr2 - (my + slope * (all_myel - mx))
            resid_med = np.array([float(np.median(resid[offsets[i] : offsets[i + 1]])) for i in range(n_cohorts)])
            myel_top = resid_med >= float(np.quantile(resid_med, 2.0 / 3.0))

            # 2. Absolute tumor redox composite (no normal subtraction)
            abs_clear = np.empty(total_t, dtype=float)
            abs_iron = np.empty(total_t, dtype=float)
            for i in range(n_cohorts):
                s, e = offsets[i], offsets[i + 1]
                abs_clear[s:e] = -tc[i].mean(axis=1)
                abs_iron[s:e] = (ti[i] * IRON_SIGNS_ARR).mean(axis=1)
            abs_comp = 0.5 * _zscore_pop(abs_clear) + 0.5 * _zscore_pop(abs_iron)
            abs_med = np.array([float(np.median(abs_comp[offsets[i] : offsets[i + 1]])) for i in range(n_cohorts)])
            abs_top = abs_med >= float(np.quantile(abs_med, 2.0 / 3.0))

            boot_myeloid_top[b] = myel_top
            boot_abs_top[b] = abs_top
            boot_multistage[b] = res["in_top_tertile_both"] & myel_top & abs_top & tcga_verifiable

    rows = []
    for i, code in enumerate(prep.codes):
        row = {
            "tumor_code": code,
            "obs_redox_median": float(obs["redox_median"][i]),
            "boot_redox_ci95_lo": float(np.quantile(boot_redox[:, i], 0.025)),
            "boot_redox_ci95_hi": float(np.quantile(boot_redox[:, i], 0.975)),
            "obs_rank_redox": int(obs["rank_redox"][i]),
            "boot_rank_redox_median": float(np.median(boot_rank_redox[:, i])),
            "boot_rank_redox_ci95_lo": float(np.quantile(boot_rank_redox[:, i], 0.025)),
            "boot_rank_redox_ci95_hi": float(np.quantile(boot_rank_redox[:, i], 0.975)),
            "obs_rank_tlr2": int(obs["rank_tlr2"][i]),
            "boot_rank_tlr2_ci95_lo": float(np.quantile(boot_rank_tlr2[:, i], 0.025)),
            "boot_rank_tlr2_ci95_hi": float(np.quantile(boot_rank_tlr2[:, i], 0.975)),
            "obs_in_top_tertile_both": bool(obs["in_top_tertile_both"][i]),
            "boot_prob_top_tertile_redox": float(np.mean(boot_top_redox[:, i])),
            "boot_prob_top_tertile_tlr2": float(np.mean(boot_top_tlr2[:, i])),
            "boot_prob_top_tertile_both": float(np.mean(boot_top_both[:, i])),
            "boot_prob_pareto_optimal": float(np.mean(boot_pareto[:, i])),
        }
        if has_myeloid and boot_multistage is not None and boot_myeloid_top is not None and boot_abs_top is not None:
            row["tcga_adjacent_verifiable"] = bool(tcga_verifiable[i])
            row["boot_prob_myeloid_adj_tlr2_top33"] = float(np.mean(boot_myeloid_top[:, i]))
            row["boot_prob_abs_redox_top33"] = float(np.mean(boot_abs_top[:, i]))
            row["boot_prob_multistage_survivor"] = float(np.mean(boot_multistage[:, i]))
        rows.append(row)

    df = pd.DataFrame(rows).sort_values("obs_rank_redox").reset_index(drop=True)

    # Exact survivor-set stability
    obs_set = frozenset(prep.codes[i] for i in range(n_cohorts) if obs["in_top_tertile_both"][i])
    exact_match = 0
    set_counts: Dict[str, int] = {}
    for b in range(n_boot):
        s = frozenset(prep.codes[i] for i in range(n_cohorts) if boot_top_both[b, i])
        if s == obs_set:
            exact_match += 1
        key = ",".join(sorted(s)) if s else "(none)"
        set_counts[key] = set_counts.get(key, 0) + 1

    top_sets = sorted(set_counts.items(), key=lambda kv: -kv[1])[:10]
    meta: Dict[str, object] = {
        "n_bootstrap": int(n_boot),
        "seed": int(seed),
        "obs_redox_top33_cut": float(obs["redox_top33_cut"]),
        "boot_redox_top33_cut_ci95": [
            float(np.quantile(boot_redox_cut, 0.025)),
            float(np.quantile(boot_redox_cut, 0.975)),
        ],
        "obs_tlr2_top33_cut": float(obs["tlr2_top33_cut"]),
        "boot_tlr2_top33_cut_ci95": [
            float(np.quantile(boot_tlr2_cut, 0.025)),
            float(np.quantile(boot_tlr2_cut, 0.975)),
        ],
        "obs_baseline_top_tertile_both_set": sorted(obs_set),
        "boot_prob_exact_baseline_set": float(exact_match / n_boot),
        "boot_n_survivors_mean": float(np.mean(boot_top_both.sum(axis=1))),
        "boot_n_survivors_ci95": [
            float(np.quantile(boot_top_both.sum(axis=1), 0.025)),
            float(np.quantile(boot_top_both.sum(axis=1), 0.975)),
        ],
        "most_frequent_baseline_sets": [
            {"set": k, "count": v, "prob": float(v / n_boot)} for k, v in top_sets
        ],
    }

    if has_myeloid and boot_multistage is not None:
        ms_counts: Dict[str, int] = {}
        hnsc_sole = 0
        hnsc_any = 0
        hnsc_idx = prep.codes.index("HNSC") if "HNSC" in prep.codes else None
        for b in range(n_boot):
            s = frozenset(prep.codes[i] for i in range(n_cohorts) if boot_multistage[b, i])
            key = ",".join(sorted(s)) if s else "(none)"
            ms_counts[key] = ms_counts.get(key, 0) + 1
            if s == frozenset({"HNSC"}):
                hnsc_sole += 1
            if hnsc_idx is not None and boot_multistage[b, hnsc_idx]:
                hnsc_any += 1
        top_ms = sorted(ms_counts.items(), key=lambda kv: -kv[1])[:10]
        meta["multistage_boot_prob_hnsc_survives"] = float(hnsc_any / n_boot)
        meta["multistage_boot_prob_hnsc_sole_survivor"] = float(hnsc_sole / n_boot)
        meta["most_frequent_multistage_sets"] = [
            {"set": k, "count": v, "prob": float(v / n_boot)} for k, v in top_ms
        ]

    return df, meta


def exact_hypergeometric_tertile_benchmark(n_cohorts: int = 27, k_top: int = 9) -> Dict[str, float]:
    """Exact combinatorial null for 2D top-tertile intersection under independent cohort rankings."""
    rv = stats.hypergeom(M=n_cohorts, n=k_top, N=k_top)
    return {
        "n_cohorts": float(n_cohorts),
        "k_top_tertile": float(k_top),
        "expected_overlap": float(rv.mean()),
        "sd_overlap": float(rv.std()),
        "prob_zero_overlap": float(rv.pmf(0)),
        "prob_at_least_1_overlap": float(1.0 - rv.pmf(0)),
        "prob_at_least_3_overlap": float(rv.sf(2)),
        "prob_specific_cohort_in_both": float((k_top / n_cohorts) ** 2),
    }
