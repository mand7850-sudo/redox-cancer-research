"""Pytest suite for Project MARNOX permutation nulls, joint bootstrap stability, and RPPA validation."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.config import ALL_GENES, CLEARANCE_GENES, RANDOM_SEED, TumorMapping
from src.data_loader import CohortData, build_cohorts, load_expression_matrix, load_phenotype
from src.permutation import (
    exact_hypergeometric_tertile_benchmark,
    prepare_cohort_arrays,
    run_joint_bootstrap_stability,
    run_null_across_cohort_joint,
    run_null_across_cohort_tumor,
    run_null_random_gene_sets,
    run_null_within_cohort_tn,
    score_cohorts_fast,
)
from src.rppa_validation import (
    RPPA_GENE_TO_ANTIBODY,
    build_rppa_coverage_table,
    evaluate_rppa_concordance,
)
from src.scoring import compute_sample_scores, summarize_cohorts

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def _make_synthetic_cohorts(n_cohorts: int = 6, signal_in_first: bool = True, seed: int = 7) -> dict[str, CohortData]:
    rng = np.random.default_rng(seed)
    cohorts: dict[str, CohortData] = {}
    for idx in range(n_cohorts):
        code = f"C{idx:02d}"
        n_t, n_n = 60, 60
        norm = pd.DataFrame(
            rng.normal(5.0, 1.0, size=(n_n, len(ALL_GENES))),
            index=[f"{code}_N{i}" for i in range(n_n)],
            columns=ALL_GENES,
        )
        tum = pd.DataFrame(
            rng.normal(5.0, 1.0, size=(n_t, len(ALL_GENES))),
            index=[f"{code}_T{i}" for i in range(n_t)],
            columns=ALL_GENES,
        )
        if signal_in_first and idx == 0:
            for g in CLEARANCE_GENES:
                tum[g] -= 1.2
            tum["TFRC"] += 1.2
            tum["STEAP3"] += 1.2
            tum["SLC40A1"] -= 1.2
            tum["TLR2"] += 3.0
        cohorts[code] = CohortData(
            mapping=TumorMapping(code=code, tcga_disease=f"Disease {code}", gtex_site="Site"),
            tumor_expr=tum,
            normal_expr=norm,
            n_normal_gtex=n_n,
            n_normal_tcga=0,
        )
    return cohorts


def test_score_cohorts_fast_matches_scoring_py_exact():
    """Verify vectorized score_cohorts_fast matches scoring.py to floating-point precision."""
    cohorts = _make_synthetic_cohorts(n_cohorts=6, signal_in_first=True)
    samples = compute_sample_scores(cohorts)
    summary = summarize_cohorts(cohorts, samples, seed=RANDOM_SEED).set_index("tumor_code")

    prep = prepare_cohort_arrays(cohorts)
    fast = score_cohorts_fast(
        prep.tumor_clear, prep.normal_clear, prep.tumor_iron, prep.normal_iron, prep.tumor_tlr2
    )

    for i, code in enumerate(prep.codes):
        assert fast["redox_median"][i] == pytest.approx(summary.loc[code, "redox_expression_index_median"], abs=1e-12)
        assert fast["tlr2_median"][i] == pytest.approx(summary.loc[code, "tlr2_median"], abs=1e-12)
        assert int(fast["rank_redox"][i]) == int(summary.loc[code, "rank_redox_index"])
        assert int(fast["rank_tlr2"][i]) == int(summary.loc[code, "rank_tlr2"])
        assert bool(fast["in_top_tertile_both"][i]) == bool(summary.loc[code, "in_top_tertile_both"])
        assert bool(fast["is_pareto_optimal"][i]) == bool(summary.loc[code, "is_pareto_optimal"])


@pytest.mark.skipif(
    not (DATA_DIR / "toil_32genes_rsem_tpm.tsv.gz").exists(),
    reason="Downloaded Xena dataset not present",
)
def test_score_cohorts_fast_matches_real_dataset():
    """Verify score_cohorts_fast reproduces the real 27-cohort v1.1 summary exactly."""
    expr = load_expression_matrix(DATA_DIR / "toil_32genes_rsem_tpm.tsv.gz")
    pheno = load_phenotype(
        DATA_DIR / "TcgaTargetGTEX_phenotype.txt.gz",
        DATA_DIR / "TCGA_GTEX_category.txt",
    )
    cohorts = build_cohorts(expr, pheno, normal_mode="pooled")
    summary = summarize_cohorts(cohorts, compute_sample_scores(cohorts), seed=RANDOM_SEED).set_index("tumor_code")

    prep = prepare_cohort_arrays(cohorts)
    fast = score_cohorts_fast(
        prep.tumor_clear, prep.normal_clear, prep.tumor_iron, prep.normal_iron, prep.tumor_tlr2
    )
    for i, code in enumerate(prep.codes):
        assert fast["redox_median"][i] == pytest.approx(summary.loc[code, "redox_expression_index_median"], abs=1e-12)
        assert int(fast["rank_redox"][i]) == int(summary.loc[code, "rank_redox_index"])
        assert bool(fast["in_top_tertile_both"][i]) == bool(summary.loc[code, "in_top_tertile_both"])


def test_permutation_nulls_detect_strong_signal_and_are_deterministic():
    """Injected strong signal yields minimal empirical p-value; fixed seed is deterministic."""
    cohorts = _make_synthetic_cohorts(n_cohorts=6, signal_in_first=True)
    prep = prepare_cohort_arrays(cohorts)

    df1, meta1 = run_null_within_cohort_tn(prep, n_perm=100, seed=RANDOM_SEED)
    df2, _ = run_null_within_cohort_tn(prep, n_perm=100, seed=RANDOM_SEED)
    pd.testing.assert_frame_equal(df1, df2)

    c0 = df1[df1["tumor_code"] == "C00"].iloc[0]
    assert c0["emp_p_upper"] == pytest.approx(1.0 / 101.0)
    assert c0["obs_percentile_in_null"] == pytest.approx(100.0)
    assert 0.0 <= meta1["null_prob_any_cohort_survives"] <= 1.0

    # Also verify Null 1B and Null 1C run cleanly and return valid probabilities
    df1b, _ = run_null_across_cohort_tumor(prep, n_perm=50, seed=RANDOM_SEED)
    df1c, _ = run_null_across_cohort_joint(prep, n_perm=50, seed=RANDOM_SEED)
    assert (df1b["emp_p_upper"] > 0).all() and (df1b["emp_p_upper"] <= 1).all()
    assert (df1c["emp_p_upper"] > 0).all() and (df1c["emp_p_upper"] <= 1).all()


def test_random_gene_set_null_and_joint_bootstrap():
    """Verify Null 2 (random size-matched gene sets) and joint stratified bootstrap."""
    cohorts = _make_synthetic_cohorts(n_cohorts=6, signal_in_first=True)
    prep = prepare_cohort_arrays(cohorts)

    # Build a synthetic 40-gene background matrix for Null 2
    rng = np.random.default_rng(99)
    all_samples = sorted(set().union(*[set(c.tumor_expr.index) | set(c.normal_expr.index) for c in cohorts.values()]))
    bg = pd.DataFrame(
        rng.normal(5.0, 0.5, size=(len(all_samples), 40)),
        index=all_samples,
        columns=[f"BG_{i}" for i in range(40)],
    )
    df2, meta2 = run_null_random_gene_sets(cohorts, bg, n_perm=50, seed=RANDOM_SEED)
    assert len(df2) == 6
    assert meta2["n_background_genes"] == 40

    boot_df, boot_meta = run_joint_bootstrap_stability(prep, n_boot=100, seed=RANDOM_SEED)
    assert len(boot_df) == 6
    c0 = boot_df[boot_df["tumor_code"] == "C00"].iloc[0]
    assert c0["boot_prob_top_tertile_both"] == pytest.approx(1.0)
    assert c0["boot_rank_redox_ci95_lo"] == 1
    assert 0.0 <= boot_meta["boot_prob_exact_baseline_set"] <= 1.0


def test_exact_hypergeometric_benchmark_values():
    """Hypergeometric(N=27, K=9, n=9) has exact mean 3.0 and P(specific cohort) = 1/9."""
    h = exact_hypergeometric_tertile_benchmark(27, 9)
    assert h["expected_overlap"] == pytest.approx(3.0)
    assert h["prob_specific_cohort_in_both"] == pytest.approx(1.0 / 9.0)
    assert h["prob_at_least_1_overlap"] > 0.98


def test_rppa_coverage_and_concordance_synthetic():
    """Verify 32-gene RPPA coverage table and mRNA-vs-protein correlation calculation."""
    cov = build_rppa_coverage_table()
    assert len(cov) == 32
    assert int(cov["rppa_covered"].sum()) == len(RPPA_GENE_TO_ANTIBODY) == 5
    assert bool(cov.loc[cov["gene"] == "CAT", "rppa_covered"].iloc[0]) is False
    assert bool(cov.loc[cov["gene"] == "PRDX1", "rppa_covered"].iloc[0]) is True

    cohorts = _make_synthetic_cohorts(n_cohorts=5, signal_in_first=True)
    summary = summarize_cohorts(cohorts, compute_sample_scores(cohorts), seed=RANDOM_SEED)

    # Create synthetic RPPA that perfectly tracks TFRC and is pure noise for PRDX1
    rng = np.random.default_rng(11)
    rppa_rows = {}
    for c in cohorts.values():
        for s in c.tumor_expr.index:
            rppa_rows[s] = {
                "PRDX1": float(rng.normal(0.0, 1.0)),
                "G6PD": float(c.tumor_expr.loc[s, "G6PD"] * 0.5 + rng.normal(0, 0.2)),
                "TFRC": float(c.tumor_expr.loc[s, "TFRC"]),
                "NFE2L2": float("nan"),
                "KEAP1": float("nan"),
            }
    rppa_df = pd.DataFrame.from_dict(rppa_rows, orient="index")
    rppa_df.index.name = "sample"

    gene_df, cohort_df, meta = evaluate_rppa_concordance(cohorts, rppa_df, summary, min_cohort_samples=10)
    tfrc_row = gene_df[gene_df["gene"] == "TFRC"].iloc[0]
    assert tfrc_row["sample_spearman_rho"] == pytest.approx(1.0, abs=1e-12)
    assert tfrc_row["cohort_median_spearman_rho"] == pytest.approx(1.0, abs=1e-12)
    assert meta["covered_panel_genes"] == 5
    assert len(cohort_df) == 5
