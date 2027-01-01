#!/usr/bin/env python3
"""Deterministic runner for Project MARNOX permutation null tests, bootstrap stability, and RPPA protein check.

Writes all outputs to analysis/results_permutation/ without modifying any archived pipeline
code or analysis/results/ files. Fixed seed = 42 throughout.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd

from src.config import ALL_GENES, RANDOM_SEED
from src.data_loader import build_cohorts, load_expression_matrix, load_phenotype
from src.permutation import (
    exact_hypergeometric_tertile_benchmark,
    prepare_cohort_arrays,
    run_joint_bootstrap_stability,
    run_null_across_cohort_joint,
    run_null_across_cohort_tumor,
    run_null_random_gene_sets,
    run_null_within_cohort_tn,
)
from src.rppa_validation import (
    build_rppa_coverage_table,
    evaluate_rppa_concordance,
    fetch_or_load_rppa_matrix,
)
from src.scoring import compute_sample_scores, summarize_cohorts

ANALYSIS_DIR = Path(__file__).resolve().parent
DATA_DIR = ANALYSIS_DIR / "data"
OUT_DIR = ANALYSIS_DIR / "results_permutation"

TOIL_HUB = "https://toil.xenahubs.net"
TOIL_DATASET = "TcgaTargetGtex_rsem_gene_tpm"


def load_myeloid_matrix(data_dir: Path) -> pd.DataFrame:
    raw = pd.read_csv(data_dir / "toil_myeloid_markers_rsem_tpm.tsv.gz", sep="	")
    mat = raw.drop(columns=["ensembl_id"], errors="ignore").set_index("gene").T
    mat = mat.apply(pd.to_numeric, errors="coerce")
    mat.index.name = "sample"
    return mat


def fetch_or_load_background_genes(
    cohorts: dict,
    data_dir: Path,
    cache_path: Path,
    n_target_genes: int = 250,
    seed: int = RANDOM_SEED,
) -> pd.DataFrame:
    """Fetch or load a deterministic expressed genome-wide background pool from UCSC Xena Toil.

    Draws candidate unique-symbol genes from gencode.v23.annotation.gene.probemap (excluding
    the 32 MARNOX panel genes) using a fixed seed, fetches them for the samples present in
    the 27 cohorts, and retains expressed genes (median log2(TPM+0.001) > -5.0 and SD > 0.25)
    so random panels are not dominated by unexpressed pseudogenes/lncRNAs.
    """
    if cache_path.exists():
        z = np.load(cache_path, allow_pickle=False)
        samples = z["samples"].tolist()
        genes = z["genes"].tolist()
        mat = z["values"].astype(np.float64)
        return pd.DataFrame(mat, index=samples, columns=genes)

    import xenaPython as xena

    # Collect unique sample IDs needed across all 27 cohorts (tumors + normals)
    needed_samples = sorted(
        set().union(*[set(c.tumor_expr.index) | set(c.normal_expr.index) for c in cohorts.values()])
    )

    pm = pd.read_csv(data_dir / "gencode.v23.annotation.gene.probemap", sep="	")
    pm = pm.dropna(subset=["id", "gene"])
    pm = pm.drop_duplicates(subset=["gene"], keep=False)
    pm = pm[~pm["gene"].isin(ALL_GENES)].reset_index(drop=True)

    # Sample 600 candidates deterministically so >= 250 pass the expression filter
    rng = np.random.default_rng(seed)
    cand_idx = rng.choice(len(pm), size=min(600, len(pm)), replace=False)
    cand = pm.iloc[cand_idx].reset_index(drop=True)
    probe_ids = cand["id"].tolist()
    gene_syms = cand["gene"].tolist()

    rows: List[List[float]] = []
    chunk_size = 25
    for i in range(0, len(probe_ids), chunk_size):
        chunk = xena.dataset_fetch(TOIL_HUB, TOIL_DATASET, needed_samples, probe_ids[i : i + chunk_size])
        rows.extend(chunk)

    arr = np.array(rows, dtype=np.float64)  # (600, n_samples)
    # Filter: no NaNs, median > -5.0 (above floor -9.966), SD > 0.25
    valid_mask = (
        ~np.isnan(arr).any(axis=1)
        & (np.median(arr, axis=1) > -5.0)
        & (np.std(arr, axis=1) > 0.25)
    )
    kept_idx = np.where(valid_mask)[0][:n_target_genes]
    if len(kept_idx) < 50:
        raise RuntimeError(f"Too few expressed background genes passed filter: {len(kept_idx)}")

    kept_genes = [gene_syms[i] for i in kept_idx]
    kept_mat = arr[kept_idx].T.astype(np.float32)  # (n_samples, n_kept)

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        cache_path,
        samples=np.array(needed_samples, dtype=str),
        genes=np.array(kept_genes, dtype=str),
        values=kept_mat,
    )
    return pd.DataFrame(kept_mat.astype(np.float64), index=needed_samples, columns=kept_genes)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run Project MARNOX permutation nulls, joint bootstrap stability, and TCGA-RPPA protein check."
    )
    parser.add_argument("--n-perm", type=int, default=2000, help="Number of permutations per null model (default: 2000).")
    parser.add_argument("--n-boot", type=int, default=2000, help="Number of joint bootstrap resamples (default: 2000).")
    parser.add_argument("--seed", type=int, default=RANDOM_SEED, help="Fixed random seed (default: 42).")
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR, help="Output directory.")
    args = parser.parse_args()

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load cached v1.1 Toil expression, phenotype, and myeloid markers
    expr = load_expression_matrix(DATA_DIR / "toil_32genes_rsem_tpm.tsv.gz")
    pheno = load_phenotype(
        DATA_DIR / "TcgaTargetGTEX_phenotype.txt.gz",
        DATA_DIR / "TCGA_GTEX_category.txt",
    )
    myeloid = load_myeloid_matrix(DATA_DIR)

    cohorts = build_cohorts(expr, pheno, normal_mode="pooled")
    sample_scores = compute_sample_scores(cohorts)
    baseline_summary = summarize_cohorts(cohorts, sample_scores, seed=args.seed)
    prep = prepare_cohort_arrays(cohorts, myeloid_expr=myeloid)

    # 2. Task 1: Permutation Nulls (1A, 1B, 1C, and Null 2)
    print(f"Running Null 1A (within-cohort tumor/normal permutation, N={args.n_perm}, seed={args.seed})...")
    df_1a, meta_1a = run_null_within_cohort_tn(prep, n_perm=args.n_perm, seed=args.seed)
    df_1a.to_csv(out_dir / "null_1a_within_cohort_tn.csv", index=False)

    print(f"Running Null 1B (across-cohort tumor-label permutation, N={args.n_perm}, seed={args.seed})...")
    df_1b, meta_1b = run_null_across_cohort_tumor(prep, n_perm=args.n_perm, seed=args.seed)
    df_1b.to_csv(out_dir / "null_1b_across_cohort_tumor.csv", index=False)

    print(f"Running Null 1C (across-cohort joint label permutation, N={args.n_perm}, seed={args.seed})...")
    df_1c, meta_1c = run_null_across_cohort_joint(prep, n_perm=args.n_perm, seed=args.seed)
    df_1c.to_csv(out_dir / "null_1c_across_cohort_joint.csv", index=False)

    print("Fetching/loading 250 expressed background genes from UCSC Xena Toil for Null 2...")
    bg_expr = fetch_or_load_background_genes(
        cohorts, DATA_DIR, out_dir / "toil_background_250genes_cache.npz", n_target_genes=250, seed=args.seed
    )
    print(f"Running Null 2 (random size-matched 17-gene panels, N={args.n_perm}, seed={args.seed}, pool={bg_expr.shape[1]} genes)...")
    df_2, meta_2 = run_null_random_gene_sets(cohorts, bg_expr, n_perm=args.n_perm, seed=args.seed)
    df_2.to_csv(out_dir / "null_2_random_gene_sets.csv", index=False)

    hypergeom_meta = exact_hypergeometric_tertile_benchmark(n_cohorts=len(cohorts), k_top=9)

    # 3. Joint Stratified Bootstrap (Uncertainty Propagation into Cutoffs, Ranks, and Intersections)
    print(f"Running Joint Stratified Tumor+Normal Bootstrap (B={args.n_boot}, seed={args.seed})...")
    df_boot, meta_boot = run_joint_bootstrap_stability(prep, n_boot=args.n_boot, seed=args.seed)
    df_boot.to_csv(out_dir / "joint_bootstrap_stability.csv", index=False)

    # 4. Task 2: TCGA-RPPA Protein-Level Validation
    print("Running Task 2: TCGA Pan-Cancer RPPA protein-level validation...")
    cov_df = build_rppa_coverage_table()
    cov_df.to_csv(out_dir / "rppa_32gene_coverage.csv", index=False)
    rppa_df = fetch_or_load_rppa_matrix(out_dir / "tcga_rppa_5proteins.tsv.gz")
    rppa_gene_df, rppa_cohort_df, meta_rppa = evaluate_rppa_concordance(
        cohorts, rppa_df, baseline_summary, min_cohort_samples=10
    )
    rppa_gene_df.to_csv(out_dir / "rppa_gene_concordance.csv", index=False)
    rppa_cohort_df.to_csv(out_dir / "rppa_cohort_comparison.csv", index=False)

    # 5. Save master JSON summary
    master = {
        "seed": args.seed,
        "n_permutations": args.n_perm,
        "n_bootstrap": args.n_boot,
        "hypergeometric_tertile_benchmark": hypergeom_meta,
        "null_1a_within_cohort_tn": meta_1a,
        "null_1b_across_cohort_tumor": meta_1b,
        "null_1c_across_cohort_joint": meta_1c,
        "null_2_random_gene_sets": meta_2,
        "joint_bootstrap_stability": meta_boot,
        "rppa_protein_validation": meta_rppa,
    }
    (out_dir / "validation_summary.json").write_text(json.dumps(master, indent=2) + "\n")
    print(f"Done. All outputs written to {out_dir}")


if __name__ == "__main__":
    main()
