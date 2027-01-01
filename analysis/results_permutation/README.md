# Permutation Null Validation, Uncertainty Propagation, and TCGA-RPPA Protein Check

**Date:** January 1, 2027  
**Random seed:** `42` (matching baseline v1.1 pipeline)  
**Permutations / Bootstrap resamples:** `N = 2,000` per null model; `B = 2,000` joint stratified tumor+normal bootstrap resamples  
**Entry point:** `analysis/run_permutation_and_rppa.py`  
**Core modules:** `analysis/src/permutation.py`, `analysis/src/rppa_validation.py`  
**Archived pipeline untouched:** No files in `analysis/src/scoring.py`, `analysis/run_all.py`, or `analysis/results/` were modified.

---

## Why Multiple Null Models Were Run

A single permutation scheme cannot answer every statistical objection to the 27-cohort exploratory redox-expression index ranking and its top-tertile Redox × `TLR2` intersection (`in_top_tertile_both`). We therefore implemented four complementary nulls plus a joint stratified bootstrap, rerunning the **entire** downstream pipeline inside every iteration (normal medians, per-sample deficits, global Z-standardization across all 8,732 primary tumors, cohort medians, cohort ranks, 2/3-quantile cutoffs, and top-tertile intersection):

1. **Null 1A — Within-Cohort Tumor-vs-Normal Label Permutation (`null_1a_within_cohort_tn.csv`):** Pools each cohort's primary tumors and matched normals and permutes tumor/normal labels (preserving $n_T, n_N$). Tests whether observed redox scores and intersections exceed sampling noise when tumors do not differ from their matched normal tissue.
2. **Null 1B — Across-Cohort Tumor-Label Permutation with Fixed Normals (`null_1b_across_cohort_tumor.csv`):** Permutes cohort labels across all 8,732 primary tumors (preserving each cohort's $n_T$) while keeping each organ's real normal-tissue reference fixed. Separates **tumor-specific biology** from **normal-tissue baseline artifacts** (crucial for PAAD and KIRC).
3. **Null 1C — Across-Cohort Joint Label Permutation (`null_1c_across_cohort_joint.csv`):** Independently permutes cohort labels across all 8,732 primary tumors and across all pooled normals (preserving $n_T, n_N$). Full tissue-identity exchangeability null; benchmarked against the exact combinatorial $\text{Hypergeometric}(N=27, K=9, n=9)$ distribution.
4. **Null 2 — Random Size-Matched 17-Gene Panel Permutation (`null_2_random_gene_sets.csv`):** Draws 14 random negative-sign genes and 3 random signed genes ($+1, +1, -1$) from a deterministic 248-gene expressed genome-wide background pool in the same UCSC Xena Toil dataset (`toil_background_250genes_cache.npz`). Tests whether the 17-gene MARNOX redox panel itself is biologically special compared with random 17-gene panels.
5. **Joint Stratified Tumor + Normal Bootstrap (`joint_bootstrap_stability.csv`):** Resamples both tumors and matched normals with replacement within every cohort and propagates uncertainty into global Z-scores, cohort ranks, 2/3-quantile cutoffs, baseline `in_top_tertile_both`, and the multi-stage sensitivity screen (myeloid-adjusted `TLR2` + absolute tumor redox + within-TCGA adjacent-normal verifiability).
6. **TCGA-RPPA Protein-Level Validation (`rppa_32gene_coverage.csv`, `rppa_gene_concordance.csv`, `rppa_cohort_comparison.csv`):** Checks antibody coverage and mRNA-vs-protein concordance for all 32 MARNOX panel genes against UCSC Xena PanCanAtlas `TCGA-RPPA-pancan-clean.xena` (Synapse `syn4216793.3`; 258 antibodies, 7,744 TCGA samples; cached 5-protein extract at `tcga_rppa_5proteins.tsv.gz`).

---

## How to Rerun Deterministically

From the `analysis/` directory:

```bash
python run_permutation_and_rppa.py --n-perm 2000 --n-boot 2000 --seed 42
```

If `results_permutation/toil_background_250genes_cache.npz` and `results_permutation/tcga_rppa_5proteins.tsv.gz` are present, the script runs completely offline and reproduces all CSV and JSON outputs identically. To run the test suite (existing + new tests):

```bash
pytest -v -rs
```

---

## Output Files

| File | Contents |
|---|---|
| `validation_summary.json` | Master summary of all 4 nulls, exact hypergeometric benchmark, joint bootstrap stability, and RPPA validation |
| `null_1a_within_cohort_tn.csv` | Per-cohort null distribution, percentile, and empirical p-values under Null 1A |
| `null_1b_across_cohort_tumor.csv` | Per-cohort null distribution, percentile, and empirical p-values under Null 1B |
| `null_1c_across_cohort_joint.csv` | Per-cohort null distribution, percentile, and empirical p-values under Null 1C |
| `null_2_random_gene_sets.csv` | Per-cohort null distribution, percentile, and empirical p-values under Null 2 (random 17-gene panels) |
| `joint_bootstrap_stability.csv` | Joint bootstrap 95% CIs for scores, ranks, cutoffs, and top-tertile / multi-stage survival probabilities |
| `rppa_32gene_coverage.csv` | Exact RPPA antibody coverage map for all 32 MARNOX panel genes |
| `rppa_gene_concordance.csv` | Sample-level and cohort-level mRNA-vs-protein Spearman/Pearson correlations and top disagreements |
| `rppa_cohort_comparison.csv` | Per-cohort mRNA vs. RPPA medians, ranks, and 3-protein proxy composite comparison |
| `MANUSCRIPT_SUMMARY.md` | Manuscript-ready prose summary of permutation null, RPPA protein check, and PAAD tension |
