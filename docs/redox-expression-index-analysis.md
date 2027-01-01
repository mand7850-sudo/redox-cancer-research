# Exploratory Redox-Expression Index & TLR2 Analysis (v1.1)

**Date:** December 31, 2026  
**Status:** Completed & Verified in Repository (v1.1; exploratory and hypothesis-generating only)  
**Historical v1.0.1 Record:** Preserved untouched at [`docs/redox-window-analysis.md`](redox-window-analysis.md) (Zenodo DOI [`10.5281/zenodo.25855757`](https://doi.org/10.5281/zenodo.25855757)).

---

## 1. v1.1 Nomenclature Change & Alias Traceability

In v1.1 (December 31, 2026), the primary composite transcriptomic metric was renamed from **Predicted Redox Window Score** (v1.0.1) to **Exploratory Redox-Expression Index** (`redox_expression_index`). The earlier term implied a validated therapeutic window, which bulk RNA-seq cannot establish.

All v1.0.1 result tables (`analysis/results/`), figures (`analysis/figures/`), and documentation (`docs/redox-window-analysis.md`) are preserved untouched. Regenerated v1.1 tables and figures carrying the new labels are stored alongside them in `analysis/results/v1.1/` and `analysis/figures/v1.1/`, with backward-compatible v1.0.1 column aliases retained in code and CSV outputs:

| v1.1 Primary Column Name | Preserved v1.0.1 Alias (Renamed 2026-12-31) | Meaning |
|---|---|---|
| `redox_expression_index` | `redox_window_score` | Per-sample composite: $0.5 \cdot Z(\text{clearance\_deficit}) + 0.5 \cdot Z(\text{iron\_shift})$ |
| `redox_expression_index_median` | `redox_median` | Cohort median exploratory redox-expression index |
| `rank_redox_index` | `rank_redox` | Cohort rank (1 = highest index among 27 TCGA cohorts) |
| `redox_expression_index_cat_weighted_median` | `redox_cat_weighted_median` | Sensitivity variant weighting `CAT` at 1/3 |
| `redox_expression_index_with_ferritin_median` | `redox_with_ferritin_median` | Sensitivity variant adding `FTH1` and `FTL` |

---

## 2. Primary Clinical Benchmark Discrepancy (Preserved Contradictory Finding)

The most important methodological result of this analysis is where the transcript-level index **disagrees** with human clinical trial benchmarks:

- **Pancreatic adenocarcinoma (PAAD) ranks 27th of 27** on the exploratory redox-expression index, despite PAAD holding the strongest randomized clinical survival signal for adjunctive intravenous pharmacological ascorbate (**Bodeker et al., *Redox Biol* 2024, PMID `39369582`**: median overall survival **16.0 vs. 8.3 months**, HR = 0.46, 90% CI 0.23–0.92, $P = 0.030$; n = 36 randomized, 34 treated).
- **Glioblastoma (GBM) ranks 20th of 27**, despite T2\*-MRI iron-stratified clinical PFS signals (**Petronek et al., *Clin Cancer Res* 2024, PMID `37773633`**).
- By contrast, in unselected metastatic colorectal cancer, the 442-patient phase III VITALITY trial missed its primary progression-free survival endpoint (**Wang et al., *Clin Cancer Res* 2022, PMID `35929990`**: median PFS 8.6 vs. 8.3 months, HR = 0.86, $P = 0.10$).

This disagreement is surfaced in the manuscript abstract (`manuscript/manuscript.md`) and preserved without post-hoc adjustment. It is consistent with bulk mRNA expression being a weak proxy for catalase/peroxiredoxin enzyme activity, intracellular labile iron pools, and tumor-stroma composition.

---

## 3. Updated v1.1 Figures

![Exploratory Redox-Expression Index Across 27 TCGA Tumor Types](../analysis/figures/v1.1/fig1_redox_expression_index_ranking.svg)

![32-Gene Tumor vs. Matched Normal Differential Expression Heatmap](../analysis/figures/v1.1/fig2_gene_heatmap.svg)

![Exploratory Redox-Expression Index vs. Bulk Tumor-Tissue TLR2 Expression](../analysis/figures/v1.1/fig3_redox_expression_index_vs_tlr2_overlap.svg)

---

## 4. Sensitivity Stress-Tests & Candidate Revision

Full sensitivity tables and scripts are documented in [`../analysis/SENSITIVITY.md`](../analysis/SENSITIVITY.md). Summary of the three reviewer stress-tests applied to the baseline top-tertile overlap cohorts (CESC, HNSC, KIRC):

1. **Myeloid/macrophage infiltration confound:** Bulk `TLR2` is measured in mixed tumor tissue and cannot establish which cell compartment expresses the receptor. Across 8,732 tumors, bulk `TLR2` correlates with myeloid markers at $\rho = 0.721$. In **KIRC**, $\rho = 0.811$ (myeloid-adjusted `TLR2` rank drops **#4 → #15**). In **HNSC**, $\rho = 0.384$ (adjusted `TLR2` rank rises **#5 → #3**).
2. **Absolute tumor `CAT` transcript expression vs. tumor-to-normal ratio:** The normal tissue's 14-gene clearance baseline correlates with the tumor-vs-normal 14-gene clearance deficit across all 27 cohorts at $\rho = 0.838$; the catalase-specific correlation (normal `CAT` baseline vs. `CAT` deficit) is $\rho = 0.587$. The two correlations are not interchangeable. **KIRC** drops from normal kidney's extreme baseline yet retains **~91 TPM absolute tumor `CAT` transcript expression** (#5 highest of 27). On absolute tumor expression, KIRC's rank changes from **#3 → #12** on 14-gene clearance deficit, **#8 → #23** on catalase-specific deficit, and **#8 → #23** on the composite exploratory redox-expression index. **CESC** (3rd lowest) and **HNSC** (4th lowest) have low absolute tumor `CAT` transcript expression.
3. **Within-TCGA adjacent-normal check (removing GTEx platform confound):** Rankings agree with pooled normals at $\rho = 0.68$ overall ($\rho = 0.81$ on clearance deficit). **CESC** has only $n_{\text{adj}} = 3$ adjacent normals and cannot be verified within TCGA. **HNSC** ranks **#3 of 16** eligible cohorts.

**Result:** **KIRC** is downgraded as confounded on both axes, **CESC** is flagged as unverifiable within TCGA, and **HNSC** is the sole overlap cohort surviving all three checks (strictly exploratory). KIRC is retained as a **secondary mechanistic comparator**, not dropped: that its bulk `TLR2` signal is myeloid-associated is itself informative for a mechanism that runs partly through immune activation, but that signal cannot be presented as demonstrated malignant-cell `TLR2` expression.

## Interpretive limits (final consistency pass, December 31, 2026)

- `CAT` values in this analysis are transcript expression (RNA-seq), not catalase enzyme activity.
- Mathematical coupling may contribute to correlations involving normal-tissue baselines, because the tumor-versus-normal deficit is computed from the normal baseline.
- Bulk `TLR2` expression cannot establish malignant-cell expression.
- Myeloid-adjusted regression is not direct cell-type deconvolution.
- HNSC surviving these sensitivity checks does not establish therapeutic sensitivity. HNSC remains the strongest remaining exploratory overlap candidate; CESC is insufficiently supported by adjacent-normal sampling; KIRC is a secondary mechanistic comparator.
- The exploratory redox-expression index is not a validated predictive biomarker. It was not adjusted to improve agreement with clinical observations.
- The PAAD discrepancy with Bodeker et al., 2024 (PMID 39369582; 36 randomized, 34 received assigned treatment; median overall survival 16.0 vs. 8.3 months; HR 0.46, 90% CI 0.23–0.92, P = 0.030) is a methodological finding and limitation. The trial was small and needs confirmation, and transcriptomic cohorts differ from clinical trial populations. The disagreement is not clinical validation and not biological falsification. The negative VITALITY findings are retained.
