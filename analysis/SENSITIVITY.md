# Sensitivity Stress-Test of the Project MARNOX TCGA/GTEx Redox Ranking

**Date:** December 31, 2026  
**Random seed:** `42` (matching baseline pipeline)  
**Baseline reproduced:** Yes — all 6 existing `pytest` tests pass (`27` TCGA primary tumor cohorts, `8,732` primary tumor samples, cached UCSC Xena Toil RSEM TPM matrix `data/toil_32genes_rsem_tpm.tsv.gz`).  
**Scope:** Tests three concrete peer-reviewer objections against the published cohort ranking (`analysis/docs_redox-window-analysis.md` and `analysis/README.md`) without altering the existing pipeline or manuscript, plus a verified-PMID review of the fourth limitation (mRNA vs. protein vs. enzyme activity).

---

## Executive Verdicts

| Objection | Verdict | Does KIRC Survive? | Key Numbers |
|---|---|---|---|
| **1. Immune / Myeloid Confound on Bulk `TLR2`** | **Confirmed — severe in KIRC, moderate in LUSC/CESC, weak in HNSC.** | **No.** KIRC's high bulk `TLR2` (#4 of 27) is heavily driven by infiltrating myeloid cells. | KIRC within-cohort $\rho(\text{TLR2}, \text{core myeloid}) = 0.811$ ($R^2 = 0.578$); myeloid-adjusted TLR2 rank drops **#4 → #15**. HNSC holds up best ($\rho = 0.384$, $R^2 = 0.177$; adjusted rank **#5 → #3**). CESC ($\rho = 0.524$; adjusted **#9 → #5**) and LUSC ($\rho = 0.580$; adjusted **#6 → #7**) show moderate confounding. |
| **2. Absolute Tumor Clearance vs. Normal-Tissue Ratio** | **Confirmed — ratio deficit is strongly driven by normal-tissue baseline (14-gene clearance: normal baseline vs. tumor-normal deficit $\rho = 0.838$; catalase-specific: normal `CAT` vs. `CAT` deficit $\rho = 0.587$).** | **No.** KIRC's apparent clearance deficit is largely a normal-kidney baseline effect. | Normal kidney has the **#2 highest `CAT`** (7.56 $\log_2$, ~189 TPM) and **#3 highest 14-gene clearance** (7.19 $\log_2$). On **absolute tumor expression**, KIRC drops **#3 → #12** (14-gene clearance), **#8 → #23** (tumor `CAT`, still ~91 TPM), and **#8 → #23** (absolute redox composite). CESC (**#2 → #4** abs composite, **#3** abs `CAT`) and HNSC (**#6 → #5** abs composite, **#4** abs `CAT`) survive far better. |
| **3. TCGA vs. GTEx Platform Confound** | **Partially mitigated — within-TCGA ranking is moderately consistent ($\rho = 0.679$), but 11 of 27 cohorts lack sufficient adjacent normals.** | **Yes (within-TCGA ratio survives, though still subject to Objections 1 & 2).** | Across the 16 cohorts with $\ge 10$ TCGA Solid Tissue Normals, pooled vs. within-TCGA redox $\rho = 0.679$ ($p = 3.79 \times 10^{-3}$), clearance $\rho = 0.809$, `CAT` $\rho = 0.841$, iron $\rho = 0.944$. KIRC ($n_{\text{adj}}=72$, 72 matched pairs) moves only **#4 → #6** of 16 and stays in the top-tertile Redox × TLR2 overlap alongside HNSC (#3 of 16). **CESC ($n_{\text{adj}}=3$) cannot be verified within TCGA.** |
| **4. mRNA $\neq$ Protein $\neq$ Enzyme Activity** | **Fundamental non-computational ceiling.** | **Cannot be cleared by RNA-seq alone.** | Direct wet-lab measurement of intracellular $H_2O_2$ removal rate ($k_{\text{cell}}$) and catalase/PRDX activity is mandatory before cohort claims can be treated as predictive (verified PMIDs below). |

**Overall Takeaway:** The baseline pipeline actually ranked **KIRC #8** on composite redox window (behind PCPG #1, CESC #2, ACC #3, BLCA #4, UCS #5, HNSC #6, UCEC #7), **#4** on `TLR2`, and highlighted KIRC as the "best-powered solid overlap" in the top-tertile Redox × TLR2 intersection (mean rank 6.0, alongside CESC 5.5 and HNSC 5.5). Stress-testing shows that **KIRC's prominence collapses under Objections 1 and 2**: its high bulk `TLR2` is predominantly a myeloid-infiltration readout ($\rho = 0.811$), and its tumors still express high absolute `CAT` transcript expression (~91 TPM, #23 lowest of 27). **HNSC** is the single cohort that best survives all three computational stress tests (already within-TCGA normal $n=44$, weakest myeloid confound $\rho = 0.384$, #4 lowest absolute tumor `CAT`, #5 absolute redox composite).

---

## Baseline Pipeline Summary

- **Data source:** UCSC Xena Toil RNA-seq Recompute (`TcgaTargetGtex_rsem_gene_tpm`, version `2016-09-03`, units $\log_2(\text{TPM} + 0.001)$, GENCODE v23). All data are **cached locally** in `analysis/data/` with SHA-256 checksums (`MANIFEST.json`, `SHA256SUMS.txt`).
- **Cached expression matrix:** `data/toil_32genes_rsem_tpm.tsv.gz` contains 32 pre-selected genes across 19,131 samples; `build_cohorts(..., normal_mode="pooled")` assembles 27 TCGA primary tumor cohorts (`8,732` primary tumors) paired with pooled GTEx Normal Tissue + TCGA Solid Tissue Normal ($n_{\text{normal}} \ge 10$).
- **Composite score:** For each tumor sample $i$ in cohort $c$:
  - `clearance_deficit` = mean of $-(x_{i,g} - \text{median\_normal}_{c,g})$ across 14 peroxide-clearance genes (`CAT`, `PRDX1–6`, `GPX1–4`, `TXN`, `TXNRD1`, `G6PD`).
  - `iron_shift` = mean of $+\Delta\text{TFRC}, +\Delta\text{STEAP3}, -\Delta\text{SLC40A1}$ vs. matched normal median.
  - `redox_window_score` = $0.5 \cdot Z(\text{clearance\_deficit}) + 0.5 \cdot Z(\text{iron\_shift})$, standardized across all 8,732 primary tumors.
  - `TLR2` is scored separately on raw tumor $\log_2(\text{TPM}+0.001)$ to form the 2D Redox × TLR2 intersection.

---

## Sensitivity 1: Immune / Myeloid Infiltration Confound (`sensitivity_immune.py`)

**Methodological note:** Because `toil_32genes_rsem_tpm.tsv.gz` only stores 32 genes, `sensitivity_immune.py` fetched 13 established myeloid/leukocyte markers from the exact same UCSC Xena Toil dataset (`CD68`, `CSF1R`, `ITGAM`/CD11b, `AIF1`/IBA1, `CD14`, `FCGR3A`/CD16, `LYZ`, `S100A8`, `S100A9`, `CD163`, `MRC1`, `MS4A6A`, `PTPRC`/CD45) and cached them locally at `data/toil_myeloid_markers_rsem_tpm.tsv.gz`. We constructed a 4-gene **core myeloid signature** (mean of `CD68`, `CSF1R`, `ITGAM`, `AIF1`) and a 6-gene **monocyte signature** (mean of `CD14`, `FCGR3A`, `LYZ`, `S100A8`, `S100A9`, `CSF1R`). This is a **bulk-RNA marker-correlation proxy**, not single-cell deconvolution.

### Key Findings
- **Pan-cancer sample level ($n = 8,732$):** $\rho(\text{TLR2}, \text{core myeloid}) = 0.721$ ($R^2 = 0.526$); $\rho(\text{TLR2}, \text{monocyte}) = 0.688$.
- **Cohort-median level ($n = 27$):** $\rho = 0.757$ ($p = 4.87 \times 10^{-6}$) for both core myeloid and monocyte signatures.
- **Within-cohort median $\rho$ across 27 cohorts:** `CD68` = 0.589, `CSF1R` = 0.684, `ITGAM` = 0.642, `AIF1` = 0.582, **core myeloid = 0.692**, **monocyte = 0.642**. Thirteen of 27 cohorts have within-cohort $\rho \ge 0.70$.
- **Focus cohorts:**
  - **KIRC ($n=530$):** Severely confounded. KIRC is the #3 most myeloid-infiltrated tumor in TCGA, and within KIRC `TLR2` tracks macrophage/myeloid markers tightly ($\rho_{\text{core}} = 0.811$, $\rho_{\text{CSF1R}} = 0.778$, $\rho_{\text{ITGAM}} = 0.763$, $\rho_{\text{AIF1}} = 0.743$, $\rho_{\text{CD68}} = 0.580$, $\rho_{\text{monocyte}} = 0.724$; $R^2 = 0.578$). Regressing out myeloid infiltration drops KIRC's `TLR2` rank from **#4 to #15**.
  - **HNSC ($n=518$):** Weakest myeloid confound among the top overlap cohorts ($\rho_{\text{core}} = 0.384$, $\rho_{\text{monocyte}} = 0.331$, $R^2 = 0.177$). Myeloid-adjusted `TLR2` rank actually **rises from #5 to #3**, which is compatible with a smaller myeloid contribution, but bulk RNA cannot establish that the remaining `TLR2` signal comes from malignant cells rather than another non-myeloid compartment.
  - **CESC ($n=304$):** Moderate confound ($\rho_{\text{core}} = 0.524$, $\rho_{\text{monocyte}} = 0.519$, $R^2 = 0.290$); myeloid-adjusted `TLR2` rank rises **#9 → #5**.
  - **LUSC ($n=498$):** Moderate confound ($\rho_{\text{core}} = 0.580$, $\rho_{\text{monocyte}} = 0.524$, $R^2 = 0.338$); myeloid-adjusted `TLR2` rank stays nearly flat (**#6 → #7**).

### Full 27-Cohort Immune Confound Table (Sorted by Baseline `TLR2` Rank)

| Code | n | TLR2 Rank (Raw) | Myeloid Rank | TLR2 Rank (Myeloid-Adj) | ρ(CD68) | ρ(CSF1R) | ρ(ITGAM) | ρ(AIF1) | ρ(Core Myeloid) | ρ(Monocyte) | R²(Myeloid) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| LAML | 173 | #1 | #1 | #1 | 0.619 | 0.491 | 0.515 | 0.235 | 0.619 | 0.643 | 0.353 |
| LUAD | 513 | #2 | #4 | #6 | 0.398 | 0.626 | 0.642 | 0.581 | 0.617 | 0.432 | 0.397 |
| GBM | 153 | #3 | #2 | #12 | 0.839 | 0.863 | 0.808 | 0.752 | 0.898 | 0.820 | 0.842 |
| **KIRC** | 530 | #4 | #3 | #15 | 0.580 | 0.778 | 0.763 | 0.743 | **0.811** | 0.724 | 0.578 |
| **HNSC** | 518 | #5 | #12 | #3 | 0.330 | 0.396 | 0.262 | 0.292 | **0.384** | 0.331 | 0.177 |
| **LUSC** | 498 | #6 | #10 | #7 | 0.490 | 0.554 | 0.527 | 0.531 | **0.580** | 0.524 | 0.338 |
| PAAD | 178 | #7 | #5 | #13 | 0.651 | 0.774 | 0.747 | 0.702 | 0.800 | 0.688 | 0.679 |
| ESCA | 181 | #8 | #15 | #4 | 0.373 | 0.456 | 0.441 | 0.416 | 0.522 | 0.363 | 0.275 |
| **CESC** | 304 | #9 | #16 | #5 | 0.446 | 0.532 | 0.392 | 0.392 | **0.524** | 0.519 | 0.290 |
| BRCA | 1092 | #10 | #8 | #14 | 0.606 | 0.706 | 0.610 | 0.587 | 0.703 | 0.616 | 0.473 |
| KIRP | 288 | #11 | #7 | #16 | 0.384 | 0.782 | 0.793 | 0.718 | 0.781 | 0.712 | 0.602 |
| THCA | 504 | #12 | #17 | #8 | 0.518 | 0.606 | 0.615 | 0.526 | 0.604 | 0.640 | 0.340 |
| LGG | 509 | #13 | #6 | #23 | 0.783 | 0.798 | 0.792 | 0.792 | 0.843 | 0.740 | 0.717 |
| KICH | 66 | #14 | #27 | #2 | 0.652 | 0.684 | 0.662 | 0.627 | 0.692 | 0.602 | 0.444 |
| BLCA | 407 | #15 | #21 | #9 | 0.650 | 0.597 | 0.534 | 0.582 | 0.641 | 0.638 | 0.417 |
| STAD | 414 | #16 | #11 | #19 | 0.550 | 0.626 | 0.642 | 0.539 | 0.676 | 0.642 | 0.462 |
| UCEC | 180 | #17 | #23 | #10 | 0.416 | 0.610 | 0.637 | 0.418 | 0.581 | 0.543 | 0.326 |
| OV | 419 | #18 | #14 | #18 | 0.848 | 0.862 | 0.868 | 0.818 | 0.898 | 0.786 | 0.824 |
| TGCT | 148 | #19 | #9 | #26 | 0.777 | 0.872 | 0.647 | 0.804 | 0.858 | 0.846 | 0.730 |
| SKCM | 102 | #20 | #13 | #20 | 0.095 | 0.580 | 0.611 | 0.534 | 0.557 | 0.488 | 0.417 |
| UCS | 57 | #21 | #20 | #17 | 0.590 | 0.748 | 0.673 | 0.506 | 0.712 | 0.739 | 0.514 |
| ACC | 77 | #22 | #26 | #11 | 0.461 | 0.548 | 0.530 | 0.495 | 0.544 | 0.523 | 0.376 |
| COAD | 288 | #23 | #19 | #22 | 0.589 | 0.770 | 0.805 | 0.702 | 0.784 | 0.770 | 0.595 |
| READ | 92 | #24 | #18 | #24 | 0.594 | 0.734 | 0.766 | 0.733 | 0.783 | 0.775 | 0.628 |
| PRAD | 495 | #25 | #25 | #21 | 0.693 | 0.870 | 0.800 | 0.723 | 0.837 | 0.813 | 0.729 |
| PCPG | 177 | #26 | #24 | #25 | 0.736 | 0.757 | 0.769 | 0.724 | 0.811 | 0.714 | 0.665 |
| LIHC | 369 | #27 | #22 | #27 | 0.504 | 0.667 | 0.584 | 0.539 | 0.670 | 0.619 | 0.483 |

**Plain-language verdict (Objection 1):** The reviewer is **right** for bulk `TLR2` overall and **decisively right** for KIRC. In KIRC, bulk `TLR2` is mostly measuring macrophage/myeloid infiltration rather than tumor-cell `TLR2`. (Nuance: if PSK works primarily by activating TLR2 on infiltrating myeloid/antigen-presenting cells rather than on cancer cells directly, myeloid-driven `TLR2` could still be biologically relevant in vivo — but that is an *immune-compartment* hypothesis that cannot be tested in an immune-free cell-line dish, and the current documentation does not distinguish tumor-cell from myeloid `TLR2`.)

---

## Sensitivity 2: Absolute Tumor Clearance vs. Tumor-to-Normal Ratio (`sensitivity_absolute.py`)

### Key Findings
- **The ratio deficit is heavily driven by the normal-tissue baseline:** Across all 27 cohorts, the normal tissue's 14-gene clearance baseline correlates with the tumor-vs-normal clearance deficit at **$\rho = 0.838$ ($p = 5.06 \times 10^{-8}$)**, and normal `CAT` correlates with `CAT` deficit at **$\rho = 0.587$ ($p = 1.28 \times 10^{-3}$)**.
- **Ratio deficit barely correlates with absolute tumor clearance:** Re-ranking on absolute tumor 14-gene clearance vs. ratio 14-gene clearance deficit gives **$\rho = 0.283$ ($p = 0.153$, non-significant)**. Ratio vs. absolute `CAT` is $\rho = 0.499$ ($p = 0.008$); baseline vs. absolute composite is $\rho = 0.471$ ($p = 0.013$).
- **KIRC does NOT survive:** Normal kidney has the **#2 highest `CAT`** in the dataset (7.56 $\log_2$, ~189 TPM, behind only liver at 7.73 $\log_2$) and the **#3 highest 14-gene clearance** (7.19 $\log_2$). Even after dropping by 1.05 $\log_2$ units, KIRC tumors still sit at **6.51 $\log_2$ (~91 TPM) for `CAT` — the #23 lowest (#5 highest) of all 27 tumor types**. On absolute 14-gene clearance KIRC drops **#3 → #12**, and on absolute redox composite KIRC drops **#8 → #23**.
- **HNSC and CESC survive much better on `CAT` and composite:** CESC has genuinely low absolute tumor `CAT` (4.50 $\log_2$, ~23 TPM, **#3 lowest**) and ranks **#4** on absolute composite (though #15 on 14-gene clearance due to high `PRDX`/`TXN`). HNSC has **#4 lowest absolute tumor `CAT`** (4.58 $\log_2$, ~24 TPM) and rises to **#5** on absolute composite (#16 on 14-gene clearance).
- **LUSC drops sharply on 14-gene clearance (#15 → #26)** because of strong compensatory `PRDX`/`TXN`/`G6PD` expression, even though its absolute tumor `CAT` remains fairly low (5.14 $\log_2$, #8 lowest).

### Table 2A: All 27 Cohorts Ranked by Absolute Tumor 14-Gene Clearance (Lowest = #1)

| Abs Clear14 Rank | Code | Normal CAT (log2 / TPM) | Normal CAT Rank (High→Low) | Normal Clear14 (log2) | Normal Clear14 Rank | Tumor CAT (log2 / TPM) | Ratio CAT Rank → Abs CAT Rank | Tumor Clear14 (log2) | Ratio Clear14 Rank → Abs Clear14 Rank | Baseline Redox Rank → Abs Redox Rank |
|---:|---|---:|---:|---:|---:|---:|:---:|---:|:---:|:---:|
| **#1** | LAML | 5.43 (43) | #21 | 4.50 | #27 | 8.37 (331) | #27 → #27 | 5.95 | #26 → #1 | #14 → #1 |
| **#2** | LGG | 3.90 (15) | #26 | 5.55 | #25 | 5.27 (39) | #25 → #12 | 6.21 | #22 → #2 | #25 → #8 |
| **#3** | PCPG | 6.71 (104) | #7 | 6.97 | #6 | 3.60 (12) | #1 → #1 | 6.26 | #1 → #3 | #1 → #6 |
| **#4** | SKCM | 6.09 (68) | #13 | 6.43 | #19 | 4.64 (25) | #6 → #5 | 6.36 | #10 → #4 | #12 → #3 |
| **#5** | ACC | 6.70 (104) | #8 | 6.97 | #7 | 4.97 (31) | #2 → #7 | 6.38 | #2 → #5 | #3 → #17 |
| **#6** | UCS | 5.93 (61) | #14 | 6.29 | #21 | 4.91 (30) | #9 → #6 | 6.48 | #13 → #6 | #5 → #9 |
| **#7** | GBM | 3.90 (15) | #25 | 5.55 | #24 | 5.47 (44) | #26 → #15 | 6.50 | #25 → #7 | #20 → #2 |
| **#8** | OV | 5.44 (43) | #20 | 6.17 | #23 | 5.33 (40) | #17 → #14 | 6.60 | #16 → #8 | #13 → #11 |
| **#9** | BRCA | 7.05 (132) | #3 | 6.88 | #11 | 5.54 (47) | #4 → #17 | 6.66 | #6 → #9 | #11 → #14 |
| **#10** | KICH | 6.83 (114) | #6 | 7.21 | #2 | 7.27 (154) | #24 → #26 | 6.67 | #4 → #10 | #9 → #18 |
| **#11** | PRAD | 5.81 (56) | #16 | 6.76 | #14 | 5.78 (55) | #19 → #21 | 6.69 | #11 → #11 | #21 → #20 |
| **#12** | **KIRC** | 7.56 (189) | #2 | 7.19 | #3 | 6.51 (91) | #8 → #23 | 6.75 | #3 → #12 | #8 → #23 |
| **#13** | UCEC | 5.92 (61) | #15 | 6.32 | #20 | 5.16 (36) | #12 → #9 | 6.81 | #17 → #13 | #7 → #12 |
| **#14** | THCA | 6.97 (126) | #4 | 6.95 | #9 | 6.99 (127) | #20 → #24 | 6.86 | #9 → #14 | #17 → #25 |
| **#15** | **CESC** | 6.15 (71) | #11 | 6.80 | #12 | 4.50 (23) | #3 → #3 | 6.86 | #14 → #15 | #2 → #4 |
| **#16** | **HNSC** | 4.71 (26) | #24 | 7.05 | #5 | 4.58 (24) | #16 → #4 | 6.91 | #8 → #16 | #6 → #5 |
| **#17** | KIRP | 6.86 (116) | #5 | 7.22 | #1 | 5.95 (62) | #11 → #22 | 6.93 | #7 → #17 | #18 → #27 |
| **#18** | BLCA | 6.12 (70) | #12 | 7.17 | #4 | 5.17 (36) | #10 → #10 | 6.95 | #5 → #18 | #4 → #7 |
| **#19** | TGCT | 3.85 (14) | #27 | 6.20 | #22 | 3.65 (13) | #14 → #2 | 6.99 | #23 → #19 | #24 → #21 |
| **#20** | STAD | 5.47 (44) | #19 | 6.49 | #18 | 5.60 (48) | #22 → #18 | 7.04 | #18 → #20 | #23 → #15 |
| **#21** | ESCA | 5.17 (36) | #22 | 6.69 | #15 | 5.21 (37) | #21 → #11 | 7.08 | #21 → #21 | #16 → #10 |
| **#22** | LUAD | 6.67 (101) | #9 | 6.95 | #8 | 5.53 (46) | #7 → #16 | 7.09 | #12 → #22 | #15 → #16 |
| **#23** | PAAD | 4.91 (30) | #23 | 5.16 | #26 | 5.32 (40) | #23 → #13 | 7.10 | #27 → #23 | #27 → #24 |
| **#24** | COAD | 5.78 (55) | #17 | 6.61 | #16 | 5.60 (48) | #15 → #19 | 7.32 | #20 → #24 | #19 → #19 |
| **#25** | READ | 5.71 (52) | #18 | 6.57 | #17 | 5.65 (50) | #18 → #20 | 7.34 | #24 → #25 | #22 → #22 |
| **#26** | **LUSC** | 6.63 (99) | #10 | 6.94 | #10 | 5.14 (35) | #5 → #8 | 7.40 | #15 → #26 | #10 → #13 |
| **#27** | LIHC | 7.73 (213) | #1 | 6.79 | #13 | 7.25 (152) | #13 → #25 | 7.49 | #19 → #27 | #26 → #26 |

### Table 2B: All 27 Cohorts Ranked by Baseline Ratio 14-Gene Clearance Deficit (Largest Drop = #1)

| Ratio Clear14 Rank | Code | Baseline Redox Rank | Ratio Clear14 Deficit | Abs Tumor Clear14 (log2) | Abs Clear14 Rank | Shift (Abs − Ratio) | Ratio CAT Deficit | Abs CAT Rank |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| #1 | PCPG | #1 | +0.729 | 6.26 | #3 | +2 | +3.11 | #1 |
| #2 | ACC | #3 | +0.616 | 6.38 | #5 | +3 | +1.73 | #7 |
| #3 | **KIRC** | #8 | +0.418 | 6.75 | #12 | +9 | +1.05 | #23 |
| #4 | KICH | #9 | +0.400 | 6.67 | #10 | +6 | -0.44 | #26 |
| #5 | BLCA | #4 | +0.274 | 6.95 | #18 | +13 | +0.95 | #10 |
| #6 | BRCA | #11 | +0.240 | 6.66 | #9 | +3 | +1.50 | #17 |
| #7 | KIRP | #18 | +0.182 | 6.93 | #17 | +10 | +0.91 | #22 |
| #8 | **HNSC** | #6 | +0.155 | 6.91 | #16 | +8 | +0.12 | #4 |
| #9 | THCA | #17 | +0.095 | 6.86 | #14 | +5 | -0.02 | #24 |
| #10 | SKCM | #12 | +0.060 | 6.36 | #4 | -6 | +1.46 | #5 |
| #11 | PRAD | #21 | +0.032 | 6.69 | #11 | 0 | +0.03 | #21 |
| #12 | LUAD | #15 | -0.147 | 7.09 | #22 | +10 | +1.14 | #16 |
| #13 | UCS | #5 | -0.184 | 6.48 | #6 | -7 | +1.02 | #6 |
| #14 | **CESC** | #2 | -0.200 | 6.86 | #15 | +1 | +1.65 | #3 |
| #15 | **LUSC** | #10 | -0.457 | 7.40 | #26 | +11 | +1.49 | #8 |
| #16 | OV | #13 | -0.458 | 6.60 | #8 | -8 | +0.11 | #14 |
| #17 | UCEC | #7 | -0.499 | 6.81 | #13 | -4 | +0.76 | #9 |
| #18 | STAD | #23 | -0.552 | 7.04 | #20 | +2 | -0.12 | #18 |
| #19 | LIHC | #26 | -0.669 | 7.49 | #27 | +8 | +0.48 | #25 |
| #20 | COAD | #19 | -0.679 | 7.32 | #24 | +4 | +0.18 | #19 |
| #21 | ESCA | #16 | -0.696 | 7.08 | #21 | 0 | -0.04 | #11 |
| #22 | LGG | #25 | -0.740 | 6.21 | #2 | -20 | -1.37 | #12 |
| #23 | TGCT | #24 | -0.769 | 6.99 | #19 | -4 | +0.21 | #2 |
| #24 | READ | #22 | -0.847 | 7.34 | #25 | +1 | +0.06 | #20 |
| #25 | GBM | #20 | -1.032 | 6.50 | #7 | -18 | -1.57 | #15 |
| #26 | LAML | #14 | -1.531 | 5.95 | #1 | -25 | -2.93 | #27 |
| #27 | PAAD | #27 | -1.924 | 7.10 | #23 | -4 | -0.41 | #13 |

**Plain-language verdict (Objection 2):** The reviewer is **decisively right** about KIRC. KIRC's apparent peroxide-clearance deficit is predominantly a normalization artifact of normal kidney's sky-high baseline catalase and antioxidant expression. If pharmacological ascorbate selectivity depends on *absolute* tumor peroxide-clearing capacity rather than relative loss from the tissue of origin, KIRC is near the *bottom* of the 27 cohorts (#23 on absolute `CAT` and #23 on absolute redox composite), whereas CESC (#3 abs `CAT`, #4 abs composite) and HNSC (#4 abs `CAT`, #5 abs composite) retain genuinely low tumor `CAT`.

---

## Sensitivity 3: Within-TCGA Tumor vs. Adjacent Normal (`sensitivity_within_tcga.py`)

### Cohort Eligibility (All 27 Cohorts Audited)
- **16 cohorts** have $n \ge 10$ TCGA Solid Tissue Normal samples and qualify for within-TCGA re-ranking (14 of these also have $n \ge 10$ patient-matched tumor–normal pairs on 12-character TCGA patient barcodes).
- **11 cohorts** have $< 10$ TCGA Solid Tissue Normal samples and are **excluded** rather than forced — notably including **CESC ($n=3$)**, **PCPG ($n=3$)**, **PAAD ($n=4$)**, and **GBM ($n=5$)**.

#### Excluded Cohorts ($n_{\text{TCGA adj}} < 10$)

| Code | Disease | n_Tumor | n_GTEx Normal | n_TCGA Adjacent Normal | Reason Excluded |
|---|---|---:|---:|---:|---|
| GBM | Glioblastoma Multiforme | 153 | 1152 | 5 | Only n=5 TCGA Solid Tissue Normal (< 10) |
| PAAD | Pancreatic Adenocarcinoma | 178 | 167 | 4 | Only n=4 TCGA Solid Tissue Normal (< 10) |
| CESC | Cervical & Endocervical Cancer | 304 | 10 | 3 | Only n=3 TCGA Solid Tissue Normal (< 10) |
| PCPG | Pheochromocytoma & Paraganglioma | 177 | 128 | 3 | Only n=3 TCGA Solid Tissue Normal (< 10) |
| SKCM | Skin Cutaneous Melanoma | 102 | 556 | 1 | Only n=1 TCGA Solid Tissue Normal (< 10) |
| LAML | Acute Myeloid Leukemia | 173 | 337 | 0 | Only n=0 TCGA Solid Tissue Normal (< 10) |
| ACC | Adrenocortical Cancer | 77 | 128 | 0 | Only n=0 TCGA Solid Tissue Normal (< 10) |
| LGG | Brain Lower Grade Glioma | 509 | 1152 | 0 | Only n=0 TCGA Solid Tissue Normal (< 10) |
| OV | Ovarian Serous Cystadenocarcinoma | 419 | 88 | 0 | Only n=0 TCGA Solid Tissue Normal (< 10) |
| TGCT | Testicular Germ Cell Tumor | 148 | 165 | 0 | Only n=0 TCGA Solid Tissue Normal (< 10) |
| UCS | Uterine Carcinosarcoma | 57 | 78 | 0 | Only n=0 TCGA Solid Tissue Normal (< 10) |

### Key Findings (16 Qualifying Cohorts)
- **Pooled vs. within-TCGA agreement ($n = 16$):**
  - Composite redox score: **$\rho = 0.679$ ($p = 3.79 \times 10^{-3}$)**
  - 14-gene clearance deficit: **$\rho = 0.809$ ($p = 1.49 \times 10^{-4}$)**
  - `CAT` deficit: **$\rho = 0.841$**
  - Iron shift: **$\rho = 0.944$**
- **Unpaired within-TCGA vs. patient-paired within-TCGA clearance deficit ($n = 14$ cohorts with $\ge 10$ matched patients):** **$\rho = 0.925$**, confirming that individual-patient pairing reproduces the unpaired within-TCGA clearance ordering closely.
- **Major movers:** `READ` jumps 10 places (#14 → #4 of 16) and `KICH` rises 3 places (#5 → #2 of 16) when GTEx normals are removed, indicating real TCGA-vs-GTEx baseline shifts in colon/rectum and kidney chromophobe.
- **Focus cohorts:**
  - **KIRC ($n_T=530, n_{\text{adj}}=72$, 72 matched pairs):** Survives the platform check cleanly — moves only **#4 → #6** of 16 (clearance deficit actually strengthens from +0.418 to +0.489, `CAT` deficit from +1.052 to +1.291, paired clearance deficit +0.345), and remains one of only **two** cohorts in the within-TCGA top-tertile Redox × TLR2 overlap.
  - **HNSC ($n_T=518, n_{\text{adj}}=44$, 43 matched pairs):** Already used TCGA adjacent normals exclusively in the baseline (no GTEx oral mucosa), ranks **#3 of 16** on redox and **#3 of 16** on `TLR2`, and is the other cohort in the within-TCGA top-tertile Redox × TLR2 overlap. (Caveat: HNSC's patient-paired 14-gene clearance deficit is slightly negative, $-0.179$, vs. unpaired $+0.155$, reflecting skew across pairs.)
  - **LUSC ($n_T=498, n_{\text{adj}}=50$, 50 matched pairs):** Moves **#6 → #8** of 16, remains in the upper-right quadrant, with strong within-TCGA `CAT` deficit (+2.290) and iron shift (+0.973).
  - **CESC:** Drops out entirely ($n_{\text{adj}}=3$), so its #2 baseline rank rests almost entirely on $n=10$ GTEx cervix normals and cannot be cleared of platform confounding.

### Table 3: Within-TCGA Re-Ranking (16 Qualifying Cohorts)

| Within-TCGA Redox Rank | Code | n_T | n_Adj | n_Paired | Pooled Rank (of 16) | Pooled Rank (of 27) | Shift (of 16) | Within-TCGA Redox Med | Within-TCGA Clear14 Def | Paired Clear14 Def | Within-TCGA CAT Def | TLR2 Rank (of 16) | Top Tertile Both? |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| **#1** | BLCA | 407 | 19 | 19 | #1 | #4 | 0 | +0.507 | +0.200 | -0.105 | +0.90 | #10 | No |
| **#2** | KICH | 66 | 25 | 25 | #5 | #9 | -3 | +0.466 | +0.741 | +0.835 | +0.83 | #9 | No |
| **#3** | **HNSC** | 518 | 44 | 43 | #2 | #6 | +1 | +0.345 | +0.155 | -0.179 | +0.12 | #3 | **Yes** |
| **#4** | READ | 92 | 10 | 0 | #14 | #22 | -10 | +0.229 | +0.025 | 0.000 | +0.80 | #14 | No |
| **#5** | UCEC | 180 | 23 | 0 | #3 | #7 | +2 | +0.195 | -0.423 | 0.000 | +0.76 | #12 | No |
| **#6** | **KIRC** | 530 | 72 | 72 | #4 | #8 | +2 | +0.137 | +0.489 | +0.345 | +1.29 | #2 | **Yes** |
| **#7** | BRCA | 1092 | 113 | 112 | #7 | #11 | 0 | +0.037 | +0.329 | +0.222 | +1.66 | #6 | No |
| **#8** | **LUSC** | 498 | 50 | 50 | #6 | #10 | +2 | +0.001 | -0.426 | -0.316 | +2.29 | #4 | No |
| **#9** | COAD | 288 | 41 | 26 | #12 | #19 | -3 | -0.028 | -0.075 | -0.032 | +0.89 | #13 | No |
| **#10** | PRAD | 495 | 52 | 52 | #13 | #21 | -3 | -0.065 | +0.322 | +0.291 | +0.48 | #15 | No |
| **#11** | THCA | 504 | 59 | 59 | #10 | #17 | +1 | -0.162 | +0.220 | +0.209 | +0.38 | #8 | No |
| **#12** | KIRP | 288 | 32 | 32 | #11 | #18 | +1 | -0.176 | +0.402 | +0.048 | +1.64 | #7 | No |
| **#13** | STAD | 414 | 36 | 33 | #15 | #23 | -2 | -0.254 | -0.360 | -0.372 | +0.07 | #11 | No |
| **#14** | LUAD | 513 | 59 | 58 | #8 | #15 | +6 | -0.305 | -0.102 | +0.003 | +2.06 | #1 | No |
| **#15** | ESCA | 181 | 13 | 13 | #9 | #16 | +6 | -0.533 | -0.797 | -0.859 | +0.16 | #5 | No |
| **#16** | LIHC | 369 | 50 | 50 | #16 | #26 | 0 | -0.752 | -0.573 | -0.491 | +0.86 | #16 | No |

**Plain-language verdict (Objection 3):** Within-platform TCGA-only comparison **largely preserves the ratio-based ordering** ($\rho = 0.679$ composite, $\rho = 0.809$ clearance, $\rho = 0.925$ patient-paired) and **KIRC survives it** ($n=72$ matched pairs). However, eliminating GTEx removes **11 of 27 cohorts**, including baseline #1 `PCPG` and #2 `CESC`, meaning CESC's top-overlap status is unverified within TCGA.

---

## Limitation 4: mRNA Is a Weak Proxy for Antioxidant Enzyme Activity (Verified PubMed Citations)

Even after addressing immune infiltration, tissue normalization, and platform batch effects, **bulk mRNA abundance cannot establish functional $H_2O_2$-clearing capacity**. Every PMID below was verified directly against NCBI PubMed E-utilities on December 31, 2026:

1. **Global mRNA–protein discordance:** Across mammalian cells and tissues, steady-state mRNA levels explain only a fraction of protein abundance variance (commonly ~40% or less across dynamic states), because translation rates and protein half-lives vary widely across genes (**Vogel C, Marcotte EM.** *Nat Rev Genet*. 2012;13(4):227–232. doi:10.1038/nrg3185. **PMID:22411467**; **Liu Y, Beyer A, Aebersold R.** *Cell*. 2016;165(3):535–550. doi:10.1016/j.cell.2016.03.014. **PMID:27104977**).
2. **mRNA–protein decoupling directly in KIRC (CPTAC):** Integrated proteogenomic profiling of clear cell renal cell carcinoma by CPTAC demonstrated substantial uncoupling between transcript and protein levels for metabolic and oxidative-phosphorylation pathways in KIRC tumors, showing that RNA-seq alone cannot reliably infer protein-level metabolic state in this exact tumor type (**Clark DJ, Dhanasekaran SM, Petralia F, et al.** *Cell*. 2019;179(4):964–983.e31. doi:10.1016/j.cell.2019.10.007. **PMID:31675502**).
3. **Post-transcriptional and post-translational control of catalase (`CAT`):** Catalase enzymatic activity depends not only on transcription, but on heme incorporation, homotetramer assembly, peroxisomal import, phosphorylation (e.g., by c-Abl/Arg), and redox-dependent inactivation/degradation (**Glorieux C, Calderon PB.** *Biol Chem*. 2017;398(10):1095–1108. doi:10.1515/hsz-2017-0131. **PMID:28384098**). Crucially, in pharmacological ascorbate research, sensitivity across cancer cell lines tracks directly with **measured cellular $H_2O_2$ removal rate constant ($k_{\text{cell}}$) and functional catalase activity**, not simply `CAT` mRNA (**Doskey CM, Buranasudja V, Wagner BA, et al.** *Redox Biol*. 2016;10:274–284. doi:10.1016/j.redox.2016.10.010. **PMID:27833040**; **Erudaitius D, Mantooth J, Huang A, et al.** *Free Radic Biol Med*. 2018;120:356–367. doi:10.1016/j.freeradbiomed.2018.03.044. **PMID:29601946**).
4. **Post-translational inactivation of peroxiredoxins (`PRDX1–6`):** Typical 2-Cys peroxiredoxins undergo catalytic-cycle **hyperoxidation** of their peroxidatic cysteine to sulfinic ($-\text{SO}_2\text{H}$) and sulfonic ($-\text{SO}_3\text{H}$) forms under high $H_2O_2$ flux, switching off peroxidase activity without any drop in `PRDX` mRNA (**Veal EA, Underwood ZE, Tomalin LE, et al.** *Antioxid Redox Signal*. 2018;28(7):574–590. doi:10.1089/ars.2017.7214. **PMID:28762774**). Thus, high `PRDX` mRNA in tumors (seen across Figure 2) does not guarantee intact functional peroxide clearance under millimolar ascorbate challenge.

---

## Reproducibility

```bash
cd /workspace/mandi-research/analysis
.venv/bin/python sensitivity_immune.py       # -> results/sensitivity_immune_confound.csv, sensitivity_immune_summary.json
.venv/bin/python sensitivity_absolute.py     # -> results/sensitivity_absolute_vs_ratio.csv, sensitivity_absolute_summary.json
.venv/bin/python sensitivity_within_tcga.py  # -> results/sensitivity_within_tcga_16cohorts.csv, sensitivity_within_tcga_all27_counts.csv, sensitivity_within_tcga_summary.json
.venv/bin/pytest -v                          # -> 6/6 baseline tests pass
```
