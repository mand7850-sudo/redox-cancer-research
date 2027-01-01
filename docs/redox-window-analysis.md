# Pan-Cancer Redox Therapeutic Window & TLR2 Overlap Analysis (TCGA + GTEx)

**Author:** Amanda Rae Baker (Independent Researcher)  
**Date:** December 31, 2026  
**Code & Reproducibility:** `analysis/run_all.py` (deterministic, `RANDOM_SEED = 42`; 6/6 `pytest` checks passing)  
**Data Source:** UCSC Xena Toil RNA-seq Recompute (`TcgaTargetGtex_rsem_gene_tpm`, version `2016-09-03`, `log2(TPM + 0.001)`, GENCODE v23)

> **CRITICAL SCOPE & LIMITATIONS NOTICE:** This analysis is **descriptive bulk transcriptomic characterization only**. As documented in [`docs/modeling-feasibility.md`](modeling-feasibility.md), **no public dataset pairs cancer cell lines (or matched nonmalignant comparators) with measured pharmacological-range (millimolar) ascorbate or direct H₂O₂ sensitivity** at the scale needed for validated predictive modeling. Accordingly, **no predictive model is built or implied**. Bulk mRNA expression is not protein abundance or enzymatic activity, bulk tissue averages tumor and stromal/immune cells together, and nothing below demonstrates selective tumor killing, clinical efficacy, or safety. Direct systemic hydrogen peroxide is dangerous and non-viable.

---

## 1. Purpose & Hypothesis Context

Project MARNOX investigates a sequenced two-arm hypothesis built on a standard-of-care oncology backbone:
1. **Oxidative strike:** Pharmacological IV ascorbate acting as an extracellular H₂O₂ pro-drug, whose tumor vulnerability is attributed to lower/heterogeneous peroxide clearance (especially catalase, `CAT`) and disrupted labile iron homeostasis driving Fenton chemistry (Chen et al., *PNAS* 2005, PMID `16157892`; Doskey et al., *Redox Biol* 2016, PMID `27833040`; Schoenfeld et al., *Cancer Cell* 2017, PMID `28366679`).
2. **Sequenced immune priming:** *Trametes versicolor* polysaccharide-K (PSK) acting through **TLR2** to recruit NK and CD8⁺ T-cell effectors (Lu et al., *Clin Cancer Res* 2011, PMID `21068144`) after ascorbate-induced immunogenic cell death.

Because these two agents have never been evaluated together in a target-population screen, this analysis characterizes **27 TCGA primary tumor types (8,732 primary tumor samples)** against anatomically matched harmonized normal tissues (GTEx Normal Tissue + TCGA Solid Tissue Normal, requiring $n_{\text{normal}} \ge 10$) to ask: **Which tumor types plausibly combine a wide predicted redox therapeutic window with meaningful `TLR2` expression?**

Six TCGA tumor types lacked sufficient matched normal tissue and were excluded: `CHOL` (no GTEx bile duct; $n=9$ TCGA adjacent normal), `DLBC` (no GTEx lymph node; $0$ TCGA normal), `MESO` ($0$ normal), `SARC` (heterogeneous mesenchymal origins; $n=2$ TCGA normal), `THYM` ($n=2$ TCGA normal), and `UVM` ($0$ normal).

---

## 2. Transparent Scoring Method

All values are in `log2(TPM + 0.001)`. For each primary tumor sample $i$ in cohort $c$, relative to that cohort's matched-normal median $m_{c,g}$:

- **Peroxide-Clearance Deficit ($S_{\text{clear}}$):** Mean of $-(x_{i,g} - m_{c,g})$ across 14 H₂O₂-clearing / NADPH-regenerating genes (`CAT`, `PRDX1–6`, `GPX1–4`, `TXN`, `TXNRD1`, `G6PD`). Lower tumor expression relative to normal yields a higher (wider-window) score. `SOD1` and `SOD2` are reported in the full 32-gene panel and heatmap but excluded from $S_{\text{clear}}$ because SOD generates H₂O₂ from superoxide rather than clearing it.
- **Catalase-Specific Deficit ($S_{\text{CAT}}$):** $-(x_{i,\text{CAT}} - m_{c,\text{CAT}})$, tracked separately with its IQR because catalase heterogeneity is a central determinant of H₂O₂ clearance in vitro (Doskey 2016; Klingelhoeffer et al., *BMC Complement Altern Med* 2012, PMID `22551313`).
- **Iron-Availability Shift ($S_{\text{iron}}$):** Mean of $+\Delta_{\text{TFRC}}$, $+\Delta_{\text{STEAP3}}$, and $-\Delta_{\text{SLC40A1}}$ (higher iron import/reduction and lower ferroportin export widen the predicted Fenton window). Ferritin (`FTH1`, `FTL`) is reported in the full panel and tested as a sensitivity variant due to its context-dependent iron sequestration/release role.
- **Composite Predicted Redox Window Score ($S_{\text{redox}}$):** $0.5 \cdot Z(S_{\text{clear}}) + 0.5 \cdot Z(S_{\text{iron}})$, standardized across all 8,732 primary tumor samples so both axes carry equal weight.
- **Immune Arm:** Median tumor `TLR2` expression (`log2(TPM + 0.001)` and linear TPM), alongside `TLR4` and a **CD8/NK Effector Context Score** (mean $Z$ of `CD8A`, `GZMB`, `NKG7`, `PRF1`).

---

## 3. Key Results

### 3.1 Top Tumor Types by Composite Predicted Redox Window

![Predicted Redox Therapeutic Window Across 27 TCGA Tumor Types](../analysis/figures/fig1_redox_window_ranking.svg)

| Rank | Code | Tumor Type | $n_{\text{T}} / n_{\text{N}}$ | Redox Median (95% CI) | Redox IQR | Clearance Deficit | CAT Deficit (IQR) | Iron Shift | TLR2 Rank |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| **1** | **PCPG** | Pheochromocytoma & Paraganglioma | 177 / 131 | **+1.25** (+1.17, +1.37) | 0.60 | +0.73 | +3.11 (1.44) | +1.54 | 26 |
| **2** | **CESC** | Cervical & Endocervical Cancer | 304 / 13 | **+0.87** (+0.78, +0.93) | 0.69 | -0.20 | +1.65 (1.23) | +2.02 | 9 |
| **3** | **ACC** | Adrenocortical Cancer | 77 / 128 | **+0.67** (+0.53, +0.79) | 0.75 | +0.62 | +1.73 (1.29) | +0.23 | 22 |
| **4** | **BLCA** | Bladder Urothelial Carcinoma | 407 / 28 | **+0.63** (+0.61, +0.69) | 0.62 | +0.27 | +0.95 (1.10) | +0.91 | 15 |
| **5** | **UCS** | Uterine Carcinosarcoma | 57 / 78 | **+0.55** (+0.31, +0.63) | 0.53 | -0.18 | +1.02 (1.13) | +1.32 | 21 |
| **6** | **HNSC** | Head & Neck Squamous Cell Carcinoma | 518 / 44 | **+0.45** (+0.41, +0.50) | 0.56 | +0.15 | +0.12 (1.08) | +0.79 | 5 |
| **7** | **UCEC** | Uterine Corpus Endometrioid Carcinoma | 180 / 101 | **+0.31** (+0.17, +0.40) | 0.73 | -0.50 | +0.76 (1.31) | +1.25 | 17 |
| **8** | **KIRC** | Kidney Clear Cell Carcinoma | 530 / 100 | **+0.24** (+0.21, +0.30) | 0.67 | +0.42 | +1.05 (1.02) | +0.02 | 4 |

**Dispersion matters:** Across all 27 cohorts, within-tumor-type interquartile ranges (IQR **0.27–0.79** on the standardized composite score; `CAT` deficit IQR **0.51–1.44** log2 units) are comparable in magnitude to the separation between adjacent tumor types. Even within high-ranking cohorts, individual tumors span wide redox states — consistent with the literature's emphasis on catalase heterogeneity.

### 3.2 Top Tumor Types by Tumor `TLR2` Expression

| TLR2 Rank | Code | Tumor Type | Median `TLR2` [log2(TPM+0.001)] | IQR | Median Linear TPM | $\Delta_{\text{TLR2}}$ (T − N) | Redox Rank | Effector Context |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| **1** | **LAML** | Acute Myeloid Leukemia | **5.12** | 1.78 | 34.85 | -0.94 | 14 | +0.74 |
| **2** | **LUAD** | Lung Adenocarcinoma | **3.40** | 1.67 | 10.57 | -1.58 | 15 | +0.56 |
| **3** | **GBM** | Glioblastoma Multiforme | **3.00** | 1.40 | 7.98 | +2.94 | 20 | -0.49 |
| **4** | **KIRC** | Kidney Clear Cell Carcinoma | **2.84** | 1.30 | 7.17 | +1.63 | 8 | +0.90 |
| **5** | **HNSC** | Head & Neck Squamous Cell Carcinoma | **2.82** | 1.46 | 7.07 | +1.12 | 6 | +0.42 |
| **6** | **LUSC** | Lung Squamous Cell Carcinoma | **2.72** | 1.13 | 6.57 | -2.30 | 10 | +0.53 |
| **7** | **PAAD** | Pancreatic Adenocarcinoma | **2.55** | 1.23 | 5.86 | +1.94 | 27 | +0.11 |
| **8** | **ESCA** | Esophageal Carcinoma | **2.33** | 1.72 | 5.04 | +0.99 | 16 | +0.06 |
| **9** | **CESC** | Cervical & Endocervical Cancer | **2.26** | 1.35 | 4.80 | +0.65 | 2 | +0.66 |
| **10** | **BRCA** | Breast Invasive Carcinoma | **2.25** | 1.34 | 4.74 | -0.57 | 11 | -0.05 |

### 3.3 The Intersection: Candidate Target Population for Sequenced Ascorbate + PSK

![Predicted Redox Window vs. Tumor TLR2 Expression](../analysis/figures/fig3_redox_vs_tlr2_overlap.svg)

Seven tumor types fall in the **upper-right quadrant** (at or above the cohort median on both axes: $S_{\text{redox}} \ge -0.11$ and $\text{TLR2} \ge 1.65$). Three solid tumors (`CESC`, `HNSC`, `KIRC`) sit in the top tertile of BOTH axes in the primary pooled ranking and lie on the Pareto-optimal frontier, **but after sensitivity stress-testing for myeloid infiltration, absolute tumor clearance, and within-TCGA normals ([`SENSITIVITY.md`](../analysis/SENSITIVITY.md)), only `HNSC` survives all three checks** (weakest myeloid confound $\rho = 0.384$, myeloid-adjusted `TLR2` rank #5 $\to$ #3; #4 lowest absolute tumor `CAT` at $4.58\;\log_2$ / ~24 TPM; #5 absolute redox composite; #3 of 16 within-TCGA on both redox and `TLR2`):

| Code | Tumor Type | Redox Rank (Median) | TLR2 Rank (Median / TPM) | Mean Rank | Top Tertile Both? | Effector Context | Key Caveat |
|---|---|---:|---:|---:|:---:|---:|---|
| **CESC** | Cervical & Endocervical Cancer | #2 (+0.87) | #9 (2.26 / 4.80) | **5.5** | **Yes** | +0.66 | Small normal cohort ($n = 13$: 10 GTEx + 3 TCGA adj); **cannot be verified within TCGA ($n_{\text{adj}} = 3$)**, though it retains genuinely low absolute tumor `CAT` (#3 lowest, ~23 TPM) and moderate myeloid confound ($\rho = 0.524$) |
| **HNSC** | Head & Neck Squamous Cell Carcinoma | #6 (+0.45) | #5 (2.82 / 7.07) | **5.5** | **Yes** | +0.42 | Normal reference is TCGA adjacent-normal only ($n = 44$; no GTEx oral mucosa) |
| **KIRC** | Kidney Clear Cell Carcinoma | #8 (+0.24) | #4 (2.84 / 7.17) | **6.0** | **Yes** | **+0.90** | **Downgraded — confounded on BOTH axes** ([`SENSITIVITY.md`](../analysis/SENSITIVITY.md)): (1) residual tumor `CAT` remains ~91 TPM ($6.51\;\log_2$, **#5 highest / #23 lowest of 27**) despite the $+1.05\;\log_2$ deficit, because normal kidney has the #2 highest `CAT` in the body (~189 TPM); (2) bulk `TLR2` is driven by myeloid infiltration ($\rho = 0.811$, $R^2 = 0.578$; myeloid-adjusted `TLR2` rank drops **#4 $\to$ #15**) |
| **LAML** | Acute Myeloid Leukemia | #14 (-0.11) | #1 (5.12 / 34.85) | 7.5 | No (Pareto) | +0.74 | Hematologic myeloid blasts vs. GTEx whole blood; borderline redox score |
| **LUSC** | Lung Squamous Cell Carcinoma | #10 (+0.17) | #6 (2.72 / 6.57) | 8.0 | No | +0.53 | **Only clinical ascorbate benchmark in upper-right quadrant**; strong CAT deficit (+1.49) & iron shift (+1.02) |
| **BRCA** | Breast Invasive Carcinoma | #11 (+0.09) | #10 (2.25 / 4.74) | 10.5 | No | -0.05 | Strong CAT deficit (+1.50), neutral iron shift (-0.02) |
| **KICH** | Kidney Chromophobe | #9 (+0.21) | #14 (1.65 / 3.14) | 11.5 | No | -0.72 | Immune-cold (low effector score) and borderline TLR2 |

Notably, **PCPG** (#1 redox) and **ACC** (#3 redox) are immune-cold (`TLR2` ranks #26 and #22; effector scores $-0.77$ and $-1.07$), illustrating why layering the PSK receptor axis changes target prioritization substantially. **BLCA** (#4 redox; **#1** in TCGA-adjacent-normal-only sensitivity) sits just below the `TLR2` median (#15, 1.61) and notably already has an active clinical ascorbate trial.

---

## 4. Full 32-Gene Differential Expression Pattern

![Tumor vs Matched Normal 32-Gene Differential Expression Heatmap](../analysis/figures/fig2_gene_heatmap.svg)

A striking pan-cancer pattern is visible in Figure 2: while **`CAT`** and **`GPX3`** are downregulated in most solid tumors (blue columns), **`PRDX1`–`6`**, **`GPX2`**, **`TXN`**, **`TXNRD1`**, and **`SLC2A1`** (GLUT1) are frequently *upregulated* in tumors (red columns). This compensatory upregulation of peroxiredoxin/thioredoxin transcripts explains why the 14-gene clearance deficit is often smaller than the `CAT`-specific deficit alone. Full statistics (medians, IQRs, Hedges' $g$, Cliff's $\delta$, Mann-Whitney $U$ $p$-values, BH-FDR) are exported in `analysis/results/differential_expression_32genes.csv`.

---

## 5. Sanity Check Against Clinical Ascorbate Benchmarks — Honest Disagreement

The strongest clinical signals for pharmacological IV ascorbate (added to standard chemotherapy/radiation) sit in **pancreatic adenocarcinoma (`PAAD`)**, **non-small-cell lung cancer (`LUAD`, `LUSC`)**, and **glioblastoma (`GBM`)**. How does our bulk mRNA ranking compare?

| Benchmark | Redox Rank | Redox Median (IQR) | Clearance Deficit | CAT Deficit | Iron Shift | TLR2 Rank (Median) | Agreement? |
|---|---:|---:|---:|---:|---:|---:|---|
| **LUSC** (NSCLC squamous) | **#10 / 27** | +0.17 (0.67) | -0.46 | **+1.49** | **+1.02** | **#6** (2.72) | **Partial agreement** (upper-right quadrant; strong CAT & iron signals) |
| **LUAD** (NSCLC adeno) | **#15 / 27** | -0.12 (0.63) | -0.15 | **+1.14** | +0.11 | **#2** (3.40) | **Mixed** (strong CAT deficit & #2 TLR2, but weak bulk iron shift & PRDX/TXN upregulation) |
| **GBM** (Glioblastoma) | **#20 / 27** | -0.26 (0.47) | -1.03 | -1.57 | **+1.06** | **#3** (3.00) | **Disagrees on bulk clearance; agrees on iron & TLR2** |
| **PAAD** (Pancreatic) | **#27 / 27** | -1.43 (0.34) | -1.92 | -0.41 | +0.01 | **#7** (2.55) | **Strong disagreement on bulk redox score** |

### Why Does the Bulk mRNA Ranking Disagree With GBM and PAAD?

This disagreement is a **substantive methodological finding**, not a bug to be tuned away:

1. **PAAD (#27/27) — Bulk tissue composition artifact:** Normal GTEx pancreas is ~90% exocrine acinar cells whose transcriptome is dominated by digestive enzyme mRNAs, compressing relative TPM of housekeeping and redox genes in normal pancreas. Conversely, TCGA PAAD samples are heavily desmoplastic (often 70–85% fibroblasts and infiltrating myeloid cells). As Figure 2 shows, nearly every gene in the 32-gene panel appears elevated in PAAD relative to GTEx pancreas. Bulk whole-tissue RNA-seq cannot isolate malignant ductal cells from acinar/stromal composition shifts.
2. **GBM (#20/27) — Cell-type mismatch & post-transcriptional iron/catalase biology:** GBM *does* agree with Schoenfeld et al. (2017) on the **iron-availability axis (+1.06 log2)** and ranks **#3 in `TLR2`** (+2.94 vs. normal brain, likely reflecting abundant tumor-associated microglia/macrophages). However, GTEx normal brain is neuron-rich (and neurons have low baseline catalase), whereas GBM is glial/macrophage-infiltrated, making bulk `CAT` mRNA appear *higher* in GBM than normal brain (-1.57 deficit). Moreover, Schoenfeld et al.'s selectivity mechanism depends on elevated steady-state mitochondrial $O_2^{\bullet-}$/H₂O₂ and **labile iron pool ($Fe^{2+}$)** — biochemical states that bulk mRNA cannot directly measure.
3. **NSCLC (`LUSC` #10, `LUAD` #15) — `CAT` deficit masked by compensatory `PRDX`/`TXN` mRNA:** Both NSCLC subtypes show robust **`CAT` downregulation** (+1.49 in LUSC, +1.14 in LUAD; rising to **+2.29** and **+2.06** when compared strictly against TCGA matched adjacent normal lung!), plus high `TLR2` (#6 and #2). However, tumors upregulate `PRDX1–4`, `GPX2`, and `TXN`, pulling the 14-gene average clearance deficit negative. Because catalase dominates H₂O₂ removal at **millimolar** ascorbate fluxes whereas peroxiredoxins saturate at low-micromolar H₂O₂, unweighted bulk clearance averages can understate high-flux peroxide vulnerability.
4. **Backbone synergy is absent from baseline mRNA:** Clinical ascorbate efficacy occurs *in combination with* chemotherapy or radiation (which themselves deplete glutathione and elevate oxidative stress), not as baseline monotherapy.

---

## 6. Sensitivity Analyses

Ranking stability was verified across four alternative specifications (`analysis/results/sensitivity_summary.json`):

| Sensitivity Comparison | Cohorts ($n$) | Spearman $\rho$ | $p$-value | Takeaway |
|---|---:|---:|---:|---|
| Primary (Pooled) vs. **GTEx-only normal** | 25 | **0.942** | $2.03 \times 10^{-12}$ | Nearly identical ranking |
| Primary (Pooled) vs. **TCGA Solid Tissue Normal only** | 16 | **0.679** | $3.79 \times 10^{-3}$ | Consistent within-TCGA check; `BLCA` (#1), `KICH` (#2), `HNSC` (#3), `KIRC` (#6), `LUSC` (#8) remain high |
| Primary vs. **`CAT`-weighted composite** (1/3 `CAT`, 1/3 Clear, 1/3 Iron) | 27 | **0.899** | $1.97 \times 10^{-10}$ | Robust to giving catalase explicit extra weight |
| Primary vs. **Ferritin-included iron module** (`−FTH1`, `−FTL`) | 27 | **0.897** | $2.44 \times 10^{-10}$ | Robust to ferritin inclusion |

---

## 7. Limitations (Prominent & Unsoftened)

1. **No sensitivity labels / no predictive model:** Public pharmacogenomic portals (DepMap/CCLE, GDSC, CTRP, PRISM) do not screen millimolar pharmacological ascorbate or direct H₂O₂, and lack matched nonmalignant controls. This score is an **unvalidated mechanistic prior**, not a validated predictor of response.
2. **mRNA $\neq$ protein $\neq$ enzymatic activity:** Steady-state mRNA abundance is a weak proxy for functional peroxide-clearing capacity. Across mammalian tissues and dynamic cellular states, mRNA levels explain only a fraction of protein abundance variance because translation rates and protein half-lives vary widely across genes (Vogel & Marcotte, *Nat Rev Genet* 2012, PMID:22411467; Liu, Beyer & Aebersold, *Cell* 2016, PMID:27104977). Directly in `KIRC`, CPTAC integrated proteogenomic profiling documented substantial mRNA–protein uncoupling across metabolic and oxidative pathways (Clark et al., *Cell* 2019, PMID:31675502). For catalase (`CAT`), enzymatic activity depends on heme incorporation, homotetramer assembly, peroxisomal import, phosphorylation, and redox-dependent turnover (Glorieux & Calderon, *Biol Chem* 2017, PMID:28384098), and cancer cell susceptibility to pharmacological ascorbate tracks with measured cellular H₂O₂ removal rate ($k_{\text{cell}}$) and functional catalase activity rather than transcript level alone (Doskey et al., *Redox Biol* 2016, PMID:27833040; Erudaitius et al., *Free Radic Biol Med* 2018, PMID:29601946). Likewise, 2-Cys peroxiredoxins (`PRDX1–6`) undergo catalytic-cycle hyperoxidation of their peroxidatic cysteine to sulfinic/sulfonic states under high H₂O₂ flux, switching off peroxidase activity without any decrease in `PRDX` mRNA (Veal et al., *Antioxid Redox Signal* 2018, PMID:28762774).
3. **Bulk tissue $\neq$ single-cell:** As demonstrated directly by the `PAAD` and `GBM` benchmark disagreements, bulk RNA-seq conflates malignant cells with normal parenchymal cells, fibroblasts, and macrophages (which also drive much of bulk `TLR2` expression). Single-cell RNA-seq deconvolution is a logical next computational step.
4. **Cross-cohort technical & anatomical caveats:** Even in UCSC Xena's harmonized Toil pipeline, residual GTEx-vs-TCGA collection differences (post-mortem ischemia vs. surgical resection) exist, and some normal cohorts are small (`CESC` $n=13$) or TCGA-adjacent-only (`HNSC` $n=44$).
5. **Preclinical validation remains mandatory:** The decisive test for Project MARNOX remains a wet-lab experiment pairing pharmacological-range ascorbate with standardized PSK in tumor cells and matched nonmalignant comparators (e.g., `KIRC`, `HNSC`, `LUSC`, or `CESC` models alongside `GBM`/`PAAD` benchmarks).
