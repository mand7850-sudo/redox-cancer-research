# Modeling Feasibility Note — Can We Build a Validated Ascorbate / H₂O₂ Susceptibility Model From Public Data?

**Assessment date:** December 31, 2026  
**Bottom-line verdict:** **NO — not for a validated selective-toxicity model, and not from standard high-throughput pharmacogenomics portals.** There is currently **no public dataset** that pairs multi-omic cancer cell lines (and matched nonmalignant comparators) with measured pharmacological-range (millimolar) ascorbate or direct H₂O₂ sensitivity at the scale needed for out-of-study ML validation.

---

## 1. Audit of Public Pharmacogenomics & Multi-Omics Datasets

| Dataset | Baseline Features Available? | Ascorbate (mM) or H₂O₂ Sensitivity Labels? | Why It Does (or Doesn't) Work |
|---|---|---|---|
| **DepMap / CCLE** | **Yes — rich.** RNA-seq expression, proteomics, CRISPR gene dependencies, copy number, mutations across >1,000 cancer cell lines. | **No.** | Ideal **feature matrix** for redox/iron genes, but has no ascorbate/H₂O₂ drug-response labels and almost no matched normal tissue lines. |
| **GDSC (GDSC1 / GDSC2)** | Paired with Sanger/DepMap cell lines. | **No.** | Screens oncology/investigational small molecules at nanomolar–low-micromolar doses (~0.01–10 µM). Does not include millimolar pharmacological ascorbate or direct H₂O₂. (Contains a few distinct ROS/copper/ferroptosis probes like elesclomol, which operate by different mechanisms.) |
| **CTRP v2** (Broad, 481 compounds) | Paired with CCLE cell lines. | **No.** | Does not include millimolar ascorbate or direct H₂O₂. Its closest redox-active agents (piperlongumine, erastin, RSL3, ML210, BSO, PRIMA-1) target GPX4/TXNRD1/cystine-glutathione pathways — distinct from extracellular H₂O₂ generation and catalase/Fenton clearance. |
| **PRISM Repurposing** (Broad / DepMap) | Paired with DepMap cell lines. | **No (pharmacologically invalid dose range).** | Primary screen tests ~4,518 compounds at **2.5 µM** (secondary 8-point curves up to **10 µM**). Pharmacological ascorbate requires **0.5–20 mM** (100×–1,000× higher) to act as an extracellular H₂O₂ pro-drug; at micromolar doses, ascorbate acts as a nutrient/antioxidant. |
| **NCI-60 / CellMiner** | Rich multi-omics for 60 cancer cell lines. | **Standard DTP screen: No** (tops out at 10–100 µM). **Academic partial exception: Sinnberg et al. 2014 (`PMID 24330097`, `PMC3955158`).** | Sinnberg et al. measured ascorbate IC₅₀ across all 60 NCI-60 lines up to 32 mM under normoxia (mean 4.5 ± 3.6 mM) and hypoxia (10.1 ± 5.9 mM). **However:** (1) n = 60 from a single lab is too small for generalizable high-dimensional ML without severe overfitting; (2) **zero matched nonmalignant controls** (cannot model selectivity / therapeutic window); (3) sensitivity shifts 2.2-fold with O₂ tension alone. |
| **Published small panels** (Doskey 2016, Klingelhoeffer 2012) | Literature-extracted tables only. | **Descriptive only.** | Doskey Table 1 (n = 25 models) reports H₂O₂ clearance rate (`k_cell`), not viability; Klingelhoeffer Table 2 has only 5 selected malignant lines with both ascorbate and H₂O₂ EC₅₀ and no matched healthy controls. |

### The Core Structural Blocker
High-throughput drug screens (GDSC, CTRP, PRISM, NCI-60 DTP) are engineered for potent small molecules active in the **nanomolar to 10 µM** range. Pharmacological ascorbate is a **millimolar (0.5–20 mM)** extracellular pro-drug whose cytotoxicity depends heavily on dissolved O₂, serum/transition-metal catalysis, cell density, and media composition (e.g., pyruvate in media scavenges H₂O₂). Consequently, standard pharmacogenomic repositories do not contain valid pharmacological-ascorbate or H₂O₂ susceptibility labels, and none provide matched cancer-vs-nonmalignant pairs.

---

## 2. The Honest, Scientifically Defensible Alternative

Do **not** train a predictive ML model on proxy labels (such as erastin/elesclomol sensitivity, tumor-vs-normal status, or literature opinions) and call it an ascorbate/H₂O₂ predictor. Instead, the honest, high-value computational deliverable is a **Redox & Iron Susceptibility Feature-Characterization and Gap Report** using public multi-omics (**DepMap/CCLE** for cell lines, **TCGA / GTEx** via UCSC Xena or NCI GDC for tumor vs. normal tissues, and **Human Protein Atlas** for protein-level confirmation):

1. **Curated Mechanistic Gene Panel (no fake labels):**
   - **Peroxide clearance / antioxidant defense:** `CAT` (catalase), `PRDX1`–`PRDX6` (peroxiredoxins), `GPX1`–`GPX4` (glutathione peroxidases), `TXN` / `TXNRD1` (thioredoxin system), `SOD1`, `SOD2` (superoxide dismutases), `G6PD` (NADPH regeneration — also a clinical safety exclusion biomarker for G6PD deficiency), `NFE2L2` / `KEAP1` (NRF2 master oxidative-stress regulator).
   - **Iron handling & Fenton capacity:** `TFRC` (transferrin receptor 1 — iron import), `FTH1`, `FTL` (ferritin heavy/light chains — iron storage/sequestering), `SLC40A1` (ferroportin — iron export).
   - **Ascorbate / DHA transport & hypoxia context:** `SLC2A1` (GLUT-1; note Sinnberg 2014 found *no* correlation with IC₅₀, making it an explicit hypothesis to test rather than assume), `SLC23A1`/`SLC23A2` (SVCT1/2), and hypoxia-signature genes (`HIF1A`, `CA9`, `VEGFA`).

2. **What This Analysis Can Legitimately Answer:**
   - Which tumor types and molecular subtypes (e.g., PDAC, GBM, NSCLC, *KRAS*-mutant vs wild-type CRC) show the **most favorable theoretical redox/iron profile** (low `CAT`/`PRDX`, high `TFRC`/labile-iron signature) relative to matched normal tissues?
   - How **heterogeneous** is `CAT` and iron-handling expression *within* each cancer type (quantifying why unselected clinical trials like VITALITY failed while biomarker-selected subsets like T2*-low GBM or *RAS*-mutant CRC show signals)?
   - As an **exploratory correlation check only** (explicitly labeled non-predictive, n = 60, single-study, tumor-only): if Sinnberg et al. 2014 Table S1 per-line NCI-60 IC₅₀ values are obtained, test whether baseline NCI-60 `CAT` / `TFRC` / `FTH1` expression correlates with normoxic vs hypoxic ascorbate IC₅₀ — and report null results honestly.

3. **Strict Guardrail:** Label any multi-omic profile as **"mechanistic feature characterization / hypothesis generation"**, never as a validated predictive model of clinical or cellular response.
