# Project MARNOX — Harmonized TCGA + GTEx Exploratory Redox-Expression Index & TLR2 Characterization

**Author:** Amanda Rae Baker (Independent Researcher)  
**Scope:** Reproducible, descriptive pan-cancer transcriptomic characterization of (a) a composite **predicted redox therapeutic window** (peroxide-clearance deficit + labile-iron shift in primary tumors relative to matched normal tissue) and (b) bulk tumor-tissue **TLR2** expression (the innate immune receptor for *Trametes versicolor* polysaccharide-K, PSK) across 27 TCGA cancer types.

> **Hard Scientific & Safety Notice:** This is **descriptive bulk mRNA characterization only**. No public dataset pairs cancer cell lines (or matched nonmalignant comparators) with measured pharmacological-range (millimolar) ascorbate or direct H₂O₂ sensitivity at the scale required for validated predictive modeling (see `docs/modeling-feasibility.md` / `03_modeling_feasibility_note.md`). **No predictive model is built or implied here.** Bulk mRNA expression is not protein abundance or enzymatic activity, bulk tissue is not single-cell, and none of these results demonstrate selective cytotoxicity, clinical efficacy, or a safe regimen. Direct systemic hydrogen peroxide is dangerous and non-viable.

---

## 1. Scientific Question

Pharmacological intravenous (IV) ascorbate acts as an extracellular H₂O₂ pro-drug whose tumor vulnerability has been linked to lower/heterogeneous peroxide-clearing capacity (especially catalase, `CAT`) and disrupted labile iron homeostasis driving Fenton chemistry (Schoenfeld et al., *Cancer Cell* 2017, PMID `28366679`; Doskey et al., *Redox Biol* 2016, PMID `27833040`). Separately, PSK from *Trametes versicolor* acts through **TLR2** to recruit NK and CD8⁺ T-cell effectors (Lu et al., *Clin Cancer Res* 2011, PMID `21068144`).

This pipeline asks a descriptive target-prioritization question that has not previously been evaluated across TCGA + GTEx: **Which tumor types exhibit BOTH (1) a wide predicted redox therapeutic window relative to matched normal tissue and (2) meaningful bulk tumor-tissue `TLR2` expression?** Bulk `TLR2` mixes malignant, stromal, and infiltrating myeloid cells and cannot establish which compartment expresses the receptor.

---

## 2. Data Source & Provenance

All expression and metadata come from the **UCSC Xena Toil RNA-seq Recompute** (`TCGA TARGET GTEx` cohort, `TcgaTargetGtex_rsem_gene_tpm`, version `2016-09-03`, unit `log2(TPM + 0.001)`, GENCODE v23 probe map), hosted at `https://toil.xenahubs.net`.

- **Myeloid-marker dataset (sensitivity analysis 1):** `sensitivity_immune.py` uses a second matrix from the **same** UCSC Xena Toil recompute (`https://toil.xenahubs.net`, dataset `TcgaTargetGtex_rsem_gene_tpm`, version `2016-09-03`, unit `log2(TPM + 0.001)`, GENCODE v23 probe map), cached at `data/toil_myeloid_markers_rsem_tpm.tsv.gz` (670,153 bytes; SHA-256 `f7e5898affca337a1faff5b2e46d006be5bf689a86c3e2f747f47725307d4d84`; 13 genes x 19,131 samples). Gene list: `CD68`, `CSF1R`, `ITGAM`, `AIF1` (core myeloid signature); `CD14`, `FCGR3A`, `LYZ`, `S100A8`, `S100A9` (with `CSF1R`, monocyte signature); `CD163`, `MRC1`, `MS4A6A`, `PTPRC`. Retrieved on **December 31, 2026** (the cached file's modification time is 2026-12-31 21:10 ET; the fetch did not write its own timestamp). It is listed in `data/SHA256SUMS.txt` and `data/MANIFEST.json` and is verified before use.
- Raw data files are **not** committed to Git; `src/download_data.py` downloads them programmatically and writes exact URLs, byte sizes, and SHA-256 checksums to `data/MANIFEST.json` and `data/SHA256SUMS.txt`.
- Primary analysis compares **TCGA Primary Tumors** against **pooled anatomically matched normal tissue** (GTEx Normal Tissue + TCGA Solid Tissue Normal) for all **27 TCGA tumor types** with $n_{\text{normal}} \ge 10$ (total: **8,732 primary tumor samples**). Six TCGA cohorts without sufficient matched normal tissue (`CHOL`, `DLBC`, `MESO`, `SARC`, `THYM`, `UVM`) are excluded and documented in `src/config.py`.
- Sensitivity analyses repeat the entire scoring pipeline using **GTEx-only normal** ($n = 25$ cohorts) and **TCGA Solid Tissue Normal only** ($n = 16$ cohorts with $n_{\text{adj}} \ge 10$).
- **Stress-test update ([SENSITIVITY.md](SENSITIVITY.md)):** Three targeted follow-up sensitivity analyses (`sensitivity_immune.py`, `sensitivity_absolute.py`, `sensitivity_within_tcga.py`) explicitly test myeloid infiltration confounding of bulk `TLR2` (myeloid-associated signal, not demonstrated malignant-cell expression), absolute tumor clearance vs. normal-tissue ratio normalization, and within-TCGA tumor-vs-adjacent-normal re-ranking. **`KIRC` is downgraded as confounded on both axes** (high residual tumor `CAT` ~91 TPM, #5 highest of 27; myeloid-driven `TLR2` $\rho = 0.811$, adjusted rank #4 $\to$ #15), **`CESC` cannot be verified within TCGA** ($n_{\text{adj}} = 3$), and **`HNSC` is the only top-tertile overlap cohort that survives all three checks**.

---

## 3. Scoring Formula & Gene Directions

All expression values $x_{i,g}$ are in `log2(TPM + 0.001)`. For each primary tumor sample $i$ in cohort $c$, relative to that cohort's matched-normal median $m_{c,g}$:

1. **Peroxide-Clearance Deficit ($S_{\text{clear}}$):** Mean signed difference across 14 H₂O₂-scavenging / NADPH-supporting genes (`CAT`, `PRDX1–6`, `GPX1–4`, `TXN`, `TXNRD1`, `G6PD`), all with sign **$-1$** (lower in tumor than normal widens the window):
   $$S_{\text{clear}}(i) = \frac{1}{14} \sum_{g \in \text{Clear}} -(x_{i,g} - m_{c,g})$$
   *Note:* `SOD1` and `SOD2` are reported in the 32-gene table and heatmap but excluded from $S_{\text{clear}}$ because superoxide dismutases generate H₂O₂ from $O_2^{\bullet-}$ rather than clearing it.
2. **Catalase-Specific Deficit ($S_{\text{CAT}}$):** $-(x_{i,\text{CAT}} - m_{c,\text{CAT}})$, reported separately alongside its IQR because catalase heterogeneity is a central finding in the ascorbate literature.
3. **Labile Iron-Availability Shift ($S_{\text{iron}}$):** Mean signed difference across the 3 unambiguous iron transport/reduction genes: `TFRC` (**$+1$**, import), `STEAP3` (**$+1$**, endosomal $Fe^{3+} \to Fe^{2+}$), and `SLC40A1` (**$-1$**, ferroportin export):
   $$S_{\text{iron}}(i) = \frac{1}{3}\big[+(x_{i,\text{TFRC}} - m_{c,\text{TFRC}}) + (x_{i,\text{STEAP3}} - m_{c,\text{STEAP3}}) - (x_{i,\text{SLC40A1}} - m_{c,\text{SLC40A1}})\big]$$
   *Note:* Ferritin subunits (`FTH1`, `FTL`) are reported in the full panel and tested in a sensitivity score (sign $-1$) because their net Fenton role is context-dependent.
4. **Exploratory Redox-Expression Index ($S_{\text{redox}}$; v1.0.1 alias: *Predicted Redox Window Score*, renamed 2026-12-31):** Equal-weighted average of across-cohort standardized ($Z$, mean 0, SD 1) sub-scores so neither the 14-gene clearance module nor the 3-gene iron module dominates by gene count:
   $$S_{\text{redox}}(i) = 0.5 \cdot Z(S_{\text{clear}}(i)) + 0.5 \cdot Z(S_{\text{iron}}(i))$$
5. **Immune Arm:** Median tumor `TLR2` expression (`log2(TPM + 0.001)` and linear TPM), with `TLR4` and a **CD8/NK Effector Context Score** (mean $Z$ of `CD8A`, `GZMB`, `NKG7`, `PRF1`) reported as microenvironment context.

---

## 4. How to Reproduce End-to-End

```bash
cd analysis
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# Reproduce everything from raw UCSC Xena download to CSVs and PNG/SVG figures (~20-30 s)
python run_all.py

# Run the three stress-test sensitivity scripts (seed = 42)
python sensitivity_immune.py
python sensitivity_absolute.py
python sensitivity_within_tcga.py

# Run unit and data-integrity tests
pytest -v
```

Random seed is fixed at `RANDOM_SEED = 42` (`2,000` bootstrap resamples for median 95% CIs).

---

## 5. Directory Structure

```
analysis/
├── README.md                  # This file
├── SENSITIVITY.md             # Stress-test verdicts (myeloid, absolute vs ratio, within-TCGA, verified PMIDs)
├── requirements.txt           # Pinned Python dependencies
├── pytest.ini                 # Pytest configuration
├── run_all.py                 # Single deterministic end-to-end entry point
├── sensitivity_immune.py      # Myeloid/macrophage confound check on bulk TLR2
├── sensitivity_absolute.py    # Absolute tumor clearance vs. normal-tissue ratio check
├── sensitivity_within_tcga.py # Within-TCGA tumor vs. adjacent-normal & patient-paired check
├── src/
│   ├── config.py              # Gene modules, directions, TCGA-normal mappings, seed
│   ├── download_data.py       # Programmatic Xena download + SHA-256 manifest
│   ├── data_loader.py         # Data loading, validation, cohort assembly
│   ├── scoring.py             # Differential expression, composite scoring, bootstrap CIs
│   └── plotting.py            # Publication-quality PNG + SVG figures
├── tests/
│   └── test_pipeline.py       # Unit & integrity tests
├── data/
│   ├── MANIFEST.json          # Exact source URLs, versions, sizes, SHA-256 checksums
│   └── SHA256SUMS.txt         # Standard sha256sum verification file
├── results/
│   ├── cohort_summary.csv                 # Ranked 27-cohort summary with dispersion & CIs
│   ├── differential_expression_32genes.csv # Full 27 x 32 tumor-vs-normal statistics
│   ├── sensitivity_gtex_only.csv          # GTEx-only normal sensitivity check
│   ├── sensitivity_tcga_adjacent.csv      # TCGA Solid Tissue Normal sensitivity check
│   ├── sensitivity_summary.json           # Spearman correlations & cutoff metadata
│   ├── sensitivity_immune_confound.csv    # Per-cohort TLR2 vs. myeloid marker correlations
│   ├── sensitivity_immune_summary.json    # Pan-cancer immune confound summary
│   ├── sensitivity_absolute_vs_ratio.csv  # Absolute tumor clearance vs. ratio rankings (27 cohorts)
│   ├── sensitivity_absolute_summary.json  # Absolute vs. ratio Spearman summary
│   ├── sensitivity_within_tcga_16cohorts.csv   # Within-TCGA & patient-paired rankings (16 cohorts)
│   ├── sensitivity_within_tcga_all27_counts.csv # TCGA adjacent-normal eligibility audit (27 cohorts)
│   └── sensitivity_within_tcga_summary.json    # Within-TCGA Spearman & overlap summary
└── figures/
    ├── fig1_redox_window_ranking.{png,svg}
    ├── fig2_gene_heatmap.{png,svg}
    └── fig3_redox_vs_tlr2_overlap.{png,svg}
```


---

## v1.1 Hardening Notes (December 31, 2026)

- **Python version & CI:** Pinned to **Python 3.13** (tested on 3.13.5) with exact dependencies in `requirements.txt`. A ready-to-enable GitHub Actions workflow is staged at `analysis/ci/ci.yml` (`pytest -v -rs`; copy to `.github/workflows/ci.yml` via GitHub UI or a token with `workflow` scope); `test_real_dataset_integrity` skips cleanly when gitignored raw Xena data is not present locally.
- **Trusted SHA-256 verification:** `src/download_data.py` verifies downloaded and cached files against `data/SHA256SUMS.txt` using atomic temporary files before replacing any destination. Mismatches raise `ChecksumMismatchError` (naming the file and both hashes) without overwriting valid cached files. Use `python src/download_data.py --force` for a deliberate data refresh that records new checksums, or `--verify-only` to check local files offline.
- **Preservation of v1.0.1 artifacts:** All v1.0.1 result tables (`results/`) and figures (`figures/`) remain untouched for Zenodo v1.0.1 (`10.5281/zenodo.25855757`) traceability. Running `python run_all.py` writes v1.1 outputs carrying the `redox_expression_index` label (and backward-compatible v1.0.1 aliases) into `results/v1.1/` and `figures/v1.1/`.
