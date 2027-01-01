# Citation Audit Report — Project MARNOX Transfer

**Audit date:** December 31, 2026  
**Audited by:** Grok Bot (independent verification against NCBI PubMed E-utilities `esummary`/`efetch`, PMC, Crossref REST API, and live HTTP checks)  
**Scope:** All citations present in the transferred files (`README.md` / Project MARNOX v0.1, `source_inventory.csv`, Royal Jelly Addendum, Research Summary) and the transferred Mycology Addendum excerpt (including M08 flagged for special verification).

---

## Executive Summary

| Category | Count | Details |
|---|---:|---|
| **VERIFIED** (DOI, PMID/PMCID, title, authors, year match real records) | **20** | 3 core Project MARNOX papers (D01–D03), 6 audited Mycology papers (M01–M03, M08, M10–M11) + 1 live NCI URL (M12), 9 Royal Jelly papers (RJ01–RJ09) + 1 live MSKCC URL (RJ10) = 18 verified papers + 2 verified clinical reference URLs. |
| **MISMATCHED** (real paper, wrong/incomplete metadata or overstated interpretation) | **0** hard metadata mismatches (**1** important statistical nuance flagged on M08; **1** missing PMID on RJ09) | On M08 (PMID 42648714), the pooled OS HR = 0.66 is real, but it is **not statistically significant** (95% CI 0.34–1.28, P = 0.22); must not be cited as a survival benefit. |
| **UNVERIFIED / FABRICATED** | **0** | None of the 20 accessible entries were fabricated. |
| **NOT PRESENT IN TRANSFER (UNAUDITED)** | **5** | **M04, M05, M06, M07, M09** were omitted from the truncated Mycology Addendum message excerpt and were not included in any attached file. They remain **UNAUDITED** until the full Mycology Addendum file is provided. |

> **Special Check — M08 (`PMID 42648714`, 2026):**  
> Prior to verification, `PMID 42648714` was flagged as suspiciously high. Direct verification against NCBI PubMed (`esummary` and full XML `efetch`) confirms it is a **real 2026 publication**:  
> - **Citation:** Sohn BS et al., *"Lentinula edodes in Cancer Treatment: A Systematic Review and Meta-Analysis,"* *Integrative Cancer Therapies* (2026), DOI `10.1177/15347354261483632`, PMID `42648714`.  
> - **Pooled statistics verified verbatim against PubMed abstract:** 22 trials (n = 1,723; 13 RCTs, 9 NRTs). Across the 13 RCTs: tumor response **OR = 1.45 (95% CI 1.01–2.07, P = 0.04)**; overall survival **HR = 0.66 (95% CI 0.34–1.28, P = 0.22 — NOT statistically significant)**; QoL SMD = 0.23 (95% CI -0.16 to 0.62, P = 0.25); no difference in adverse events. The authors explicitly conclude the evidence does not support clear clinical recommendations.

---

## Detailed Entry-by-Entry Audit

### A. Core Quantitative & Mechanistic Entries (Project MARNOX `README.md` & `source_inventory.csv`)

| ID | Claimed Citation | PMID / PMCID | DOI | Status | Verified Record & Notes |
|---|---|---|---|---|---|
| **D01** | Doskey CM et al., *Redox Biol* (2016) 10:274–284 | PMID `27833040` / `PMC5106370` | `10.1016/j.redox.2016.10.010` | **VERIFIED** | Doskey CM et al. (2016 Dec), *Redox Biol*. *"Tumor cells have decreased ability to metabolize H(2)O(2): Implications for pharmacological ascorbate in cancer therapy."* Exact match. |
| **D02** | Klingelhoeffer C et al., *BMC Complement Altern Med* (2012) 12:61 | PMID `22551313` / `PMC3404974` | `10.1186/1472-6882-12-61` | **VERIFIED** | Klingelhoeffer C et al. (2012 May 2), *BMC Complement Altern Med*. *"Natural resistance to ascorbic acid induced oxidative stress is mainly mediated by catalase activity in human cancer cells and catalase-silencing sensitizes to oxidative stress."* Exact match. |
| **D03** | Erudaitius D et al., *Free Radic Biol Med* (2018) 120:356–367 | PMID `29601946` | `10.1016/j.freeradbiomed.2018.03.044` | **VERIFIED** | Erudaitius D et al. (2018 May 20), *Free Radic Biol Med*. *"Calculated cell-specific intracellular hydrogen peroxide concentration: Relevance in cancer cell susceptibility during ascorbate therapy."* Exact match. |

### B. Mycology Workstream Addendum (M01–M12)

| ID | Claimed Citation | PMID / URL | DOI | Status | Verified Record & Notes |
|---|---|---|---|---|---|
| **M01** | Kim S, *Int J Biol Macromol* (2018) 120:1093–1102 | PMID `30149081` | `10.1016/j.ijbiomac.2018.08.115` | **VERIFIED** | Kim S (2018 Dec). *"Hericium erinaceus isolectins recognize mucin-type O-glycans as tumor-associated carbohydrate antigens on the surface of K562 human leukemia cells."* Exact match. |
| **M02** | Carrizo ME et al., *J Biol Chem* (2005) 280:10614–23 | PMID `15596442` | `10.1074/jbc.M411989200` | **VERIFIED** | Carrizo ME et al. (2005 Mar 18). *"The antineoplastic lectin of the common edible mushroom (Agaricus bisporus) has two binding sites, each specific for a different configuration at a single epimeric hydroxyl."* Exact match. |
| **M03** | Singh RS et al., *Curr Protein Pept Sci* (2016) 17:797–807 | PMID `26916164` | `10.2174/1389203717666160226144741` | **VERIFIED** | Singh RS et al. (2016). *"Mushroom Lectins as Promising Anticancer Substances."* Exact match. |
| **M04–M07** | *(Omitted from truncated message excerpt; not in attachments)* | — | — | **UNAUDITED (MISSING)** | Not present in transferred files or conversation text. Must be supplied and audited before relying on them. |
| **M08** | *Lentinula edodes in Cancer Treatment: A Systematic Review and Meta-Analysis* (2026) | PMID `42648714` | `10.1177/15347354261483632` | **VERIFIED** *(nuance flagged)* | Sohn BS et al. (2026), *Integr Cancer Ther*. Real 2026 paper; OR 1.45 (P = 0.04) and HR 0.66 (P = 0.22, **non-significant**) match abstract verbatim. |
| **M09** | *(Omitted from truncated message excerpt; not in attachments)* | — | — | **UNAUDITED (MISSING)** | Not present in transferred files or conversation text. |
| **M10** | Kalaras MD et al., *Food Chem* (2017) 233:429–433 | PMID `28530594` | `10.1016/j.foodchem.2017.04.109` | **VERIFIED** | Kalaras MD et al. (2017 Oct 15). *"Mushrooms: A rich source of the antioxidants ergothioneine and glutathione."* Exact match. |
| **M11** | Narayanan S et al., *Curr Oncol Rep* (2023) | PMID `36995535` | `10.1007/s11912-023-01408-2` | **VERIFIED** | Narayanan S et al. (2023 Jun). *"Medicinal Mushroom Supplements in Cancer: A Systematic Review of Clinical Studies."* Exact match. |
| **M12** | NCI Medicinal Mushrooms PDQ | `https://www.cancer.gov/about-cancer/treatment/cam/hp/mushrooms-pdq` | — | **VERIFIED** | Live HTTP 200 authoritative NCI PDQ page. |

### C. Royal Jelly & 10-HDA Addendum (RJ01–RJ10)

| ID | Claimed Citation | PMID / PMCID / URL | DOI | Status | Verified Record & Notes |
|---|---|---|---|---|---|
| **RJ01** | Lin XM et al., *BioMed Res Int* (2020) 3042636 | PMID `33376719` | `10.1155/2020/3042636` | **VERIFIED** | Lin XM et al. (2020). *"10-HDA Induces ROS-Mediated Apoptosis in A549 Human Lung Cancer Cells by Regulating the MAPK, STAT3, NF-κB, and TGF-β1 Signaling Pathways."* Exact match. |
| **RJ02** | Jovanović MM et al., *Food Technol Biotechnol* (2022) | PMID `35910272` | `10.17113/ftb.60.02.22.7495` | **VERIFIED** | Jovanović MM et al. (2022 Jun). *"Royal Jelly and trans-10-Hydroxy-2-Decenoic Acid Inhibit Migration and Invasion of Colorectal Carcinoma Cells."* Exact match. |
| **RJ03** | Lin Y et al., *Foods* (2026) 15:1608 | PMID `42121549` | `10.3390/foods15091608` | **VERIFIED** | Lin Y et al. (2026 May 6). *"10-Hydroxy-2-decenoic Acid Suppresses Colorectal Cancer Progression by Inhibiting Wnt/β-Catenin Signaling and Promoting Apoptosis."* Confirmed via both PubMed & Crossref. |
| **RJ04** | Yan G et al., *Eur J Pharmacol* (2026) 1033:179257 | PMID `42628622` | `10.1016/j.ejphar.2026.179257` | **VERIFIED** | Yan G et al. (2026 Oct 15). *"10-Hydroxy-2-decenoic acid, a bioactive component of royal jelly, induces p53-Mediated apoptosis in cholangiocarcinoma in vitro and in vivo."* Confirmed via both PubMed & Crossref. |
| **RJ05** | Albalawi AE et al., *Molecules* (2021) 26:7021 | PMID `34834112` | `10.3390/molecules26227021` | **VERIFIED** | Albalawi AE et al. (2021 Nov 20). *"Anti-Tumor Effects of Queen Bee Acid (10-Hydroxy-2-Decenoic Acid) Alone and in Combination with Cyclophosphamide and Its Cellular Mechanisms against Ehrlich Solid Tumor in Mice."* Exact match. |
| **RJ06** | Okumura N et al., *Int J Mol Sci* (2021) 22:12973 | PMID `34884772` | `10.3390/ijms222312973` | **VERIFIED** | Okumura N et al. (2021 Nov 30). *"Royal Jelly Protects against Epidermal Stress through Upregulation of the NQO1 Expression."* Exact match. |
| **RJ07** | Ali AM & Kunugi H, *Immuno* (2021) 1:212–222 | *(Not PubMed-indexed; verified via Crossref)* | `10.3390/immuno1030013` | **VERIFIED** | Ali & Kunugi (2021-07-12), *Immuno*. *"The Effects of Royal Jelly Acid, 10-Hydroxy-trans-2-decenoic Acid, on Neuroinflammation and Oxidative Stress in Astrocytes Stimulated with Lipopolysaccharide and Hydrogen Peroxide."* Exact match via Crossref. |
| **RJ08** | Fan P et al., *Front Nutr* (2022) | PMID `35711556` | `10.3389/fnut.2022.873892` | **VERIFIED** | Fan P et al. (2022). *"10-Hydroxydec-2-Enoic Acid Reduces Hydroxyl Free Radical-Induced Damage to Vascular Smooth Muscle Cells by Rescuing Protein and Energy Metabolism."* Exact match. |
| **RJ09** | Yan CY et al., *Bioengineering (Basel)* (2024) | `PMC11118532` | — | **VERIFIED** | Yan CY et al. (2024 May 16), *Bioengineering (Basel)*. *"Antioxidant and Anti-Inflammatory Properties of Hydrolyzed Royal Jelly Peptide in Human Dermal Fibroblasts: Implications for Skin Health and Care Applications."* Confirmed via NCBI PMC `esummary`. |
| **RJ10** | MSKCC Integrative Medicine — Royal Jelly | `https://www.mskcc.org/cancer-care/integrative-medicine/herbs/royal-jelly` | — | **VERIFIED** | Live HTTP 200 authoritative MSKCC clinical summary. |

---

## Audit Takeaways
1. **No fabricated citations were found** among the 20 accessible entries — including the three 2026 papers (`PMID 42648714`, `PMID 42121549`, `PMID 42628622`), all of which are real records on PubMed and Crossref as of December 31, 2026.
2. **Five entries (M04–M07, M09) remain unaudited** solely because they were not included in the transferred files or message excerpt.
3. **Structural defect in the prior workstream:** The prior assistant built detailed addenda for secondary hypotheses (mycology and royal jelly) while leaving the **core pharmacological ascorbate / H₂O₂ clinical and mechanistic literature** almost entirely undocumented in the register (only 3 preclinical papers: D01–D03). That gap is filled in `02_core_evidence_register.md`.


---

## Phase 2 Audit Addendum — Verification of Previously Missing Mycology Rows (M04–M07, M09)

**Audited:** December 31, 2026 via NCBI PubMed E-utilities `esummary`. All 5 previously missing rows were supplied and verified:

| ID | Claimed Citation | PMID | DOI | Status | Verified Record |
|---|---|---|---|---|---|
| **M04** | *Inonotus obliquus*, *Commun Biol* (2024) | PMID `38396285` | `10.1038/s42003-024-05853-y` | **VERIFIED** | Wold CW et al. (2024 Feb 23), *Commun Biol*. *"Fungal polysaccharides from Inonotus obliquus are agonists for Toll-like receptors and induce macrophage anti-cancer activity."* |
| **M05** | Lu H et al., *Clin Cancer Res* (2011) | PMID `21068144` | `10.1158/1078-0432.CCR-10-1763` | **VERIFIED** | Lu H et al. (2011 Jan 1), *Clin Cancer Res*. *"Polysaccharide krestin is a novel TLR2 agonist that mediates inhibition of tumor growth via stimulation of CD8 T cells and NK cells."* |
| **M06** | Deng G et al., *J Cancer Res Clin Oncol* (2009) | PMID `19253021` | `10.1007/s00432-009-0562-z` | **VERIFIED** | Deng G et al. (2009 Sep), *J Cancer Res Clin Oncol*. *"A phase I/II trial of a polysaccharide extract from Grifola frondosa (Maitake mushroom) in breast cancer patients: immunological effects."* |
| **M07** | Jin X et al., *Cochrane Database Syst Rev* (2016) | PMID `27045603` | `10.1002/14651858.CD007731.pub3` | **VERIFIED** | Jin X et al. (2016 Apr 5), *Cochrane Database Syst Rev*. *"Ganoderma lucidum (Reishi mushroom) for cancer treatment."* |
| **M09** | Cordycepin (2025) | PMID `39508147` | `10.1002/1873-3468.15046` | **VERIFIED** | Lawrence S et al. (2025 Feb), *FEBS Lett*. *"Cordycepin generally inhibits growth factor signal transduction in a systems pharmacology study."* |

**Updated Total Across Original Transfer:** **25 / 25 VERIFIED** (23 papers + 2 live clinical reference URLs), **0 MISMATCHED**, **0 FABRICATED**, **0 UNAUDITED**.
