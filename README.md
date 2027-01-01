# Project MARNOX — Pharmacological Ascorbate, Peroxide Selectivity & Feasible Fungal Adjuvant Routes

[![Previous version v1.0.1 DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25855757.svg)](https://doi.org/10.5281/zenodo.25855757)

*The DOI badge above is the concept DOI, which always resolves to the latest version. Version 1.1 is archived as 10.5281/zenodo.25857123; the earlier v1.0.1 record is 10.5281/zenodo.25855758.*

**Project Lead:** Amanda Rae Baker  
**Last Verified:** December 31, 2026 (all PMIDs and DOIs verified against NCBI PubMed E-utilities and Crossref; clinical trial statuses verified against ClinicalTrials.gov API v2)

**Project name:** This project is called Project MARNOX, named for Marna. MARNOX is also a study acronym: Mycelial Adjuvants and Redox-Normalized OXidative therapy.

> **Safety & Scope Statement:** This repository contains **literature and evidence-quality research only**. Nothing in this repository is medical advice, a clinical protocol, or a formulation. Direct systemic hydrogen peroxide is dangerous and non-viable; **nothing described here is to be attempted outside controlled clinical research.**

---

## What This Is, In Three Sentences

This repository audits whether hydrogen peroxide can be made selectively toxic to tumors, and finds that the only serious clinical route is pharmacological high-dose intravenous ascorbate, which generates a localized peroxide flux in tumor tissue rather than being given as peroxide itself. It pairs a citation-verified evidence review of that literature, including the large trials that failed, with a reproducible TCGA/GTEx analysis ranking 27 cancer types by how far their peroxide-clearing capacity falls short of matched normal tissue. It makes no claim that any approach described here is safe or effective in patients: the ranking is exploratory and hypothesis-generating, and its single surviving candidate cohort has not yet been tested against a permutation null.

## Core Hypothesis (Plain Language)

Hydrogen peroxide (H₂O₂) is cytotoxic to any cell, so therapeutic utility depends entirely on **selectivity**. Many tumors clear H₂O₂ more slowly than matched normal tissues due to lower or heterogeneous catalase and peroxiredoxin activity (Doskey et al. *Redox Biol* 2016, PMID `27833040`; Klingelhoeffer et al. *BMC Complement Altern Med* 2012, PMID `22551313`) and carry elevated labile intracellular iron that converts H₂O₂ into hydroxyl radicals via Fenton chemistry (Schoenfeld et al. *Cancer Cell* 2017, PMID `28366679`).

Because direct systemic H₂O₂ is destroyed instantly by blood catalase and causes lethal gas emboli, the serious clinical delivery route is **pharmacological high-dose intravenous (IV) ascorbate** (reaching 10–20 mM plasma concentrations, compared with ~150 µM oral ceiling), which auto-oxidizes in extracellular fluid to generate a localized H₂O₂ flux in tumor tissue (Chen et al. *PNAS* 2005, PMID `16157892`; Chen et al. *PNAS* 2007, PMID `17502596`).

## Current Evidence Status

- **Strongest clinical signal:** Randomized phase II trial in metastatic pancreatic ductal adenocarcinoma (PDAC) adding 75 g IV ascorbate to gemcitabine/nab-paclitaxel improved median overall survival from **8.3 to 16.0 months** without added toxicity (Bodeker et al. *Redox Biol* 2024, PMID `39369582`). In glioblastoma, T2*-weighted MRI iron imaging stratified ascorbate response (Petronek et al. *Clin Cancer Res* 2024, PMID `37773633`).
- **Counter-evidence and limits:** The largest modern trial — VITALITY, a 442-patient phase III RCT in unselected metastatic colorectal cancer — **missed its primary mPFS endpoint** (8.6 vs. 8.3 mo, P = 0.10; Wang et al. *Clin Cancer Res* 2022, PMID `35929990`). IV ascorbate monotherapy produced **zero objective responses** (Stephenson et al. *Cancer Chemother Pharmacol* 2013, PMID `23670640`). Acquired ascorbate resistance in PDAC upregulates H₂O₂ detoxification and drives **EMT, invasion, and metastasis** in vivo (Pope et al. *Redox Biol* 2025, PMID `40440794`). Registry-posted results (first posted July 20, 2026) for **NCT04900792**, a non-randomized sequential phase I safety study adding IV pharmacological ascorbate and ferumoxytol to standard temozolomide chemoradiation in newly diagnosed glioblastoma (actual enrollment 16; 7 and 9 started, 6 and 6 completed), report **zero complete or partial responses** among 11 disease-response-evaluable participants, with stable disease in 4/5 and 5/6; ferumoxytol-related dose-limiting toxicities numbered 2 versus 0 among 6 and 6 evaluable participants, and serious adverse events occurred in 1/6 and 1/6 (alanine aminotransferase increase; seizure). Median PFS was 8 and 6 months and median OS 12 and 13 months, reported with full ranges rather than confidence intervals; the record is active, not recruiting (last update November 27, 2026). This small uncontrolled study does not establish lack of benefit: there was no control arm, registry results are not peer-reviewed comparative efficacy evidence, and mortality cannot be attributed to the study agents. Separately, as counter-evidence to the live PSK immune-priming route rather than to ascorbate itself, Lowenthal et al. (*Biomed Pharmacother* 2023, PMID `36827712`) reported that a crude *Trametes versicolor* mycelium ethanol extract increased MHC-II presentation and **PD-L1** expression in SK-MEL-5 melanoma cells, with no significant MHC-I change. Increased PD-L1 is consistent with immune evasion and is not demonstrated immune effector killing; the extracts are not defined PSK, the fibroblast comparator is unmatched, the viability endpoint was MTT, and the study has no joint ascorbate data.
- **ML modeling reality:** No public pharmacogenomics dataset (DepMap, GDSC, CTRP, PRISM) screens ascorbate in the millimolar range where H₂O₂ cytotoxicity operates. Therefore, **zero validated predictive models exist**, and the scientifically honest computational deliverable is a **multi-omic redox/iron feature-characterization report** (see [`docs/modeling-feasibility.md`](docs/modeling-feasibility.md)).

## What Is Live vs. What Is Closed

This repository focuses on **feasible, evidence-grounded routes** while preserving ruled-out dead ends separately as documented negative findings:

- **LIVE (Primary Recommendation) — Sequenced immune priming after ascorbate-induced immunogenic cell death (ICD):** High-dose IV vitamin C induces ROS-dependent calreticulin exposure and HMGB1 release, recruiting CD8⁺ T cells and NK cells (Cavaliere et al. *Mol Cancer Res* 2026, PMID `42975979`; Magrì et al. *Sci Transl Med* 2020, PMID `32102933`). Separately, oral turkey tail **PSK** (*Trametes versicolor*) is a specific TLR2 agonist whose antitumor effect requires those exact CD8⁺ T-cell and NK-cell populations (Lu et al. *Clin Cancer Res* 2011, PMID `21068144`), with adjuvant RCT survival signals in resected gastric (Oba et al. 2007, PMID `17106715`) and colorectal cancer (Sakamoto et al. 2006, PMID `16133112`).
- **LIVE BUT ORPHANED — Direct fungal + ascorbate co-exposure:** Anchored by **Satoh et al. (*Anticancer Res* 1996, PMID `8917416`)**, who showed by ESR spectroscopy that PSK + ascorbate increased ascorbyl radical intensity and enhanced cytotoxicity in leukemia and glioblastoma lines — followed up by the same group in 1997 (Sakagami et al., PMID `9137474`) but not replicated by an independent laboratory, and missing healthy-cell selectivity controls. The prespecified searches retrieved four publications (three primary in vitro reports and one narrative review); a post hoc broader search (December 31, 2026) found four further in vitro reports and one in vivo mouse study of yeast-derived β-glucan plus sub-pharmacological vitamin C (PMID `22213291`). No matched non-malignant comparator was identified in the accessible evidence. Comparator status remains unconfirmed for three publications assessed from abstracts only (Satoh et al., 1996; Sakagami et al., 1997; Zhao et al., 2017, *Apoptosis*). Consequently, selective cytotoxicity has not been established within the reviewed evidence. For the three records assessed from abstracts only (Satoh 1996, PMID 9137474, PMID 28894987), a matched non-malignant comparator is not reported in the available abstract; because those full texts were not read, this is unreported information rather than confirmed absence. Three Maitake D-fraction + vitamin C papers (PMID `20360893`, `23341484`, `27151580`) used sub-millimolar concentrations (200 µM–0.3 mM), below the pharmacological ascorbate range. The maitake studies used sub-millimolar vitamin C, below the pharmacological ascorbate range, but sub-millimolar exposure does not by itself exclude peroxide-associated injury: Alexander et al. (2013, PMID `23341484`) reported that catalase and glutathione substantially rescued ACHN viability after maitake D-fraction plus vitamin C at 200 µM, which supports peroxide-associated cytotoxicity under those conditions. Healthy-cell controls: confirmed absence in the full texts of Konno 2009, Alexander 2013, and Zhao 2017 (*Integrative Cancer Therapies*). **Key convergence:** turkey tail PSK is implicated in **both** top live routes, making it the single fungal candidate worth serious attention.
- **LIVE (Secondary, Preclinical Only) — Defined fungal small-molecule ferroptosis sensitization:** Cordycepin (PMID `42033088`, `41510324`) and ganoderic acid D / aqueous *Ganoderma* spore fractions (PMID `37180834`, `43233733`) induce GPX4-down / iron-dependent ferroptosis in xenografts, converging with ascorbate's Fenton mechanism.
- **CLOSED (Documented Dead Ends, preserved in [`docs/dead-ends.md`](docs/dead-ends.md)):** Direct H₂O₂ co-formulation (oxidizes proteins and depolymerizes β-glucans; PMID `27987894`, `30722875`, `26242787`); antioxidant/cytoprotective antagonism from high-ergothioneine/GSH whole extracts (PMID `28530594`, `8615839`); and **royal jelly / 10-HDA** (zero combination evidence, cytoprotective antagonism in PMID `34884772`/`35711556`, and fatal human pharmacokinetics in Yamaga et al. 2019, PMID `35548266`).

## Repository Structure

| File | Contents |
|---|---|
| [`docs/live-routes.md`](docs/live-routes.md) | **Feasible LIVE routes only** — verified evidence, open questions, and exact next experiments/analyses |
| [`docs/core-evidence-register.md`](docs/core-evidence-register.md) | 20-entry verified core pharmacological ascorbate / H₂O₂ mechanistic & clinical evidence register |
| [`docs/safety-constraints.md`](docs/safety-constraints.md) | Hard clinical safety boundaries (G6PD deficiency, oxalate nephropathy, iron overload, glucometer interference) |
| [`docs/clinical-trials.md`](docs/clinical-trials.md) | Active and terminated pharmacologic ascorbate oncology trials (ClinicalTrials.gov API v2, Dec 31, 2026) |
| [`docs/modeling-feasibility.md`](docs/modeling-feasibility.md) | Why no validated ML model is possible today, and the DepMap/TCGA/HPA redox-iron feature-characterization plan |
| [`docs/citation-audit.md`](docs/citation-audit.md) | 25/25 citation verification audit and PubMed/Crossref verification methodology |
| [`docs/contribution-path.md`](docs/contribution-path.md) | Independent computational researcher path (Zenodo/OSF DOI, bioRxiv, targeted academic outreach) |
| [`docs/dead-ends.md`](docs/dead-ends.md) | **Preserved negative findings** — CLOSED and WEAK routes (including royal jelly) and search-string audit |
| [`docs/redox-expression-index-analysis.md`](docs/redox-expression-index-analysis.md) | **v1.1** Exploratory redox-expression index & TLR2 analysis, PAAD/GBM benchmark discrepancy, and v1.0.1 alias map |
| [`docs/redox-window-analysis.md`](docs/redox-window-analysis.md) | *Archived v1.0.1* pan-cancer TCGA + GTEx characterization (preserved intact for Zenodo v1.0.1 traceability) |
| [`docs/prisma-scr-checklist.md`](docs/prisma-scr-checklist.md) | Completed PRISMA-ScR checklist (reporting adherence, not independent validation of review quality) |
| [`docs/prisma-scr-flow.md`](docs/prisma-scr-flow.md) | Study-selection flow diagram ([image](docs/prisma-scr-flow.png)) |
| [`docs/roadmap.md`](docs/roadmap.md) | Independent AI-assisted evaluation, post-sensitivity candidate revision, and phased development roadmap |
| [`manuscript/manuscript.md`](manuscript/manuscript.md) | PRISMA-ScR scoping review manuscript ([`.docx`](manuscript/manuscript.docx)) & [protocol](manuscript/protocol.md) ([`.docx`](manuscript/protocol.docx)) |
| [`CHANGELOG.md`](CHANGELOG.md) | Versioned methodological and software hardening changelog (v1.0.1 and v1.1) |
| [`analysis/README.md`](analysis/README.md) | Reproducible Python 3.13 pipeline, verified SHA-256 data manifest, sensitivity stress-tests ([`SENSITIVITY.md`](analysis/SENSITIVITY.md)), CI, and `pytest` suite |

## How to cite

Baker AR. Project MARNOX: Fungal Compounds and Pharmacological Ascorbate — Evidence Register, Scoping Review, and Reproducible Analysis. Version 1.1. Zenodo; 2027. doi:10.5281/zenodo.25857123. Concept DOI (all versions): doi:10.5281/zenodo.25855757. ORCID: 0009-0008-7561-9832.

## Reproducibility & Continuous Integration

- **Python version:** Pinned to **Python 3.13** (tested locally on Python 3.13.5) with exact dependency versions in [`analysis/requirements.txt`](analysis/requirements.txt).
- **Automated testing:** A ready-to-enable GitHub Actions workflow is provided at [`analysis/ci/ci.yml`](analysis/ci/ci.yml) to run `pytest -v -rs` on Python 3.13 on pushes to `main` and on pull requests targeting `main`. It is active at [`.github/workflows/ci.yml`](.github/workflows/ci.yml) and a copy of the source is kept at `analysis/ci/ci.yml`. Unit tests (including SHA-256 checksum verification pass/fail/force paths and v1.0.1 alias checks) run on every commit; `test_real_dataset_integrity` skips cleanly in CI when the gitignored raw Xena files are absent.

## AI Assistance Transparency

AI tools were used to assist with literature search execution, citation verification scripting, Python pipeline development, and an independent v1.0.1 methodology audit. All research questions, interpretations, and repository contents were directed and reviewed by Amanda Rae Baker.

## Licensing

This repository uses a dual-licensing arrangement (Copyright © 2027 Amanda Rae Baker, ORCID 0009-0008-7561-9832). The arrangement applies to the v1.1 development state:

- **Code & software scripts** (`analysis/` code, tests, `.github/`): licensed under the **MIT License** — see [`LICENSE`](LICENSE).
- **Documentation, manuscript, protocol, figures & data tables** (`docs/`, `manuscript/`, `README.md`, `CHANGELOG.md`, `analysis/results/`, `analysis/figures/`): licensed under **Creative Commons Attribution 4.0 International (CC BY 4.0)** — see [`LICENSE-DOCS`](LICENSE-DOCS).
- **Third-party data:** The licences above cover only original material. The transcriptomic analysis uses the UCSC Xena Toil RNA-seq recompute, which includes TCGA and GTEx samples; those data remain under their original terms and are not relicensed here. Attribution: The results shown here are in whole or part based upon data generated by the TCGA Research Network (https://www.cancer.gov/tcga). UCSC Xena: Goldman MJ, et al. Visualizing and interpreting cancer genomics data via the Xena platform. *Nat Biotechnol*. 2020. doi:10.1038/s41587-020-0546-8. Toil recompute: Vivian J, et al. Toil enables reproducible, open source, big biomedical data analyses. *Nat Biotechnol*. 2017. doi:10.1038/nbt.3772. GTEx data are used under the GTEx Portal data-use terms (https://gtexportal.org).
