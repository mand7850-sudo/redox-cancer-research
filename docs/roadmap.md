# Project MARNOX — Research Progress, Independent Evaluation & Development Roadmap

**Project Lead:** Amanda Rae Baker  
**ORCID:** [0009-0008-7561-9832](https://orcid.org/0009-0008-7561-9832)  
**Date:** December 31, 2026  
**Milestone:** v1.1 Hardening (archived v1.0.1 Zenodo release: [`10.5281/zenodo.25855757`](https://doi.org/10.5281/zenodo.25855757))  
**Research Status:** Exploratory computational oncology and evidence synthesis  
**Audit Attribution:** Adapted from an independent AI-assisted audit of the v1.0.1 repository, updated in v1.1 to incorporate the sensitivity stress-tests (`../analysis/SENSITIVITY.md`) and the addition of `manuscript/` to this repository.

---

## How to Read Status Categories in This Document

To keep evidence boundaries explicit, every item in this roadmap is assigned to one of three distinct categories:

1. **Completed & Verified in Repository** — Code, data tables, figures, tests, or statistical checks present in this repository and verified (either during the v1.0.1 independent AI-assisted audit or by automated v1.1 hardening checks).
2. **Completed in Manuscript (Now in Repository, Not Yet Independently Audited)** — Work completed in the PRISMA-ScR scoping review manuscript and protocol (`manuscript/manuscript.md`, `manuscript/protocol.md`). These files were outside the repository during the v1.0.1 audit (which caused the reviewer to flag PRISMA-ScR adoption and full citation verification as outstanding). In v1.1 they have been added to `manuscript/` so independent reviewers can audit them directly, but they have **not yet undergone independent external re-verification**.
3. **Hypothesis / Planned Validation** — Open scientific hypotheses, future computational refinements, or wet-lab/clinical validation that have neither been completed nor demonstrated.

---

## 1. Executive Summary

Project MARNOX (*Mycelial Adjuvants and Redox-Normalized OXidative Therapy*) has progressed from an original hypothesis concerning hydrogen peroxide–mediated cancer-cell destruction into a structured, evidence-based computational oncology and literature-synthesis initiative.

The project investigates whether measurable differences in peroxide metabolism, iron homeostasis, oxidative stress regulation, and immune signaling can help identify potential vulnerabilities in malignant cells while preserving non-malignant cells.

An **independent AI-assisted audit** of the v1.0.1 repository included source-code inspection, documentation review, independent recalculation of reported statistical correlations, and targeted verification of foundational scientific publications. The audit concluded that MARNOX is sufficiently developed for preliminary academic discussion, expert feedback, and potential research collaboration. **It does not constitute a validated predictive model, a demonstrated therapeutic combination, or a clinically established treatment.**

---

## 2. Research Accomplishments

### Completed & Verified in Repository
- Evidence registers covering pharmacological ascorbate, H₂O₂-mediated oxidative stress, catalase heterogeneity, iron homeostasis/Fenton chemistry, ferroptosis, fungal-derived immunomodulators (*Trametes versicolor* PSK), TLR2/CD8⁺/NK-cell signaling, and positive, negative, and inconclusive clinical trials.
- Preserved negative findings and closed hypotheses (`docs/dead-ends.md`), including direct H₂O₂ co-formulation, antioxidant antagonism, and royal jelly/10-HDA.
- Reproducible pan-cancer transcriptomic pipeline (`analysis/`) across 8,732 primary tumors, 27 TCGA tumor types, and 32 genes from the harmonized UCSC Xena Toil TCGA + GTEx dataset.
- Four baseline sensitivity checks (independently cross-checked in the v1.0.1 audit) plus three targeted reviewer stress-tests in [`../analysis/SENSITIVITY.md`](../analysis/SENSITIVITY.md): myeloid-infiltration confounding, absolute tumor `CAT` transcript expression vs. tumor-to-normal ratio, and within-TCGA adjacent-normal analysis.
- v1.1 hardening: trusted SHA-256 checksum verification on download/cache (`analysis/src/download_data.py`), dual licensing (`LICENSE` MIT for code; `LICENSE-DOCS` CC BY 4.0 for docs/manuscript/data), score rename to **exploratory redox-expression index** with v1.0.1 outputs and aliases preserved alongside, GitHub Actions CI workflow staged at `analysis/ci/ci.yml` (pending `.github/workflows/ci.yml` activation), and `CHANGELOG.md`.
- Research attribution via ORCID (`0009-0008-7561-9832`), `CITATION.cff`, and Zenodo v1.0.1 DOI (`10.5281/zenodo.25855757`).

### Completed in Manuscript (Now in Repository in v1.1, Not Yet Independently Audited)
- PRISMA-ScR scoping review manuscript (`manuscript/manuscript.md`, `manuscript/manuscript.docx`) and protocol (`manuscript/protocol.md`, `manuscript/protocol.docx`), documenting all search strings, inclusion/exclusion criteria, and ten-field data charting.
- Programmatic audit of all 92 PMIDs across the project against NCBI PubMed E-utilities (single-reviewer execution; awaiting independent dual-reviewer verification).

---

## 3. Computational Research Findings & Post-Sensitivity Candidate Revision

The computational analysis uses harmonized TCGA and GTEx gene expression data from the UCSC Xena Toil RNA-seq Recompute project.

| Research metric | Result (Verified in Repository) |
|---|---|
| Primary tumor samples | 8,732 |
| Cancer types analyzed | 27 |
| Genes investigated | 32 |
| Baseline sensitivity analyses | 4 (independently cross-checked) |
| Reviewer stress-tests (v1.0.1 → v1.1) | 3 (myeloid confound, absolute vs. ratio, within-TCGA) |
| Cancer types excluded for insufficient normal references | 6 |

The analytical framework examines three biological dimensions:
1. Peroxide-clearance–associated gene expression.
2. Iron transport and homeostasis–associated gene expression.
3. Immune signaling associated with bulk-tissue `TLR2` (which cannot distinguish myeloid-associated from malignant-cell expression) and cytotoxic immune-cell markers.

The analysis is strictly descriptive and hypothesis-generating. In v1.1 (December 31, 2026), the primary composite metric was renamed from *redox window score* (v1.0.1 alias) to **exploratory redox-expression index** (`redox_expression_index`) so the terminology does not imply a validated therapeutic window.

### Exploratory Candidate Overlap — Revised After Sensitivity Stress-Tests

In v1.0.1, three cancer types fell in the top tertile of both the exploratory redox-expression index and bulk `TLR2` expression: **CESC** (#2 index, #9 TLR2, n = 304), **HNSC** (#6 index, #5 TLR2, n = 518), and **KIRC** (#8 index, #4 TLR2, n = 530). Following the three targeted sensitivity stress-tests documented in [`../analysis/SENSITIVITY.md`](../analysis/SENSITIVITY.md), that overlap table is superseded as follows:

| Cancer type | Baseline Index / TLR2 Rank | Sensitivity Stress-Test Verdict (Verified in Repository) | Current Status |
|---|---|---|---|
| **HNSC** (Head & neck squamous, n = 518) | #6 / #5 | Weakest myeloid confound ($\rho_{\text{core}} = 0.384$, adjusted `TLR2` rank rises **#5 → #3**); genuinely low absolute tumor `CAT` transcript expression (4th lowest of 27); ranks **#3 of 16** within TCGA alone. | **Only overlap candidate surviving all three checks** (exploratory only) |
| **CESC** (Cervical & endocervical, n = 304) | #2 / #9 | Moderate myeloid confound ($\rho_{\text{core}} = 0.524$, adjusted `TLR2` rank #9 → #5); genuinely low absolute tumor `CAT` transcript expression (3rd lowest of 27); **cannot be verified within TCGA** ($n_{\text{adj}} = 3 < 10$). | **Unverifiable within TCGA** |
| **KIRC** (Kidney clear cell, n = 530) | #8 / #4 | **Confounded on both axes:** (1) myeloid-driven `TLR2` ($\rho_{\text{core}} = 0.811$, #3 most myeloid-infiltrated tumor in TCGA; myeloid-adjusted `TLR2` rank drops **#4 → #15**); (2) normal-kidney baseline artifact — despite a large tumor-vs-normal ratio drop, KIRC tumors retain **~91 TPM absolute `CAT` transcript expression** (**#5 highest of 27** cancers; on absolute tumor expression, KIRC's rank changes from **#3 → #12** on the 14-gene clearance deficit, **#8 → #23** on the catalase-specific deficit, and **#8 → #23** on the composite exploratory redox-expression index). | **Downgraded — excluded as primary overlap candidate; retained as a secondary mechanistic comparator** |

These rankings identify computational cohorts for future methodological scrutiny, not demonstrated treatment-responsive patient populations.

---

## 4. Independent Statistical Verification (Completed & Verified in Repository)

All four baseline Spearman rank correlations were independently recalculated from the committed v1.0.1 result tables during the independent AI-assisted audit:

| Sensitivity comparison | Spearman $\rho$ |
|---|---|
| GTEx-only normal reference | 0.9423 |
| Catalase-weighted composite | 0.8987 |
| Ferritin-inclusive composite | 0.8968 |
| TCGA adjacent-normal reference | 0.6794 |

The lower agreement under the TCGA adjacent-normal specification ($\rho = 0.6794$) confirms that normal-tissue reference selection is a material methodological limitation. These correlations measure ranking stability under alternative scoring definitions, **not** biological predictive accuracy.

---

## 5. Supporting Scientific Evidence (Verified Against PubMed)

| Publication | PMID | Relevance |
|---|---|---|
| Doskey et al., 2016 | `27833040` | Differences in H₂O₂ metabolism among malignant and non-malignant cell models. |
| Satoh et al., 1996 | `8917416` | PSK-associated enhancement of ascorbyl radical intensity and cytotoxicity in cancer cell cultures (paywalled full text; charted from verified PubMed XML abstract). |
| Lu et al., 2011 | `21068144` | PSK-mediated TLR2 activation and CD8⁺/NK-cell antitumor activity in preclinical models. |
| Bodeker et al., 2024 | `39369582` | Randomized phase II clinical trial of adjunctive IV pharmacological ascorbate in metastatic PDAC (median OS 16.0 vs. 8.3 months, HR = 0.46, P = 0.030; n = 36 randomized). |
| Wang et al., 2022 | `35929990` | Negative primary mPFS endpoint in the 442-patient VITALITY phase III RCT in unselected metastatic colorectal cancer (8.6 vs. 8.3 months, P = 0.10). |

Existing studies do **not** establish the safety, selectivity, or efficacy of combining fungal compounds with pharmacological ascorbate.

---

## 6. Preserved Negative & Contradictory Findings

### Clinical Benchmark Disagreement
On the exploratory redox-expression index:
- **Pancreatic adenocarcinoma (PAAD):** ranks **27th of 27**, despite holding the strongest randomized clinical survival signal for adjunctive pharmacological ascorbate (Bodeker et al., 2024, PMID `39369582`).
- **Glioblastoma (GBM):** ranks **20th of 27**, despite iron-MRI-stratified clinical PFS signals (Petronek et al., 2024, PMID `37773633`).

Potential biological and technical explanations (all **Hypotheses / Planned Validation**, not established facts): tumor and stromal cell composition (desmoplastic stroma in PDAC); divergence between mRNA abundance, protein levels, and catalase/peroxiredoxin enzyme activity; unmeasured labile iron pools; mitochondrial oxidative metabolism; tumor-specific antioxidant adaptations; and baseline-biology vs. combination-therapy effects.

**The disagreement is preserved as an important methodological finding rather than excluded or adjusted to produce a preferred result.**

### Preserved Review & Evidence Limitations
- **Single-reviewer screening and charting** in the scoping review manuscript (dual independent review remains needed before journal submission).
- **Paywalled 1996 primary paper:** Satoh et al., 1996 (PMID `8917416`) was charted from its verified PubMed XML abstract and metadata because full text is behind a paywall; missing experimental details are coded as not accessible rather than estimated.
- **Database coverage:** PubMed and Europe PMC under-index Japanese and Chinese biomedical databases where historical PSK literature may reside.

---

## 7. Scientific Limitations

1. **Absence of validated response labels:** No public dataset contains millimolar ascorbate selectivity outcomes sufficient to train or validate a predictive model.
2. **Transcriptomic limitations:** Bulk mRNA does not measure protein abundance, catalase/peroxiredoxin enzyme activity, or biochemical redox flux.
3. **Bulk tissue heterogeneity:** Bulk RNA mixes malignant, stromal, and infiltrating immune cells (demonstrated quantitatively in KIRC, $\rho = 0.811$).
4. **Immune signaling uncertainty:** `TLR2` mRNA alone does not establish functional immune responsiveness or PSK benefit.
5. **Reference population bias:** The normal-tissue baseline drives much of the tumor-to-normal ratio deficit. The normal 14-gene clearance baseline vs. the tumor-normal 14-gene clearance deficit correlates at $\rho = 0.838$ across cohorts; the catalase-specific correlation (normal `CAT` vs. `CAT` deficit) is $\rho = 0.587$. These are different correlations and are not interchangeable.
6. **Scoring assumptions:** Gene directions and composite weights are exploratory and unvalidated.
7. **Uncertainty estimation:** Bootstrap CIs do not propagate uncertainty from reference selection or cross-cohort Z-standardization.
8. **Clinical translation:** Separate ascorbate and PSK findings do not establish safety or efficacy of combined use.

---

## 8. Technical & Reproducibility Audit Status

| Repository component | v1.0.1 Audit Evaluation | v1.1 Status (Verified in Repository) |
|---|---|---|
| Gene configuration | Clearly defined biological modules and directions | Retained; terminology updated to exploratory redox-expression index |
| Statistical analysis | Effect sizes, BH FDR, bootstrap CIs | Retained; v1.0.1 tables preserved alongside v1.1 outputs |
| Data loading | Needs stronger duplicate/missing/patient validation | Planned (Phase II/III) |
| Data integrity | SHA-256 generated but not verified before overwrite | **Fixed in v1.1:** verifies against committed `SHA256SUMS.txt` before atomic replace; fails loudly on mismatch; `--force` refresh flag + unit tests |
| Testing | Synthetic unit tests; real-data test conditional | **Expanded in v1.1:** added checksum pass/fail/force tests & alias tests; real-data test skips cleanly when raw data is absent |
| Software dependencies | Pinned in `requirements.txt` | Pinned + Python 3.13 documented in README and CI |
| Continuous integration | Missing | **Staged in v1.1:** workflow authored at `analysis/ci/ci.yml` (`pytest -v -rs`, Python 3.13); pending activation at `.github/workflows/ci.yml` (push PAT lacks `workflow` scope) |
| Citation metadata | ORCID, versioning, Zenodo DOI | Retained; updated with v1.1 dual-license & rename notes |
| Licensing | No standalone license files | **Added in v1.1:** `LICENSE` (MIT, code) and `LICENSE-DOCS` (CC BY 4.0, docs/manuscript/data) |
| Manuscript visibility | Not in repo during v1.0.1 audit | **Added in v1.1:** `manuscript/` committed for direct auditability |

---

## 9. Originality and Potential Contribution

Hydrogen peroxide–mediated oxidative injury, pharmacological ascorbate, fungal immunomodulation, and ferroptosis are established fields. Project MARNOX does not claim discovery of these mechanisms or priority over prior researchers. Its potential contribution is an open, auditable synthesis and methodological gap analysis separating live, orphaned, and closed routes while documenting negative and contradictory findings transparently.

---

## 10. Development Roadmap — v1.1 and Beyond

### Phase I — Strengthen Scientific Evidence
- **Adopt PRISMA-ScR reporting principles & formal inclusion/exclusion criteria:** *Completed in manuscript (`manuscript/manuscript.md`, `manuscript/protocol.md`), now added to this repository in v1.1 for direct auditability; not yet independently audited.*
- **Expand citation verification across all project references (92 PMIDs audited against PubMed):** *Completed in manuscript/project audit, now auditable in this repository; not yet independently re-verified by a second reviewer.*
- **Document contradictory findings (PAAD 27/27, GBM 20/27, KIRC downgrade, VITALITY negative RCT) and evidence quality:** *Completed & verified in repository and manuscript (v1.1).*
- **Complete full-text verification of Satoh et al. (1996, PMID `8917416`) via interlibrary loan:** *Planned validation.*
- **Dual independent reviewer screening and non-English database coverage (J-STAGE / Ichushi / CNKI):** *Planned validation.*

### Phase II — Improve Computational Methodology
- **Rename score to exploratory redox-expression index while preserving v1.0.1 outputs and aliases:** *Completed & verified in repository (v1.1).*
- **Initial myeloid-infiltration, absolute-vs-ratio, and within-TCGA sensitivity checks:** *Completed & verified in repository (`../analysis/SENSITIVITY.md`).*
- **Tumor purity & cell-type deconvolution, proteomic (CPTAC/HPA) and single-cell transcriptomic validation, reference-selection uncertainty propagation, and independent cohort replication:** *Hypotheses / Planned validation.*

### Phase III — Strengthen Software and Data Integrity
- **Trusted SHA-256 checksum verification on download/cache (`--force` escape hatch + tests):** *Completed & verified in repository (v1.1).*
- **Automated continuous integration (`analysis/ci/ci.yml`, Python 3.13):** *Workflow authored and staged in v1.1; copy to `.github/workflows/ci.yml` via GitHub web UI or a `workflow`-scoped token to activate.*
- **Standalone dual licensing (`LICENSE` MIT + `LICENSE-DOCS` CC BY 4.0) and `CHANGELOG.md`:** *Completed & verified in repository (v1.1).*
- **Stronger duplicate/patient-level data-loader validation and container/lockfile environment verification:** *Planned validation.*

### Phase IV — Machine-Learning Feasibility *(Conditional / Planned Validation Only)*
Machine-learning development remains strictly conditional on identifying datasets with directly measured millimolar ascorbate selectivity outcomes. No predictive model exists today, and none will be claimed without external biological validation, lineage/dataset confounding controls, leakage prevention, and documented failure conditions.

### Phase V — Academic Review and Collaboration *(Planned Validation)*
Seek qualified academic critique from cancer redox biologists, computational oncologists, bioinformaticians, biostatisticians, cancer immunologists, medicinal mycology researchers, and translational oncology investigators. Any biological or clinical testing must occur under qualified institutional and ethical oversight.

---

## 11. Current Research Readiness

| Milestone | Status | Category |
|---|---|---|
| Foundational literature investigation & PRISMA-ScR manuscript | Completed; added to repo in v1.1 | Manuscript (awaiting independent audit) |
| 92-PMID PubMed verification audit | Completed (single reviewer) | Manuscript / Repo (awaiting dual review) |
| Exploratory computational characterization & 7 sensitivity checks | Completed | Completed & verified in repository |
| Statistical output cross-check (4 baseline correlations) | Completed | Completed & verified in repository |
| Software hardening (checksums, dual license, CI, v1.1 rename) | Completed in v1.1 | Completed & verified in repository |
| Full independent raw-data pipeline replication | Pending | Planned validation |
| Independent biological / wet-lab selectivity validation | Pending | Hypothesis / Planned validation |
| Validated machine-learning model | Not established | Hypothesis / Planned validation |
| Preliminary academic discussion | Ready | — |
| Formal peer-reviewed publication | Further development required | Planned validation |
| Clinical validation of MARNOX | Not established | Hypothesis / Planned validation |

---

### Final consistency pass (December 31, 2026)

Completed in v1.1 (merged to `main`, released as v1.1.0, archived as doi:10.5281/zenodo.25857123): evidence classification (nine publications: seven primary in vitro experimental reports, one primary in vivo mouse study, one narrative review), qualified comparator wording, peroxide-mechanism qualification, search reporting including CiNii Research and J-STAGE, PRISMA-ScR checklist and flow diagram, computational interpretive limits, Bodeker 2024 details, previous-version DOI labelling, third-party attribution, and biography clarification.

Still open: three abstract-only full texts unread; four unresolved records; inaccessible databases (Ichushi Web, CNKI, Wanfang, CQVIP and others); incomplete Europe PMC screening and cross-set deduplication; single-reviewer screening; CI workflow not active (to be activated by the author through the GitHub web editor); v1.1 not deposited; publication venue and possible manuscript split undecided.

## 12. Research Integrity, AI Transparency, and Safety Statement

Project MARNOX is an independent research initiative dedicated to scientific investigation, computational analysis, and evidence synthesis.

It does **not** recommend hydrogen peroxide administration, unapproved cancer treatments, self-experimentation, or modification of established oncology care.

**AI Assistance Transparency:** AI tools were used transparently to assist with literature search execution, citation verification scripting, computational code development, and the independent v1.0.1 methodology audit. All research questions, editorial decisions, and published repository contents were directed and reviewed by Amanda Rae Baker. Scientific findings remain subject to independent verification, reproducibility, and qualified expert review.

The v1.0.1 independent AI-assisted audit included repository inspection, independent recalculation of four reported baseline statistical correlations, and targeted publication verification. It did not include a full raw-data pipeline rerun, comprehensive test-suite execution, biological experimentation, complete 92-PMID re-verification, or review of the manuscript (which was outside the repository at v1.0.1 and has now been added in v1.1).

---

## Conclusion

Project MARNOX has established a transparent, auditable computational oncology and evidence-synthesis foundation connecting redox biology, fungal immunomodulation, and cancer-cell vulnerability. The immediate objective is not to demonstrate a cure, but to determine whether the observed methodological gaps and exploratory associations represent reproducible, biologically meaningful relationships worthy of qualified laboratory investigation.

*Evidence before enthusiasm. Reproducibility before prediction. Selectivity before potency.*
