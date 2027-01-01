# Changelog — Project MARNOX

All notable methodological, software, and documentation changes are recorded here. Historical v1.0.1 artifacts (tables, figures, and documentation archived under Zenodo DOI [`10.5281/zenodo.25855757`](https://doi.org/10.5281/zenodo.25855757)) are preserved intact alongside v1.1 additions.

---

## [v1.1] — 2026-12-31 (Branch `v1.1-hardening`, Pending Review)

*Scope: Repository hardening, methodological transparency, and reproducibility fixes only. No new clinical efficacy claims and no new research hypotheses were added.*

### Methodological & Scientific Changes

1. **Renamed primary composite metric to *exploratory redox-expression index* (`redox_expression_index`)**
   - *Scientific justification:* The v1.0.1 name (*redox window score*) implied a validated therapeutic window, which bulk mRNA expression cannot establish.
   - *Traceability:* All v1.0.1 result tables (`analysis/results/`), figures (`analysis/figures/`), and documentation (`docs/redox-window-analysis.md`) are preserved untouched. Regenerated v1.1 tables (`analysis/results/v1.1/`), SVG figures (`analysis/figures/v1.1/`), and companion documentation (`docs/redox-expression-index-analysis.md`) are added alongside. Backward-compatible v1.0.1 column aliases (`redox_window_score`, `redox_median`, `rank_redox`) are explicitly retained and dated (2026-12-31) in `analysis/src/scoring.py` and v1.1 CSVs.

2. **Elevated the pancreatic (PAAD 27/27) and glioblastoma (GBM 20/27) benchmark disagreement to the manuscript abstract and v1.1 analysis docs**
   - *Scientific justification:* PAAD ranks 27th of 27 on the exploratory redox-expression index (and GBM 20th of 27) despite PAAD showing the strongest randomized clinical survival signal for adjunctive IV pharmacological ascorbate (Bodeker et al., *Redox Biol* 2024, PMID `39369582`; median OS 16.0 vs. 8.3 months, n = 36 randomized), contrasted with the negative phase III VITALITY trial in colorectal cancer (Wang et al., *Clin Cancer Res* 2022, PMID `35929990`; n = 442, mPFS 8.6 vs. 8.3 months, $P = 0.10$). Both PMIDs were re-verified against NCBI PubMed E-utilities. Surfacing this discrepancy in the abstract prevents burying the strongest evidence that bulk transcript scoring misses functional enzyme activity and stromal biology.

3. **Added the PRISMA-ScR scoping review manuscript and protocol into the repository (`manuscript/`)**
   - *Scientific justification:* During the independent AI-assisted audit of v1.0.1, PRISMA-ScR adoption and full 92-PMID citation verification were flagged as outstanding solely because the manuscript and protocol were kept outside the repository. Adding `manuscript/manuscript.md`, `manuscript/protocol.md`, and regenerated `.docx` files makes the scoping review, search logs, single-reviewer limitation, and paywalled Satoh 1996 limitation directly auditable in version control.

4. **Published the post-sensitivity Project Roadmap (`docs/roadmap.md`)**
   - *Scientific justification:* Adapts the independent AI-assisted audit into a living roadmap with two critical corrections: (a) rewrites the exploratory candidate overlap around [`analysis/SENSITIVITY.md`](analysis/SENSITIVITY.md) (downgrading KIRC as confounded on both myeloid-driven `TLR2` [$\rho = 0.811$, rank #4 → #15] and high residual tumor catalase [~91 TPM, #5 highest of 27], flagging CESC as unverifiable within TCGA [$n_{\text{adj}} = 3$], and identifying HNSC as the only overlap candidate surviving all three checks); and (b) explicitly separates work completed and verified in the repository, work completed in the manuscript (now in `manuscript/` and auditable, though not yet part of the v1.0.1 independent audit), and unvalidated hypotheses/planned work. Documents AI assistance transparently.

5. **Corrected the "only four studies" claim after a post hoc search-coverage check (manuscript, protocol, evidence register, and route notes)**
   - *Scientific justification:* The prespecified searches retrieved four in vitro fungal–ascorbate co-administration studies, but a broader search on December 31, 2026 found that this was not the complete eligible literature. Four further in vitro reports were identified: Sakagami et al., 1997 (PMID `9137474`), a follow-up by the same group one year after Satoh et al., 1996; Zhao et al., 2017, *Apoptosis* (PMID `28894987`); Duan et al., 2017 (PMID `28528571`); and Freilich et al., 2014 (DOI `10.4236/jct.2014.514142`, not indexed in PubMed or Europe PMC). One in vivo mouse study combining yeast-derived β-glucan with vitamin C at a sub-pharmacological dose was also identified (Vetvicka and Vetvickova, 2012, PMID `22213291`). The claim that only four studies exist, and the statement that the 1996 PSK finding was never followed up, were therefore incorrect. The corrected text reports what the prespecified searches retrieved, adds the later reports, and keeps the finding that survives: none of the in vitro studies checked, old or new, included a matched non-malignant comparator, so selectivity has still never been measured. The "never followed up in thirty years" framing is removed because Sakagami et al., 1997 is a follow-up by the same group.
   - *Why the original searches missed these records:* The original search strategy was under-specified. The cancer-term list omitted *hepatoma*, *hepatocarcinoma*, and *neuroglioma*; `"beta-glucan"[tiab]` does not match the word *glucan*; PMID `9137474` carries none of the combination or cancer terms in its title or abstract; Freilich et al., 2014 is not indexed in PubMed or Europe PMC; and every query used English-language terms only, although the protocol states that no language restriction was applied at the search stage. Ichushi Web, CNKI, Wanfang, CQVIP, Google Scholar, OpenAlex, BASE, and J-GLOBAL could not be reached. Three 1996 Japanese Sakagami meeting abstracts and one Chinese thesis listing remain unresolved.
   - *Traceability:* The new reports are charted in manuscript Table 2b and added to `docs/core-evidence-register.md` as CB05–CB09. PMIDs `9137474` and `28894987` are marked as assessed from abstracts only. The updated totals are 8 in vitro reports, 1 in vivo mouse study, and 0 clinical anticancer combination trials. The prespecified protocol search is unchanged; the change is recorded as a dated post hoc protocol deviation in `manuscript/protocol.md`. Proposed pilot design controls for the PSK–ascorbate selectivity experiment were added to the manuscript discussion, `docs/live-routes.md`, and the local route notes. Existing negative and contradictory findings, including the VITALITY result, the PAAD 27/27 and GBM 20/27 discrepancy, the HeLa contamination of SMMC-7721, the KIRC confounding, and the unverifiable CESC comparison, are unchanged.

### Independent-Review Corrections (December 31, 2026, audit of `v1.1-hardening`)

1. **Distinguished the 14-gene clearance-baseline correlation from the catalase-specific correlation**
   - *Scientific justification:* The normal-tissue 14-gene clearance baseline versus the tumor-normal 14-gene clearance deficit is Spearman rho = 0.838 (`analysis/results/sensitivity_absolute_summary.json`, `normal_clear14_baseline_vs_clear14_deficit` = 0.8376). The catalase-specific correlation, normal `CAT` versus `CAT` deficit, is rho = 0.587 (`normal_cat_baseline_vs_cat_deficit` = 0.5873). `docs/redox-expression-index-analysis.md` and `docs/roadmap.md` attributed rho = 0.84 to normal-tissue baseline *catalase*, which conflated the two. Each claim now names the correlation it cites. `analysis/SENSITIVITY.md` already reported both values correctly in its detailed section; its summary-table cell now labels which correlation rho = 0.838 is.

2. **Stated which metric each KIRC absolute-expression rank change refers to**
   - *Scientific justification:* On absolute tumor expression, KIRC moves from #3 to #12 on the 14-gene clearance deficit, from #8 to #23 on the catalase-specific deficit, and from #8 to #23 on the composite exploratory redox-expression index (`analysis/SENSITIVITY.md`, Table 2A). The manuscript, `docs/redox-expression-index-analysis.md`, and `docs/roadmap.md` described a drop "from #3 to #23" as an absolute-clearance rank, which mixed the starting rank of the 14-gene metric with the ending rank of the catalase and composite metrics.

3. **Required complete trusted checksum coverage in normal verification mode**
   - *Technical justification:* In normal (non-`--force`) mode, a required data file with no entry in `data/SHA256SUMS.txt` was previously accepted without verification, because its expected digest was `None`. Normal runs and `--verify-only` now fail with `MissingChecksumEntryError` if any required data file is missing from the manifest. A test covers the missing-entry case, and a second test checks that the committed manifest lists every required file. A `--force` refresh no longer drops a required file's checksum or provenance entry when that file is not present locally.

4. **Added the myeloid-marker dataset to data provenance and the checksum manifest**
   - *Technical justification:* `data/toil_myeloid_markers_rsem_tpm.tsv.gz`, fetched by `sensitivity_immune.py` from the same UCSC Xena Toil dataset (`TcgaTargetGtex_rsem_gene_tpm`, version 2016-09-03), was used by the myeloid sensitivity analysis but was absent from `SHA256SUMS.txt`, `MANIFEST.json`, and the provenance notes. It is now recorded with its source, dataset version, 13-gene list, retrieval date (December 31, 2026), size, and SHA-256, and `sensitivity_immune.py` verifies it against the trusted manifest before use.

5. **Distinguished myeloid-associated bulk `TLR2` from demonstrated malignant-cell `TLR2` expression**
   - *Scientific justification:* Bulk RNA mixes malignant, stromal, and infiltrating immune cells, so bulk `TLR2` cannot establish which compartment expresses the receptor. Wording that implied tumor-cell expression was qualified. `analysis/SENSITIVITY.md` had said the HNSC result was "consistent with genuine tumor-cell or non-myeloid `TLR2` expression"; bulk data cannot support that. KIRC remains downgraded as a primary overlap candidate and is retained as a secondary mechanistic comparator: its myeloid-associated `TLR2` signal is informative for a mechanism that runs partly through immune activation, but it cannot be presented as tumor-cell expression.

6. **Classified the included narrative review separately from primary experimental studies**
   - *Scientific justification:* Konno, 2009 (PMID `20360893`) is a single-author narrative review and is now labelled as such in manuscript Table 2 and in `docs/core-evidence-register.md` (CB02). The flagged 1997 Sakagami and Satoh review (PMID `9413196`) is a review, but it is not an included record in the register or the manuscript tables; it appeared only as a citation-chasing lead in the earlier coverage notes. No other included combination record is a review.

7. **Distinguished unreported information from confirmed absence for abstract-only records**
   - *Scientific justification:* Satoh et al., 1996 (PMID `8917416`) is paywalled and was charted from its abstract only, as were Sakagami et al., 1997 (PMID `9137474`) and Zhao et al., 2017, *Apoptosis* (PMID `28894987`). Charting that said a matched non-malignant comparator was "Absent (No)", or that controls were lacking, implied confirmed absence. Those cells and sentences now say the information is not reported in the available abstract and that absence is not confirmed. The conclusion that selectivity has still never been measured is retained, with this qualification.

8. **Clarified v1.1 citation and licensing metadata**
   - *Technical justification:* `CITATION.cff` still declared version 1.0.1 and a single CC-BY-4.0 license. It now declares version 1.1 and both MIT and CC-BY-4.0, and notes that the DOI it carries is the archived v1.0.1 record. `.zenodo.json` now states version 1.1 and the creator ORCID. `LICENSE` now names the ORCID and lists the same CC BY 4.0 scope as `LICENSE-DOCS`. The README citation and licensing section now state version 1.1, the dual-license scope, and Amanda Rae Baker, ORCID 0009-0008-7561-9832. Flagged, not fixed: v1.1 has no Zenodo DOI of its own, and a new Zenodo deposit would be required before v1.1 can be cited by a version DOI. Zenodo was not contacted.

9. **Corrected the README instructions for activating continuous integration**
   - *Technical justification:* The workflow at `analysis/ci/ci.yml` runs on pushes to `main` and `v1.1-hardening` and on pull requests targeting `main`, but the README said it runs on every push and pull request to `main`. The README now matches the workflow and describes placing it at `.github/workflows/ci.yml` through the GitHub web editor. The workflow was not activated in this round.

*Literature integration (review item 9):* The post hoc search-coverage correction committed in `86c1725` was re-checked against these edits and left otherwise unchanged. Existing negative and contradictory findings, the historical v1.0.1 documentation (`docs/redox-window-analysis.md`), and original data are preserved.

### Software & Data-Integrity Hardening

6. **Trusted SHA-256 checksum verification on data download and cache (`analysis/src/download_data.py`)**
   - *Technical justification:* Previously `download_data.py` generated `SHA256SUMS.txt` but never verified freshly downloaded or cached files against committed trusted hashes before overwriting. Downloads now write to a temporary file first, verify SHA-256 against `analysis/data/SHA256SUMS.txt`, fail loudly with `ChecksumMismatchError` (naming the file and both hashes) on mismatch without touching any valid cached file, and replace atomically only after verification passes. Added `--force` for explicit data refreshes and `--verify-only` for offline checks, plus unit tests covering passing, failing/cache-preserving, and `--force` paths.

7. **Standalone dual licensing (`LICENSE` and `LICENSE-DOCS`)**
   - *Technical justification:* Separated software licensing (MIT in `LICENSE`, copyright Amanda Rae Baker, 2027) from documentation, manuscript, protocol, figures, and result tables (CC BY 4.0 in `LICENSE-DOCS`), with consistent notes in `README.md`, `CITATION.cff`, and `.zenodo.json`.

8. **Continuous Integration Workflow Staged (`analysis/ci/ci.yml`)**
   - *Technical justification:* Authored a GitHub Actions workflow to run `pytest -v -rs` on pinned Python 3.13 and pinned `analysis/requirements.txt` on every push and pull request to `main`. Staged at `analysis/ci/ci.yml` because the repository push PAT lacks GitHub's `workflow` scope (rejected pushing `.github/workflows/ci.yml`); copy to `.github/workflows/ci.yml` via the GitHub web UI or a token with `workflow` scope to activate. Raw Xena datasets are gitignored, so `test_real_dataset_integrity` skips cleanly with an explicit reason reported by `-rs` while all unit and checksum tests execute.

---

## [v1.0.1] — 2026-12-31 (Zenodo DOI `10.5281/zenodo.25855757`)

- Initial public release of Project MARNOX evidence register (`docs/core-evidence-register.md`), citation audit (`docs/citation-audit.md`), live routes (`docs/live-routes.md`), preserved dead ends (`docs/dead-ends.md`), safety constraints (`docs/safety-constraints.md`), clinical trial landscape (`docs/clinical-trials.md`), and modeling feasibility report (`docs/modeling-feasibility.md`).
- Harmonized UCSC Xena Toil TCGA + GTEx 32-gene computational pipeline (`analysis/`) across 27 tumor types (8,732 primary tumors), initial result tables (`analysis/results/`), SVG figures (`analysis/figures/`), and `docs/redox-window-analysis.md`.
- Added three reviewer sensitivity stress-tests (`analysis/sensitivity_immune.py`, `analysis/sensitivity_absolute.py`, `analysis/sensitivity_within_tcga.py`, `analysis/SENSITIVITY.md`) downgrading KIRC on both axes.
- Archived under ORCID `0009-0008-7561-9832` and Zenodo DOI `10.5281/zenodo.25855757`.
