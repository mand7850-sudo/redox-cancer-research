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

### Software & Data-Integrity Hardening

5. **Trusted SHA-256 checksum verification on data download and cache (`analysis/src/download_data.py`)**
   - *Technical justification:* Previously `download_data.py` generated `SHA256SUMS.txt` but never verified freshly downloaded or cached files against committed trusted hashes before overwriting. Downloads now write to a temporary file first, verify SHA-256 against `analysis/data/SHA256SUMS.txt`, fail loudly with `ChecksumMismatchError` (naming the file and both hashes) on mismatch without touching any valid cached file, and replace atomically only after verification passes. Added `--force` for explicit data refreshes and `--verify-only` for offline checks, plus unit tests covering passing, failing/cache-preserving, and `--force` paths.

6. **Standalone dual licensing (`LICENSE` and `LICENSE-DOCS`)**
   - *Technical justification:* Separated software licensing (MIT in `LICENSE`, copyright Amanda Rae Baker, 2027) from documentation, manuscript, protocol, figures, and result tables (CC BY 4.0 in `LICENSE-DOCS`), with consistent notes in `README.md`, `CITATION.cff`, and `.zenodo.json`.

7. **Continuous Integration Workflow Staged (`analysis/ci/ci.yml`)**
   - *Technical justification:* Authored a GitHub Actions workflow to run `pytest -v -rs` on pinned Python 3.13 and pinned `analysis/requirements.txt` on every push and pull request to `main`. Staged at `analysis/ci/ci.yml` because the repository push PAT lacks GitHub's `workflow` scope (rejected pushing `.github/workflows/ci.yml`); copy to `.github/workflows/ci.yml` via the GitHub web UI or a token with `workflow` scope to activate. Raw Xena datasets are gitignored, so `test_real_dataset_integrity` skips cleanly with an explicit reason reported by `-rs` while all unit and checksum tests execute.

---

## [v1.0.1] — 2026-12-31 (Zenodo DOI `10.5281/zenodo.25855757`)

- Initial public release of Project MARNOX evidence register (`docs/core-evidence-register.md`), citation audit (`docs/citation-audit.md`), live routes (`docs/live-routes.md`), preserved dead ends (`docs/dead-ends.md`), safety constraints (`docs/safety-constraints.md`), clinical trial landscape (`docs/clinical-trials.md`), and modeling feasibility report (`docs/modeling-feasibility.md`).
- Harmonized UCSC Xena Toil TCGA + GTEx 32-gene computational pipeline (`analysis/`) across 27 tumor types (8,732 primary tumors), initial result tables (`analysis/results/`), SVG figures (`analysis/figures/`), and `docs/redox-window-analysis.md`.
- Added three reviewer sensitivity stress-tests (`analysis/sensitivity_immune.py`, `analysis/sensitivity_absolute.py`, `analysis/sensitivity_within_tcga.py`, `analysis/SENSITIVITY.md`) downgrading KIRC on both axes.
- Archived under ORCID `0009-0008-7561-9832` and Zenodo DOI `10.5281/zenodo.25855757`.
