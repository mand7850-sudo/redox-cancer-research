# Priority D: Realistic Independent Contribution Path (No Lab, No Budget, No Travel)

**Context:** Amanda Rae Baker brings nineteen years of nursing experience (including oncology patient care) and combat medic service, is completing a BS in Cybersecurity at Tiffin University, and operates independently without wet-lab access, a research budget, or travel capacity (not a physician; no active clinical licensure asserted).

---

## 1. Where an Independent Contributor With Nursing and Cybersecurity Training Actually Has an Edge
Most independent science enthusiasts fail by trying to invent a new treatment or train an unvalidated ML model on bad data. By contrast, **cybersecurity training translates directly into high-value computational meta-science**:
- **Data provenance & integrity auditing** (verifying hashes, release versions, license compliance, cell-line contamination like SMMC-7721/HeLa, and preventing data leakage — which Project MARNOX's `audit.py` already begins doing).
- **Reproducible pipelines & open-source tooling** (clean Python/R scripts, pinned versions, automated tests, transparent negative-result logging).
- **Systematic evidence mapping & gap analysis** (turning scattered literature into machine-readable, verified tables with zero hallucinated citations).

---

## 2. Four Concrete, Zero-Budget Contribution Routes

### Route 1: Publish a Reproducible Redox/Iron Multi-Omic Characterization & Gap Report (Best Near-Term Target)
- **What it is:** A completely open, code-backed descriptive analysis of public datasets (**DepMap/CCLE** expression + CRISPR, **TCGA/GTEx** tumor-vs-normal expression via UCSC Xena, and **Human Protein Atlas** protein scores) profiling the core peroxide/iron gene panel (`CAT`, `PRDX1–6`, `GPX1–4`, `TXN`, `TXNRD1`, `SOD1/2`, `G6PD`, `NFE2L2`/`KEAP1`, `TFRC`, `FTH1`, `FTL`, `SLC40A1`, `SLC2A1`) across cancer lineages and subtypes (e.g., PDAC, GBM, NSCLC, *KRAS*-mutant vs WT CRC).
- **What it takes to be scientifically credible:**
  1. **Zero fake labels / zero predictive claims:** Explicitly frame it as *mechanistic feature characterization and dataset gap assessment*, not a clinical or drug-response predictor.
  2. **Batch & normalization rigor:** Use harmonized TCGA+GTEx (Toil/Xena) for tumor-vs-normal comparisons rather than naively comparing raw counts across cohorts; report effect sizes, distributions, and intratumoral variance (IQR/CV), not just means.
  3. **Protein-level cross-check:** Pair mRNA with Human Protein Atlas IHC/proteomics because mRNA does not always equal enzyme activity (especially for catalase and ferritin).
  4. **Full reproducibility package:** Public GitHub repository + archived **Zenodo** DOI (free, permanent, citable) with pinned dataset release IDs, SHA-256 checksums, Jupyter/Python scripts, and unit tests.

### Route 2: Open-Data Curation & Citation-Verified Evidence Register
- Publish the verified, machine-readable CSV/JSON register of pharmacological ascorbate clinical trials + preclinical redox panels (with exact PMIDs, DOIs, NCT IDs, assay conditions, and negative trials) on **OSF (Open Science Framework)** or **Zenodo** under CC BY 4.0.
- Even a rigorously verified "Living Gap Map" documenting *why* public pharmacogenomics screens (GDSC, CTRP, PRISM, NCI-60 DTP) miss millimolar pro-oxidant drugs is genuinely useful to computational oncology teams.

### Route 3: Preprint & Open-Peer-Review Venues (Free / No Institutional Affiliation Required)
- **OSF Preprints / Zenodo:** Free, immediate DOI, accepts independent researchers with no institutional email required.
- **bioRxiv / medRxiv:** Accepts computational biology / meta-research preprints (requires passing basic scientific screening; *no* clinical advice or unvalidated medical claims; strictly framed as bioinformatics/data-gap analysis).
- **Journal of Open Source Software (JOSS) / F1000Research / GigaByte:** Low-cost or fee-waiver options if she turns the data-auditing/leakage-screening tool or curated redox dataset into a polished, peer-reviewed software/data note (always check APC waiver policies first — zero out-of-pocket spending).

### Route 4: Targeted, High-Signal Academic Collaboration (Remote, Zero Travel)
- Do **not** cold-email labs pitching an unproven mushroom + peroxide cure.
- **Do** reach out *after* completing Route 1 (a clean GitHub/Zenodo repo + 1-page summary) to active academic groups working on exactly this problem — for example, the **University of Iowa Free Radical and Radiation Biology Program** (Cullen, Buatti, Allen, Petronek, Schoenfeld, Spitz — the group behind the PDAC, GBM, NSCLC, and T2* MRI trials) or **NIH/NIDDK** (Levine group) or redox-oncology bioinformatics groups.
- **The credible ask:** *"I'm an independent computational researcher finishing a BS in cybersecurity; I built a reproducible DepMap/TCGA/HPA audit of catalase, NRF2/KEAP1, and iron-handling heterogeneity across PDAC/GBM/NSCLC and documented the missing millimolar ascorbate benchmark gap. Would any of your postdocs or grad students be interested in reviewing the gene panel or co-authoring an open benchmark if your lab has existing cell-line sensitivity tables?"* That is respectful, concrete, costs $0, and brings real value to a wet lab that lacks dedicated data-hygiene/engineering bandwidth.
