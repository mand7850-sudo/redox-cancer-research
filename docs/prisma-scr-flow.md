# PRISMA-ScR Study-Selection Flow (v1.1 development version)

Date: December 31, 2026. This diagram accompanies `manuscript/manuscript.md` (Figure 1) and `docs/prisma-scr-checklist.md`.

Counts that were not recorded are marked unavailable rather than reconstructed. A deduplicated denominator across the prespecified and post hoc search sets is unavailable, and deduplication across search sets was incomplete.

```mermaid
flowchart TD
  A["Prespecified database searches, Dec 31, 2026<br/>PubMed A1-A4: 49 raw, 48 unique PMIDs<br/>Europe PMC EPMC1: 3,299 full-text mentions<br/>(top 100 + 22 title/abstract records screened)<br/>ClinicalTrials.gov CT1: 50 trials"]
  B["Supplementary search WS1 (web/Scholar)<br/>retrieved count: unavailable"]
  C["Duplicate records<br/>PubMed cross-query duplicate: 1 (PMID 41160494)<br/>Europe PMC records overlapping PubMed: 1 + 3<br/>Deduplication across all search sets: unavailable"]
  D["Prespecified screening<br/>44 unique PubMed records excluded at title/abstract<br/>Europe PMC screened records: 0 additional eligible"]
  E["Post hoc broader searches, Dec 31, 2026<br/>PubMed, Europe PMC, CiNii Research, J-STAGE API, web<br/>Deduplicated retrieved total: unavailable"]
  Fd["Post hoc duplicate<br/>2012 AUA abstract DOI 10.1016/j.juro.2012.02.368<br/>probable duplicate of Alexander 2013: not counted"]
  G["Unresolved records: 4<br/>3 Japanese 1996 meeting abstracts<br/>1 Chinese thesis listing"]
  H["Full-text assessments<br/>Prespecified: 3 full texts, 0 exclusions<br/>Post hoc: Duan 2017, Freilich 2014, Vetvicka 2012"]
  I["Abstract-only assessments: 3<br/>Satoh 1996; Sakagami 1997; Zhao 2017 Apoptosis"]
  J["Included primary studies: 8<br/>7 primary in vitro experimental reports<br/>1 primary in vivo mouse study"]
  K["Included secondary literature: 1<br/>Konno 2009 narrative review"]
  L["Separately reported supportive-care trials: 2<br/>NCT06601283, NCT06598033<br/>(not anticancer combination trials)"]
  A --> C --> D
  B --> D
  D --> H
  E --> Fd
  E --> G
  E --> H
  E --> I
  D --> I
  H --> J
  I --> J
  H --> K
  A --> L
```

Included publications: nine, comprising 8 primary studies (7 primary in vitro experimental reports and 1 primary in vivo mouse study) and 1 narrative review (Konno, 2009, PMID 20360893). The narrative review is secondary literature and is not an independent experiment or replication. Publication counts are not counts of independent experimental datasets; overlapping authorship (Satoh 1996 and Sakagami 1997, Showa University; the two Zhao 2017 papers and Duan 2017, Lanzhou; Konno 2009, Alexander 2013, and Freilich 2014, New York Medical College) means the number of independent experimental datasets is unknown.

Reporting in accordance with PRISMA-ScR is a reporting practice. It is not independent validation of review quality.

A rendered image of this diagram, if generated, is `docs/prisma-scr-flow.png`.
