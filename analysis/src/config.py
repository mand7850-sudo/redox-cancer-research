"""Configuration, gene-set definitions, and TCGA-to-normal tissue mappings."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple

RANDOM_SEED: int = 42
MIN_NORMAL_SAMPLES: int = 10
N_BOOTSTRAP: int = 2000

# Gene modules and biochemical directions
# Direction in exploratory redox-expression index (v1.0.1 alias: redox window score; renamed 2026-12-31):
#   -1 => LOWER tumor expression vs. matched normal INCREASES the exploratory redox-expression index
#   +1 => HIGHER tumor expression vs. matched normal INCREASES the exploratory redox-expression index
#    0 => Reported in full differential expression table & heatmap, excluded from primary composite
#         (e.g., SOD1/SOD2 generate H2O2 rather than clearing it; FTH1/FTL are context-dependent;
#         NFE2L2/KEAP1 are regulatory/post-translational; SLC2A1/SLC23A1/SLC23A2 are uptake;
#         TLR2/TLR4/CD8A/GZMB/NKG7/PRF1 are the immune arm).

CLEARANCE_GENES: List[str] = [
    "CAT",
    "PRDX1", "PRDX2", "PRDX3", "PRDX4", "PRDX5", "PRDX6",
    "GPX1", "GPX2", "GPX3", "GPX4",
    "TXN", "TXNRD1",
    "G6PD",
]

SOD_CONTEXT_GENES: List[str] = ["SOD1", "SOD2"]
REGULATION_GENES: List[str] = ["NFE2L2", "KEAP1"]
UPTAKE_GENES: List[str] = ["SLC2A1", "SLC23A1", "SLC23A2"]

# Primary iron-availability triad (unambiguous transport/reduction direction)
IRON_PRIMARY_SIGNS: Dict[str, int] = {
    "TFRC": +1,     # Transferrin receptor 1: iron import
    "STEAP3": +1,   # Endosomal ferrireductase: Fe3+ -> Fe2+
    "SLC40A1": -1,  # Ferroportin: sole cellular iron exporter
}

# Sensitivity iron module adding ferritin storage subunits (sequesters Fe3+, protective against Fenton)
IRON_WITH_FERRITIN_SIGNS: Dict[str, int] = {
    **IRON_PRIMARY_SIGNS,
    "FTH1": -1,
    "FTL": -1,
}

IRON_ALL_GENES: List[str] = ["FTH1", "FTL", "TFRC", "STEAP3", "SLC40A1"]

IMMUNE_PRIMARY_GENE: str = "TLR2"
EFFECTOR_GENES: List[str] = ["CD8A", "GZMB", "NKG7", "PRF1"]
IMMUNE_ALL_GENES: List[str] = ["TLR2", "TLR4", "CD8A", "GZMB", "NKG7", "PRF1"]

ALL_GENES: List[str] = (
    CLEARANCE_GENES
    + SOD_CONTEXT_GENES
    + REGULATION_GENES
    + UPTAKE_GENES
    + IRON_ALL_GENES
    + IMMUNE_ALL_GENES
)

GENE_GROUPS: Dict[str, str] = {
    **{g: "Peroxide Clearance" for g in CLEARANCE_GENES},
    **{g: "Superoxide Dismutase" for g in SOD_CONTEXT_GENES},
    **{g: "Redox Regulation" for g in REGULATION_GENES},
    **{g: "Ascorbate/Glucose Uptake" for g in UPTAKE_GENES},
    **{g: "Iron Handling" for g in IRON_ALL_GENES},
    **{g: "Immune / PSK Arm" for g in IMMUNE_ALL_GENES},
}

# Clinical ascorbate benchmark cohorts (strongest clinical signals in the literature)
CLINICAL_BENCHMARK_CODES: Tuple[str, ...] = ("GBM", "LUAD", "LUSC", "PAAD")


@dataclass(frozen=True)
class TumorMapping:
    code: str
    tcga_disease: str
    gtex_site: str | None  # Matches _primary_site in GTEx Normal Tissue (None if no GTEx tissue)
    include_tcga_adjacent: bool = True
    notes: str = ""


# 27 TCGA primary tumor cohorts with >= 10 anatomically matched normal samples
TUMOR_NORMAL_MAP: List[TumorMapping] = [
    TumorMapping("LAML", "Acute Myeloid Leukemia", "Blood", include_tcga_adjacent=False,
                 notes="Primary peripheral blood leukemia vs. GTEx whole blood; cell-composition caveat."),
    TumorMapping("ACC", "Adrenocortical Cancer", "Adrenal Gland"),
    TumorMapping("BLCA", "Bladder Urothelial Carcinoma", "Bladder"),
    TumorMapping("LGG", "Brain Lower Grade Glioma", "Brain"),
    TumorMapping("GBM", "Glioblastoma Multiforme", "Brain"),
    TumorMapping("BRCA", "Breast Invasive Carcinoma", "Breast"),
    TumorMapping("CESC", "Cervical & Endocervical Cancer", "Cervix Uteri"),
    TumorMapping("COAD", "Colon Adenocarcinoma", "Colon"),
    TumorMapping("ESCA", "Esophageal Carcinoma", "Esophagus"),
    TumorMapping("HNSC", "Head & Neck Squamous Cell Carcinoma", None, include_tcga_adjacent=True,
                 notes="No GTEx oral/pharyngeal mucosa; uses TCGA Solid Tissue Normal (n=44)."),
    TumorMapping("KICH", "Kidney Chromophobe", "Kidney"),
    TumorMapping("KIRC", "Kidney Clear Cell Carcinoma", "Kidney"),
    TumorMapping("KIRP", "Kidney Papillary Cell Carcinoma", "Kidney"),
    TumorMapping("LIHC", "Liver Hepatocellular Carcinoma", "Liver"),
    TumorMapping("LUAD", "Lung Adenocarcinoma", "Lung"),
    TumorMapping("LUSC", "Lung Squamous Cell Carcinoma", "Lung"),
    TumorMapping("OV", "Ovarian Serous Cystadenocarcinoma", "Ovary",
                 notes="GTEx Ovary comparator; high-grade serous OV may arise from fallopian tube (GTEx n=5)."),
    TumorMapping("PAAD", "Pancreatic Adenocarcinoma", "Pancreas"),
    TumorMapping("PCPG", "Pheochromocytoma & Paraganglioma", "Adrenal Gland"),
    TumorMapping("PRAD", "Prostate Adenocarcinoma", "Prostate"),
    TumorMapping("READ", "Rectum Adenocarcinoma", "Colon",
                 notes="GTEx lacks a separate rectum category; paired with GTEx Colon + TCGA READ adjacent normal."),
    TumorMapping("SKCM", "Skin Cutaneous Melanoma", "Skin",
                 notes="Primary tumor samples only (n=102); metastatic melanoma samples excluded for consistency."),
    TumorMapping("STAD", "Stomach Adenocarcinoma", "Stomach"),
    TumorMapping("TGCT", "Testicular Germ Cell Tumor", "Testis"),
    TumorMapping("THCA", "Thyroid Carcinoma", "Thyroid"),
    TumorMapping("UCS", "Uterine Carcinosarcoma", "Uterus"),
    TumorMapping("UCEC", "Uterine Corpus Endometrioid Carcinoma", "Uterus"),
]

EXCLUDED_TUMORS: Dict[str, str] = {
    "CHOL": "Cholangiocarcinoma: no GTEx bile duct normal; only n=9 TCGA Solid Tissue Normal (< min threshold of 10).",
    "DLBC": "Diffuse Large B-Cell Lymphoma: no GTEx lymph node normal and 0 TCGA Solid Tissue Normal.",
    "MESO": "Mesothelioma: 0 matched normal samples in GTEx or TCGA.",
    "SARC": "Sarcoma: heterogeneous mesenchymal origins; no single matched GTEx tissue and only n=2 TCGA normal.",
    "THYM": "Thymoma: no GTEx thymus normal and only n=2 TCGA Solid Tissue Normal.",
    "UVM": "Uveal Melanoma: 0 matched normal samples in GTEx or TCGA.",
}
