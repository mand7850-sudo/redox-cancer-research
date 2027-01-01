#!/usr/bin/env python3
"""Sensitivity Analysis 1: Immune / Myeloid Infiltration Confound on Bulk Tumor TLR2.

Tests the peer-reviewer objection that TLR2 expression in bulk tumor RNA-seq is
driven primarily by infiltrating myeloid/macrophage cells rather than by malignant
cells themselves.

Method:
  - Fetches established myeloid/macrophage and monocyte markers from the exact
    same UCSC Xena Toil dataset (TcgaTargetGtex_rsem_gene_tpm, log2(TPM+0.001))
    and caches them locally at data/toil_myeloid_markers_rsem_tpm.tsv.gz.
  - Core macrophage/myeloid markers (required): CD68, CSF1R, ITGAM (CD11b), AIF1 (IBA1).
  - Additional monocyte/myeloid markers: CD14, FCGR3A (CD16), LYZ, CD163, MRC1,
    MS4A6A, S100A8, S100A9, PTPRC (CD45 pan-leukocyte).
  - Constructs two composite bulk-RNA proxies (explicitly noted as marker-correlation
    proxies, not full single-cell deconvolution):
      1. core_myeloid_sig: mean log2(TPM+0.001) of [CD68, CSF1R, ITGAM, AIF1]
      2. monocyte_sig:     mean log2(TPM+0.001) of [CD14, FCGR3A, LYZ, S100A8, S100A9, CSF1R]
  - Within each of the 27 TCGA primary tumor cohorts, computes Spearman rank
    correlations (rho, p-value, BH-FDR) between TLR2 and each marker / signature,
    plus OLS R^2 of TLR2 explained by core_myeloid_sig.
  - Also evaluates pan-cancer cohort-level correlation (median TLR2 vs median
    myeloid signature across all 27 cohorts) and myeloid-residualized TLR2
    cohort rankings (regressing out core_myeloid_sig across all 8,732 tumors).

Does not modify any existing pipeline files. Fixed seed = 42.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path
from typing import Dict, List

import numpy as np
import pandas as pd
from scipy import stats
import xenaPython as xena

from src.config import RANDOM_SEED
from src.data_loader import build_cohorts, load_expression_matrix, load_phenotype
from src.scoring import benjamini_hochberg, compute_sample_scores, summarize_cohorts

ANALYSIS_DIR = Path(__file__).resolve().parent
DATA_DIR = ANALYSIS_DIR / "data"
RESULTS_DIR = ANALYSIS_DIR / "results"

XENA_HUB = "https://toil.xenahubs.net"
XENA_DATASET = "TcgaTargetGtex_rsem_gene_tpm"

CORE_MYELOID_GENES: List[str] = ["CD68", "CSF1R", "ITGAM", "AIF1"]
MONOCYTE_GENES: List[str] = ["CD14", "FCGR3A", "LYZ", "S100A8", "S100A9", "CSF1R"]
EXTRA_IMMUNE_GENES: List[str] = ["CD163", "MRC1", "MS4A6A", "PTPRC"]
ALL_MYELOID_GENES: List[str] = list(
    dict.fromkeys(CORE_MYELOID_GENES + MONOCYTE_GENES + EXTRA_IMMUNE_GENES)
)

MYELOID_CACHE = DATA_DIR / "toil_myeloid_markers_rsem_tpm.tsv.gz"
FOCUS_COHORTS = ("KIRC", "HNSC", "CESC", "LUSC")


def fetch_or_load_myeloid_matrix() -> pd.DataFrame:
    """Load cached myeloid marker matrix or fetch from UCSC Xena Toil hub."""
    from src.download_data import load_trusted_checksums, verify_required_file

    trusted = load_trusted_checksums(DATA_DIR / "SHA256SUMS.txt")
    if MYELOID_CACHE.exists():
        # Cached file: verify against the trusted manifest before use.
        verify_required_file(MYELOID_CACHE, trusted)
    else:
        pm = pd.read_csv(DATA_DIR / "gencode.v23.annotation.gene.probemap", sep="\t")
        matched = pm[pm["gene"].isin(ALL_MYELOID_GENES)].copy()
        missing = sorted(set(ALL_MYELOID_GENES) - set(matched["gene"]))
        if missing:
            raise ValueError(f"Missing myeloid genes in probemap: {missing}")
        if matched["gene"].duplicated().any():
            dups = matched[matched.duplicated("gene", keep=False)]
            raise ValueError(f"Duplicate gene mappings in probemap:\n{dups}")

        order = {g: i for i, g in enumerate(ALL_MYELOID_GENES)}
        matched["order"] = matched["gene"].map(order)
        matched = matched.sort_values("order").reset_index(drop=True)

        probe_ids = matched["id"].tolist()
        gene_symbols = matched["gene"].tolist()

        samples = xena.dataset_samples(XENA_HUB, XENA_DATASET, None)
        rows = []
        chunk_size = 8
        for i in range(0, len(probe_ids), chunk_size):
            chunk_ids = probe_ids[i : i + chunk_size]
            rows.extend(xena.dataset_fetch(XENA_HUB, XENA_DATASET, samples, chunk_ids))

        df = pd.DataFrame(rows, columns=samples)
        df.insert(0, "gene", gene_symbols)
        df.insert(0, "ensembl_id", probe_ids)

        import os
        import tempfile

        # Write to a temporary file and verify against the trusted manifest before accepting it.
        fd, tmp_name = tempfile.mkstemp(prefix=f".{MYELOID_CACHE.name}.", suffix=".tmp", dir=str(DATA_DIR))
        os.close(fd)
        tmp_path = Path(tmp_name)
        try:
            with tmp_path.open("wb") as raw_fh:
                with gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, mtime=0) as gz_fh:
                    gz_fh.write(df.to_csv(sep="\t", index=False).encode("utf-8"))
            from src.download_data import require_complete_checksum_coverage, verify_checksum
            require_complete_checksum_coverage(trusted, required=[MYELOID_CACHE.name])
            verify_checksum(tmp_path, trusted[MYELOID_CACHE.name], label=MYELOID_CACHE.name)
            os.replace(tmp_path, MYELOID_CACHE)
        except Exception:
            if tmp_path.exists():
                tmp_path.unlink()
            raise

    raw = pd.read_csv(MYELOID_CACHE, sep="\t")
    mat = raw.drop(columns=["ensembl_id"], errors="ignore").set_index("gene").T
    mat = mat[ALL_MYELOID_GENES].apply(pd.to_numeric, errors="coerce")
    mat.index.name = "sample"
    return mat


def main() -> None:
    np.random.seed(RANDOM_SEED)

    expr32 = load_expression_matrix(DATA_DIR / "toil_32genes_rsem_tpm.tsv.gz")
    pheno = load_phenotype(
        DATA_DIR / "TcgaTargetGTEX_phenotype.txt.gz",
        DATA_DIR / "TCGA_GTEX_category.txt",
    )
    myeloid = fetch_or_load_myeloid_matrix()

    cohorts = build_cohorts(expr32, pheno, normal_mode="pooled")
    sample_scores = compute_sample_scores(cohorts)
    baseline_summary = summarize_cohorts(cohorts, sample_scores, seed=RANDOM_SEED)
    rank_lookup = baseline_summary.set_index("tumor_code")[["rank_redox", "rank_tlr2", "tlr2_median"]]

    # Assemble sample-level table for all 8,732 primary tumor samples
    sample_frames = []
    for code, c in cohorts.items():
        t_idx = c.tumor_expr.index
        m_sub = myeloid.loc[t_idx].copy()
        m_sub["TLR2"] = c.tumor_expr["TLR2"].to_numpy()
        m_sub["tumor_code"] = code
        m_sub["core_myeloid_sig"] = m_sub[CORE_MYELOID_GENES].mean(axis=1)
        m_sub["monocyte_sig"] = m_sub[MONOCYTE_GENES].mean(axis=1)
        sample_frames.append(m_sub)

    all_t = pd.concat(sample_frames, axis=0)

    # Pan-cancer OLS regression of TLR2 on core_myeloid_sig to compute myeloid-residualized TLR2
    slope, intercept, r_val, p_val, _ = stats.linregress(
        all_t["core_myeloid_sig"].to_numpy(), all_t["TLR2"].to_numpy()
    )
    all_t["tlr2_resid_myeloid"] = all_t["TLR2"] - (intercept + slope * all_t["core_myeloid_sig"])

    # Per-cohort Spearman correlations
    markers_to_test = [
        "CD68", "CSF1R", "ITGAM", "AIF1",
        "CD14", "FCGR3A", "LYZ", "CD163", "MRC1", "PTPRC",
        "core_myeloid_sig", "monocyte_sig",
    ]
    rows = []
    for code in sorted(cohorts.keys()):
        sub = all_t[all_t["tumor_code"] == code]
        tlr2_vals = sub["TLR2"].to_numpy()
        row: Dict[str, object] = {
            "tumor_code": code,
            "n_tumor": len(sub),
            "baseline_rank_redox": int(rank_lookup.loc[code, "rank_redox"]),
            "baseline_rank_tlr2": int(rank_lookup.loc[code, "rank_tlr2"]),
            "tlr2_median": float(np.median(tlr2_vals)),
            "core_myeloid_median": float(sub["core_myeloid_sig"].median()),
            "monocyte_sig_median": float(sub["monocyte_sig"].median()),
            "tlr2_resid_median": float(sub["tlr2_resid_myeloid"].median()),
        }
        # Within-cohort OLS R^2 of TLR2 ~ core_myeloid_sig
        r_lin = stats.pearsonr(sub["core_myeloid_sig"].to_numpy(), tlr2_vals)
        row["r2_core_myeloid"] = float(r_lin.statistic ** 2)

        for mk in markers_to_test:
            sp = stats.spearmanr(tlr2_vals, sub[mk].to_numpy())
            row[f"rho_{mk}"] = float(sp.statistic)
            row[f"p_{mk}"] = float(sp.pvalue)
        rows.append(row)

    res = pd.DataFrame(rows)
    for mk in markers_to_test:
        res[f"fdr_{mk}"] = benjamini_hochberg(res[f"p_{mk}"].to_numpy())

    res["rank_tlr2_myeloid_adjusted"] = (
        res["tlr2_resid_median"].rank(ascending=False, method="min").astype(int)
    )
    res["rank_core_myeloid"] = (
        res["core_myeloid_median"].rank(ascending=False, method="min").astype(int)
    )
    res = res.sort_values("baseline_rank_tlr2").reset_index(drop=True)

    out_csv = RESULTS_DIR / "sensitivity_immune_confound.csv"
    res.to_csv(out_csv, index=False)

    # Pan-cancer cohort-level correlation (27 cohorts)
    cohort_sp_core = stats.spearmanr(res["tlr2_median"], res["core_myeloid_median"])
    cohort_sp_mono = stats.spearmanr(res["tlr2_median"], res["monocyte_sig_median"])
    pancancer_sp_core = stats.spearmanr(all_t["TLR2"], all_t["core_myeloid_sig"])
    pancancer_sp_mono = stats.spearmanr(all_t["TLR2"], all_t["monocyte_sig"])

    summary_json = {
        "random_seed": RANDOM_SEED,
        "note": "Marker-correlation proxy on bulk RNA-seq (not single-cell deconvolution).",
        "n_samples_total": int(len(all_t)),
        "pancancer_sample_level": {
            "tlr2_vs_core_myeloid_spearman_rho": float(pancancer_sp_core.statistic),
            "tlr2_vs_core_myeloid_pvalue": float(pancancer_sp_core.pvalue),
            "tlr2_vs_core_myeloid_ols_r2": float(r_val ** 2),
            "tlr2_vs_monocyte_spearman_rho": float(pancancer_sp_mono.statistic),
            "tlr2_vs_monocyte_pvalue": float(pancancer_sp_mono.pvalue),
        },
        "cohort_median_level_n27": {
            "tlr2_vs_core_myeloid_spearman_rho": float(cohort_sp_core.statistic),
            "tlr2_vs_core_myeloid_pvalue": float(cohort_sp_core.pvalue),
            "tlr2_vs_monocyte_spearman_rho": float(cohort_sp_mono.statistic),
            "tlr2_vs_monocyte_pvalue": float(cohort_sp_mono.pvalue),
        },
        "within_cohort_median_rho": {
            mk: float(res[f"rho_{mk}"].median()) for mk in markers_to_test
        },
        "within_cohort_min_rho_core_myeloid": float(res["rho_core_myeloid_sig"].min()),
        "within_cohort_max_rho_core_myeloid": float(res["rho_core_myeloid_sig"].max()),
        "cohorts_with_rho_core_myeloid_ge_0_70": int((res["rho_core_myeloid_sig"] >= 0.70).sum()),
    }
    (RESULTS_DIR / "sensitivity_immune_summary.json").write_text(
        json.dumps(summary_json, indent=2) + "\n"
    )

    print("=== IMMUNE INFILTRATION CONFOUND SUMMARY ===")
    print(f"Pan-cancer sample-level (n={len(all_t)}): TLR2 vs core myeloid rho={pancancer_sp_core.statistic:.3f}, R^2={r_val**2:.3f}; vs monocyte rho={pancancer_sp_mono.statistic:.3f}")
    print(f"Cohort-median level (n=27): TLR2 vs core myeloid rho={cohort_sp_core.statistic:.3f} (p={cohort_sp_core.pvalue:.2e}); vs monocyte rho={cohort_sp_mono.statistic:.3f}")
    print(f"Within-cohort median rho across 27 cohorts: CD68={res['rho_CD68'].median():.3f}, CSF1R={res['rho_CSF1R'].median():.3f}, ITGAM={res['rho_ITGAM'].median():.3f}, AIF1={res['rho_AIF1'].median():.3f}, core_myeloid={res['rho_core_myeloid_sig'].median():.3f}, monocyte={res['rho_monocyte_sig'].median():.3f}")
    print(f"Cohorts with within-cohort rho(TLR2, core_myeloid) >= 0.70: {(res['rho_core_myeloid_sig'] >= 0.70).sum()} / 27")
    print("\n--- Focus cohorts (KIRC, HNSC, CESC, LUSC) ---")
    cols = [
        "tumor_code", "n_tumor", "baseline_rank_tlr2", "rank_core_myeloid", "rank_tlr2_myeloid_adjusted",
        "rho_CD68", "rho_CSF1R", "rho_ITGAM", "rho_AIF1", "rho_core_myeloid_sig", "rho_monocyte_sig", "r2_core_myeloid"
    ]
    print(res[res["tumor_code"].isin(FOCUS_COHORTS)][cols].to_string(index=False, float_format=lambda x: f"{x:.3f}"))
    print("\n--- All 27 cohorts (sorted by baseline TLR2 rank) ---")
    print(res[cols].to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
