"""Download UCSC Xena Toil harmonized TCGA + GTEx metadata and 32-gene expression matrix.

Records every source URL, dataset version, file size, and SHA-256 checksum to
data/MANIFEST.json and data/SHA256SUMS.txt for full reproducibility.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List

import pandas as pd
import xenaPython as xena

ANALYSIS_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = ANALYSIS_DIR / "data"

XENA_HUB = "https://toil.xenahubs.net"
XENA_DATASET = "TcgaTargetGtex_rsem_gene_tpm"

STATIC_FILES: Dict[str, str] = {
    "TcgaTargetGTEX_phenotype.txt.gz": f"{XENA_HUB}/download/TcgaTargetGTEX_phenotype.txt.gz",
    "TCGA_GTEX_category.txt": f"{XENA_HUB}/download/TCGA_GTEX_category.txt",
    "gencode.v23.annotation.gene.probemap": f"{XENA_HUB}/download/probeMap/gencode.v23.annotation.gene.probemap",
    "TcgaTargetGtex_rsem_gene_tpm.json": f"{XENA_HUB}/download/TcgaTargetGtex_rsem_gene_tpm.json",
}

GENE_SET: List[str] = [
    # Peroxide clearance & NADPH/SOD context (16)
    "CAT", "PRDX1", "PRDX2", "PRDX3", "PRDX4", "PRDX5", "PRDX6",
    "GPX1", "GPX2", "GPX3", "GPX4", "TXN", "TXNRD1", "SOD1", "SOD2", "G6PD",
    # Redox regulation (2)
    "NFE2L2", "KEAP1",
    # Ascorbate / glucose uptake (3)
    "SLC2A1", "SLC23A1", "SLC23A2",
    # Iron handling (5)
    "FTH1", "FTL", "TFRC", "STEAP3", "SLC40A1",
    # Immune arm: PSK receptor & cytotoxic effector context (6)
    "TLR2", "TLR4", "CD8A", "GZMB", "NKG7", "PRF1",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_url(url: str, dest: Path, force: bool = False) -> None:
    if dest.exists() and not force:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        ["curl", "-fSL", "--retry", "3", "-o", str(dest), url],
        check=True,
    )


def fetch_gene_matrix(probemap_path: Path, dest_gz: Path, force: bool = False) -> dict:
    """Query UCSC Xena Toil hub for the exact 32-gene RSEM TPM matrix (log2(tpm+0.001))."""
    if dest_gz.exists() and not force:
        with gzip.open(dest_gz, "rt") as f:
            header = f.readline().strip().split("\t")
        return {
            "hub": XENA_HUB,
            "dataset": XENA_DATASET,
            "n_samples": len(header) - 2,
            "n_genes": len(GENE_SET),
            "cached": True,
        }

    pm = pd.read_csv(probemap_path, sep="\t")
    matched = pm[pm["gene"].isin(GENE_SET)].copy()
    missing = sorted(set(GENE_SET) - set(matched["gene"]))
    if missing:
        raise ValueError(f"Missing genes in probemap: {missing}")
    if matched["gene"].duplicated().any():
        dups = matched[matched.duplicated("gene", keep=False)]
        raise ValueError(f"Duplicate gene mappings in probemap:\n{dups}")

    # Deterministic gene order matching GENE_SET
    order = {g: i for i, g in enumerate(GENE_SET)}
    matched["order"] = matched["gene"].map(order)
    matched = matched.sort_values("order").reset_index(drop=True)

    probe_ids = matched["id"].tolist()
    gene_symbols = matched["gene"].tolist()

    samples = xena.dataset_samples(XENA_HUB, XENA_DATASET, None)
    # Fetch in chunks of 8 probes to be polite to the hub
    rows = []
    chunk_size = 8
    for i in range(0, len(probe_ids), chunk_size):
        chunk_ids = probe_ids[i : i + chunk_size]
        chunk_vals = xena.dataset_fetch(XENA_HUB, XENA_DATASET, samples, chunk_ids)
        rows.extend(chunk_vals)

    df = pd.DataFrame(rows, columns=samples)
    df.insert(0, "gene", gene_symbols)
    df.insert(0, "ensembl_id", probe_ids)

    # Write deterministic gzip (mtime=0) so SHA-256 is reproducible across reruns
    csv_bytes = df.to_csv(sep="\t", index=False, float_format="%.6g").encode("utf-8")
    with dest_gz.open("wb") as raw_f:
        with gzip.GzipFile(filename=dest_gz.stem, mode="wb", fileobj=raw_f, mtime=0) as gz_f:
            gz_f.write(csv_bytes)

    return {
        "hub": XENA_HUB,
        "dataset": XENA_DATASET,
        "n_samples": len(samples),
        "n_genes": len(gene_symbols),
        "cached": False,
    }


def main(force: bool = False) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    manifest_files = []

    for fname, url in STATIC_FILES.items():
        dest = DATA_DIR / fname
        download_url(url, dest, force=force)
        manifest_files.append(
            {
                "file": fname,
                "url": url,
                "size_bytes": dest.stat().st_size,
                "sha256": sha256_file(dest),
            }
        )

    expr_file = DATA_DIR / "toil_32genes_rsem_tpm.tsv.gz"
    meta = fetch_gene_matrix(
        DATA_DIR / "gencode.v23.annotation.gene.probemap",
        expr_file,
        force=force,
    )
    manifest_files.append(
        {
            "file": expr_file.name,
            "url": f"{XENA_HUB}/data/ (dataset={XENA_DATASET}, 32 genes x {meta['n_samples']} samples)",
            "size_bytes": expr_file.stat().st_size,
            "sha256": sha256_file(expr_file),
            "query_metadata": meta,
        }
    )

    with (DATA_DIR / "TcgaTargetGtex_rsem_gene_tpm.json").open() as f:
        dataset_meta = json.load(f)

    manifest = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": "UCSC Xena Toil RNA-seq Recompute (TCGA TARGET GTEx)",
        "dataset_metadata": dataset_meta,
        "genes": GENE_SET,
        "files": manifest_files,
    }
    (DATA_DIR / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")

    checksum_lines = [f"{item['sha256']}  {item['file']}" for item in manifest_files]
    (DATA_DIR / "SHA256SUMS.txt").write_text("\n".join(checksum_lines) + "\n")

    print(f"Downloaded and checksummed {len(manifest_files)} files in {DATA_DIR}")
    for item in manifest_files:
        print(f"  {item['file']:42s} {item['size_bytes']:>10,d} B  {item['sha256'][:16]}...")


if __name__ == "__main__":
    main()
