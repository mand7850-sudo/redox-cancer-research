"""Download UCSC Xena Toil harmonized TCGA + GTEx metadata and 32-gene expression matrix.

Verifies every downloaded (and cached) file against the trusted SHA-256 checksums
committed in data/SHA256SUMS.txt before accepting or replacing any file. Fails loudly
on checksum mismatch without overwriting a valid cached file. Pass --force to perform
a deliberate data refresh and write updated checksums to data/SHA256SUMS.txt and
data/MANIFEST.json.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
import xenaPython as xena

ANALYSIS_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = ANALYSIS_DIR / "data"
CHECKSUMS_FILE = DATA_DIR / "SHA256SUMS.txt"

XENA_HUB = "https://toil.xenahubs.net"
XENA_DATASET = "TcgaTargetGtex_rsem_gene_tpm"

STATIC_FILES: Dict[str, str] = {
    "TcgaTargetGTEX_phenotype.txt.gz": f"{XENA_HUB}/download/TcgaTargetGTEX_phenotype.txt.gz",
    "TCGA_GTEX_category.txt": f"{XENA_HUB}/download/TCGA_GTEX_category.txt",
    "gencode.v23.annotation.gene.probemap": f"{XENA_HUB}/download/probeMap/gencode.v23.annotation.gene.probemap",
    "TcgaTargetGtex_rsem_gene_tpm.json": f"{XENA_HUB}/download/TcgaTargetGtex_rsem_gene_tpm.json",
}

# Every data file the analysis pipeline and its sensitivity scripts depend on.
# Normal (non --force) runs must find a trusted SHA-256 entry for each of these.
MYELOID_FILE = "toil_myeloid_markers_rsem_tpm.tsv.gz"
REQUIRED_DATA_FILES: List[str] = [
    *STATIC_FILES.keys(),
    "toil_32genes_rsem_tpm.tsv.gz",
    MYELOID_FILE,  # fetched by sensitivity_immune.py
]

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


class ChecksumMismatchError(RuntimeError):
    """Raised when a downloaded or cached file does not match its trusted SHA-256 digest."""

    def __init__(self, filename: str, expected: str, actual: str) -> None:
        self.filename = filename
        self.expected = expected
        self.actual = actual
        super().__init__(
            f"SHA-256 checksum mismatch for '{filename}': "
            f"expected {expected}, got {actual}. "
            f"Refusing to overwrite or accept unverified file. "
            f"Pass --force to perform a deliberate data refresh and record new checksums."
        )


class MissingChecksumEntryError(RuntimeError):
    """Raised when a required data file has no trusted SHA-256 entry in normal verification mode."""


def require_complete_checksum_coverage(
    trusted: Dict[str, str],
    required: Optional[List[str]] = None,
    checksum_file: Path = CHECKSUMS_FILE,
) -> None:
    """Fail if any required data file is missing from the trusted checksum manifest.

    Without this check, a required file absent from SHA256SUMS.txt would be accepted
    without verification, because its expected digest would be None.
    """
    required = REQUIRED_DATA_FILES if required is None else required
    missing = [f for f in required if f not in trusted]
    if missing:
        raise MissingChecksumEntryError(
            "Trusted checksum coverage is incomplete in "
            f"{checksum_file}: no SHA-256 entry for required data file(s): "
            + ", ".join(missing)
            + ". Refusing to continue in normal verification mode. "
            "Restore the committed manifest, or pass --force only for a deliberate data refresh."
        )


def verify_required_file(path: Path, trusted: Dict[str, str]) -> str:
    """Verify one required data file against the trusted manifest (normal mode)."""
    require_complete_checksum_coverage(trusted, required=[path.name])
    if not path.exists():
        raise FileNotFoundError(f"Expected data file missing: {path}")
    return verify_checksum(path, trusted[path.name], label=path.name)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_trusted_checksums(checksum_file: Path = CHECKSUMS_FILE) -> Dict[str, str]:
    """Parse standard sha256sum file ('<sha256>  <filename>') into {filename: sha256}."""
    trusted: Dict[str, str] = {}
    if not checksum_file.exists():
        return trusted
    for line_no, raw in enumerate(checksum_file.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            raise ValueError(f"Malformed checksum line {line_no} in {checksum_file}: {raw!r}")
        digest, fname = parts[0].lower(), parts[1].strip()
        trusted[fname] = digest
    return trusted


def verify_checksum(path: Path, expected_sha256: str, label: Optional[str] = None) -> str:
    """Verify path against expected_sha256; raise ChecksumMismatchError on mismatch."""
    actual = sha256_file(path)
    if actual.lower() != expected_sha256.lower():
        raise ChecksumMismatchError(label or path.name, expected_sha256.lower(), actual.lower())
    return actual


def _download_to_path(url: str, dest: Path) -> None:
    subprocess.run(
        ["curl", "-fSL", "--retry", "3", "-o", str(dest), url],
        check=True,
    )


def download_url(
    url: str,
    dest: Path,
    force: bool = False,
    expected_sha256: Optional[str] = None,
) -> str:
    """Download url to dest atomically, verifying against expected_sha256 before replacing.

    - If dest already exists and force is False, verify dest against expected_sha256 (if given)
      and return its digest without re-downloading.
    - When downloading, write to a temporary file in dest.parent first. If expected_sha256 is
      provided and force is False, verify the temporary file before replacing dest; on mismatch,
      remove the temporary file and raise ChecksumMismatchError without touching any existing dest.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and not force:
        if expected_sha256 is not None:
            return verify_checksum(dest, expected_sha256, label=dest.name)
        return sha256_file(dest)

    fd, tmp_name = tempfile.mkstemp(prefix=f".{dest.name}.", suffix=".tmp", dir=str(dest.parent))
    os.close(fd)
    tmp_path = Path(tmp_name)
    try:
        _download_to_path(url, tmp_path)
        if expected_sha256 is not None and not force:
            digest = verify_checksum(tmp_path, expected_sha256, label=dest.name)
        else:
            digest = sha256_file(tmp_path)
        os.replace(tmp_path, dest)
        return digest
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise


def fetch_gene_matrix(
    probemap_path: Path,
    dest_gz: Path,
    force: bool = False,
    expected_sha256: Optional[str] = None,
) -> dict:
    """Query UCSC Xena Toil hub for the exact 32-gene RSEM TPM matrix (log2(tpm+0.001)).

    Writes to a temporary file first and verifies against expected_sha256 (unless force=True)
    before atomically replacing dest_gz.
    """
    dest_gz.parent.mkdir(parents=True, exist_ok=True)
    if dest_gz.exists() and not force:
        if expected_sha256 is not None:
            verify_checksum(dest_gz, expected_sha256, label=dest_gz.name)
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

    # Write deterministic gzip (mtime=0) to a temp file so SHA-256 can be verified before replace
    csv_bytes = df.to_csv(sep="\t", index=False, float_format="%.6g").encode("utf-8")
    fd, tmp_name = tempfile.mkstemp(prefix=f".{dest_gz.name}.", suffix=".tmp", dir=str(dest_gz.parent))
    os.close(fd)
    tmp_path = Path(tmp_name)
    try:
        with tmp_path.open("wb") as raw_f:
            with gzip.GzipFile(filename=dest_gz.stem, mode="wb", fileobj=raw_f, mtime=0) as gz_f:
                gz_f.write(csv_bytes)
        if expected_sha256 is not None and not force:
            verify_checksum(tmp_path, expected_sha256, label=dest_gz.name)
        os.replace(tmp_path, dest_gz)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise

    return {
        "hub": XENA_HUB,
        "dataset": XENA_DATASET,
        "n_samples": len(samples),
        "n_genes": len(gene_symbols),
        "cached": False,
    }


def main(force: bool = False, data_dir: Path = DATA_DIR, verify_only: bool = False) -> None:
    data_dir.mkdir(parents=True, exist_ok=True)
    checksum_file = data_dir / "SHA256SUMS.txt"
    trusted = load_trusted_checksums(checksum_file)

    if not force:
        # Normal mode: the manifest must cover every required data file, or fail.
        if not checksum_file.exists():
            raise FileNotFoundError(f"No trusted checksums found at {checksum_file}")
        require_complete_checksum_coverage(trusted, checksum_file=checksum_file)

    if verify_only:
        for fname, expected in trusted.items():
            fpath = data_dir / fname
            if not fpath.exists():
                raise FileNotFoundError(f"Expected data file missing: {fpath}")
            verify_checksum(fpath, expected, label=fname)
            print(f"  OK  {fname:42s} {expected[:16]}...")
        print(f"Verified {len(trusted)} files against {checksum_file}")
        return

    manifest_files = []

    for fname, url in STATIC_FILES.items():
        dest = data_dir / fname
        expected = None if force else trusted.get(fname)
        digest = download_url(url, dest, force=force, expected_sha256=expected)
        manifest_files.append(
            {
                "file": fname,
                "url": url,
                "size_bytes": dest.stat().st_size,
                "sha256": digest,
            }
        )

    expr_file = data_dir / "toil_32genes_rsem_tpm.tsv.gz"
    expected_expr = None if force else trusted.get(expr_file.name)
    meta = fetch_gene_matrix(
        data_dir / "gencode.v23.annotation.gene.probemap",
        expr_file,
        force=force,
        expected_sha256=expected_expr,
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

    # Myeloid-marker matrix used by sensitivity_immune.py. It is fetched by that script,
    # not here; when present it is verified against the trusted manifest in normal mode.
    myeloid_file = data_dir / MYELOID_FILE
    if myeloid_file.exists():
        myeloid_digest = sha256_file(myeloid_file) if force else verify_required_file(myeloid_file, trusted)
        manifest_files.append(
            {
                "file": MYELOID_FILE,
                "url": f"{XENA_HUB}/data/ (dataset={XENA_DATASET}, myeloid/monocyte marker genes)",
                "size_bytes": myeloid_file.stat().st_size,
                "sha256": myeloid_digest,
            }
        )

    # Only rewrite SHA256SUMS.txt and MANIFEST.json on explicit --force refresh or initial creation
    if force or not checksum_file.exists():
        with (data_dir / "TcgaTargetGtex_rsem_gene_tpm.json").open() as f:
            dataset_meta = json.load(f)

        # Preserve provenance for a required file that is not present locally during a refresh.
        manifest_path = data_dir / "MANIFEST.json"
        if manifest_path.exists():
            try:
                previous = json.loads(manifest_path.read_text())
            except json.JSONDecodeError:
                previous = {}
            recorded_now = {item["file"] for item in manifest_files}
            for item in previous.get("files", []):
                if item.get("file") in REQUIRED_DATA_FILES and item.get("file") not in recorded_now:
                    manifest_files.append(item)

        manifest = {
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "source": "UCSC Xena Toil RNA-seq Recompute (TCGA TARGET GTEx)",
            "dataset_metadata": dataset_meta,
            "genes": GENE_SET,
            "files": manifest_files,
        }
        (data_dir / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")

        # Keep a trusted entry for a required file that is not present locally during a refresh,
        # so --force never silently drops it from the manifest.
        recorded = {item["file"] for item in manifest_files}
        checksum_lines = [f"{item['sha256']}  {item['file']}" for item in manifest_files]
        for fname in REQUIRED_DATA_FILES:
            if fname not in recorded and fname in trusted:
                checksum_lines.append(f"{trusted[fname]}  {fname}")
        checksum_file.write_text("\n".join(checksum_lines) + "\n")

    mode_label = "Refreshed and recorded checksums for" if force else "Verified"
    print(f"{mode_label} {len(manifest_files)} files in {data_dir}")
    for item in manifest_files:
        print(f"  {item['file']:42s} {item['size_bytes']:>10,d} B  {item['sha256'][:16]}...")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Download and verify UCSC Xena Toil data against committed SHA256SUMS.txt."
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Deliberately re-download all files and overwrite SHA256SUMS.txt and MANIFEST.json.",
    )
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="Verify existing local files against SHA256SUMS.txt without downloading.",
    )
    args = parser.parse_args()
    main(force=args.force, verify_only=args.verify_only)
