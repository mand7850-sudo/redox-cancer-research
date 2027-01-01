"""Pytest suite for Project MARNOX data loading and scoring functions."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.config import ALL_GENES, CLEARANCE_GENES, IRON_PRIMARY_SIGNS, RANDOM_SEED, TumorMapping
from src.data_loader import CohortData, build_cohorts, load_expression_matrix, load_phenotype
from src.scoring import (
    benjamini_hochberg,
    bootstrap_median_ci,
    cliffs_delta_from_mwu,
    compute_differential_expression,
    compute_sample_scores,
    hedges_g,
    summarize_cohorts,
)

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def _make_synthetic_cohort(
    code: str,
    n_t: int,
    n_n: int,
    clear_shift: float,
    tfrc_shift: float,
    slc40a1_shift: float,
    tlr2_level: float,
) -> CohortData:
    rng = np.random.default_rng(123)
    normal = pd.DataFrame(
        rng.normal(loc=5.0, scale=0.2, size=(n_n, len(ALL_GENES))),
        index=[f"{code}_N{i}" for i in range(n_n)],
        columns=ALL_GENES,
    )
    tumor = pd.DataFrame(
        rng.normal(loc=5.0, scale=0.2, size=(n_t, len(ALL_GENES))),
        index=[f"{code}_T{i}" for i in range(n_t)],
        columns=ALL_GENES,
    )
    for g in CLEARANCE_GENES:
        tumor[g] = tumor[g] + clear_shift
    tumor["TFRC"] = tumor["TFRC"] + tfrc_shift
    tumor["STEAP3"] = tumor["STEAP3"] + tfrc_shift
    tumor["SLC40A1"] = tumor["SLC40A1"] + slc40a1_shift
    tumor["TLR2"] = tlr2_level

    return CohortData(
        mapping=TumorMapping(code=code, tcga_disease=f"Disease {code}", gtex_site="Site"),
        tumor_expr=tumor,
        normal_expr=normal,
        n_normal_gtex=n_n,
        n_normal_tcga=0,
    )


def test_benjamini_hochberg_monotonic_and_bounded():
    pvals = np.array([0.001, 0.01, 0.04, 0.5, 0.9])
    qvals = benjamini_hochberg(pvals)
    assert np.all((qvals >= 0.0) & (qvals <= 1.0))
    assert np.all(qvals >= pvals - 1e-12)
    assert np.all(np.diff(qvals) >= -1e-12)


def test_hedges_g_and_cliffs_delta_direction():
    high = np.array([10.0, 11.0, 12.0, 10.5, 11.5])
    low = np.array([1.0, 2.0, 1.5, 2.5, 1.2])
    assert hedges_g(high, low) > 5.0
    assert hedges_g(low, high) < -5.0
    # Complete separation: U = nx * ny => Cliff's delta = +1.0
    assert cliffs_delta_from_mwu(25.0, 5, 5) == pytest.approx(1.0)
    assert cliffs_delta_from_mwu(0.0, 5, 5) == pytest.approx(-1.0)


def test_bootstrap_median_ci_deterministic():
    vals = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0])
    ci1 = bootstrap_median_ci(vals, np.random.default_rng(RANDOM_SEED), n_boot=500)
    ci2 = bootstrap_median_ci(vals, np.random.default_rng(RANDOM_SEED), n_boot=500)
    assert ci1 == ci2
    assert ci1[0] <= 4.0 <= ci1[1]


def test_scoring_directionality_and_ranking():
    # WIDE has lower clearance (-2), higher TFRC/STEAP3 (+2), lower SLC40A1 (-2), high TLR2 (4.0)
    # NARROW has higher clearance (+2), lower TFRC/STEAP3 (-2), higher SLC40A1 (+2), low TLR2 (0.5)
    cohorts = {
        "WIDE": _make_synthetic_cohort("WIDE", 30, 20, -2.0, +2.0, -2.0, 4.0),
        "NARROW": _make_synthetic_cohort("NARROW", 30, 20, +2.0, -2.0, +2.0, 0.5),
    }
    samples = compute_sample_scores(cohorts)
    summary = summarize_cohorts(cohorts, samples, seed=RANDOM_SEED)

    wide_row = summary[summary["tumor_code"] == "WIDE"].iloc[0]
    narrow_row = summary[summary["tumor_code"] == "NARROW"].iloc[0]

    assert wide_row["clearance_deficit_median"] > 1.5
    assert narrow_row["clearance_deficit_median"] < -1.5
    assert wide_row["iron_shift_median"] > 1.5
    assert narrow_row["iron_shift_median"] < -1.5
    assert wide_row["rank_redox_index"] == 1
    assert narrow_row["rank_redox_index"] == 2
    assert wide_row["rank_redox"] == 1
    assert narrow_row["rank_redox"] == 2
    assert wide_row["rank_tlr2"] == 1
    assert bool(wide_row["is_pareto_optimal"]) is True
    assert bool(narrow_row["is_pareto_optimal"]) is False

    de = compute_differential_expression(cohorts)
    cat_wide = de[(de["tumor_code"] == "WIDE") & (de["gene"] == "CAT")].iloc[0]
    assert cat_wide["delta_median"] < -1.5
    assert cat_wide["fdr_bh"] < 1e-4


def test_data_loader_validation_errors(tmp_path: Path):
    bad_expr = tmp_path / "bad_expr.tsv"
    bad_expr.write_text("gene\tS1\nCAT\t1.0\n")
    with pytest.raises(ValueError, match="missing required genes"):
        load_expression_matrix(bad_expr)

    bad_pheno = tmp_path / "bad_pheno.tsv"
    bad_pheno.write_text("sample\t_study\nS1\tTCGA\n")
    with pytest.raises(ValueError, match="missing columns"):
        load_phenotype(bad_pheno)


@pytest.mark.skipif(
    not (DATA_DIR / "toil_32genes_rsem_tpm.tsv.gz").exists(),
    reason="Downloaded Xena dataset not present",
)
def test_real_dataset_integrity():
    expr = load_expression_matrix(DATA_DIR / "toil_32genes_rsem_tpm.tsv.gz")
    pheno = load_phenotype(
        DATA_DIR / "TcgaTargetGTEX_phenotype.txt.gz",
        DATA_DIR / "TCGA_GTEX_category.txt",
    )
    assert list(expr.columns) == ALL_GENES
    assert not expr.isna().any().any()

    cohorts = build_cohorts(expr, pheno, normal_mode="pooled")
    assert len(cohorts) == 27
    samples = compute_sample_scores(cohorts)
    summary = summarize_cohorts(cohorts, samples, seed=RANDOM_SEED)
    assert not summary["redox_expression_index_median"].isna().any()
    assert not summary["redox_median"].isna().any()
    assert not summary["tlr2_median"].isna().any()


def test_redox_expression_index_primary_and_v1_0_1_aliases():
    """Verify v1.1 primary column names and preserved v1.0.1 aliases are identical."""
    rng = np.random.default_rng(7)
    n_t, n_n = 15, 15
    norm_a = pd.DataFrame(rng.normal(5.0, 0.2, size=(n_n, len(ALL_GENES))), columns=ALL_GENES)
    tum_a = pd.DataFrame(rng.normal(5.0, 0.2, size=(n_t, len(ALL_GENES))), columns=ALL_GENES)
    tum_a["CAT"] -= 2.0
    tum_a["TFRC"] += 1.5
    norm_b = pd.DataFrame(rng.normal(5.0, 0.2, size=(n_n, len(ALL_GENES))), columns=ALL_GENES)
    tum_b = pd.DataFrame(rng.normal(5.0, 0.2, size=(n_t, len(ALL_GENES))), columns=ALL_GENES)
    tum_b["CAT"] += 1.0
    cohorts = {
        "COHORT_A": CohortData(
            mapping=TumorMapping("COHORT_A", "Cohort A", "TissueA"),
            tumor_expr=tum_a, normal_expr=norm_a, n_normal_gtex=n_n, n_normal_tcga=0,
        ),
        "COHORT_B": CohortData(
            mapping=TumorMapping("COHORT_B", "Cohort B", "TissueB"),
            tumor_expr=tum_b, normal_expr=norm_b, n_normal_gtex=n_n, n_normal_tcga=0,
        ),
    }
    samples = compute_sample_scores(cohorts)
    summary = summarize_cohorts(cohorts, samples, seed=RANDOM_SEED)

    assert "redox_expression_index" in samples.columns
    assert "redox_window_score" in samples.columns
    assert np.allclose(samples["redox_expression_index"], samples["redox_window_score"])

    assert "redox_expression_index_median" in summary.columns
    assert "rank_redox_index" in summary.columns
    assert np.allclose(summary["redox_expression_index_median"], summary["redox_median"])
    assert (summary["rank_redox_index"] == summary["rank_redox"]).all()


def test_download_checksum_verification_passes(tmp_path: Path, monkeypatch):
    """Fresh download matching trusted SHA-256 replaces target cleanly."""
    from src import download_data

    payload = b"trusted-xena-payload-v1\n"
    expected = hashlib.sha256(payload).hexdigest()
    dest = tmp_path / "sample.txt"

    def fake_download(url: str, target: Path) -> None:
        target.write_bytes(payload)

    monkeypatch.setattr(download_data, "_download_to_path", fake_download)
    digest = download_data.download_url("https://example.invalid/sample.txt", dest, expected_sha256=expected)
    assert digest == expected
    assert dest.read_bytes() == payload
    # No leftover temporary files
    assert list(tmp_path.glob("*.tmp")) == []


def test_download_checksum_mismatch_fails_loudly_and_preserves_cache(tmp_path: Path, monkeypatch):
    """Checksum mismatch raises ChecksumMismatchError naming file and both hashes, leaving good cache untouched."""
    from src import download_data

    good_bytes = b"known-good-cached-content\n"
    bad_bytes = b"corrupted-or-tampered-download\n"
    expected = hashlib.sha256(good_bytes).hexdigest()
    actual = hashlib.sha256(bad_bytes).hexdigest()

    dest = tmp_path / "TcgaTargetGTEX_phenotype.txt.gz"
    dest.write_bytes(good_bytes)

    # First: verify cached good file passes without re-downloading
    assert download_data.download_url("https://example.invalid/file", dest, expected_sha256=expected) == expected

    # Second: simulate a fresh download (e.g. target absent or corrupted download) with mismatch
    dest_missing = tmp_path / "fresh.txt"

    def fake_bad_download(url: str, target: Path) -> None:
        target.write_bytes(bad_bytes)

    monkeypatch.setattr(download_data, "_download_to_path", fake_bad_download)
    with pytest.raises(download_data.ChecksumMismatchError) as exc_info:
        download_data.download_url("https://example.invalid/fresh.txt", dest_missing, expected_sha256=expected)

    msg = str(exc_info.value)
    assert "fresh.txt" in msg
    assert expected in msg
    assert actual in msg
    assert not dest_missing.exists()
    assert list(tmp_path.glob("*.tmp")) == []

    # Third: if a cached file is corrupted on disk, non-force verification fails loudly
    dest.write_bytes(bad_bytes)
    with pytest.raises(download_data.ChecksumMismatchError) as exc_cached:
        download_data.download_url("https://example.invalid/file", dest, expected_sha256=expected)
    assert "TcgaTargetGTEX_phenotype.txt.gz" in str(exc_cached.value)
    assert expected in str(exc_cached.value)
    assert actual in str(exc_cached.value)


def test_download_force_refresh_overwrites_with_new_checksum(tmp_path: Path, monkeypatch):
    """Explicit force=True allows deliberate refresh even when hash differs from old trusted value."""
    from src import download_data

def _write_sums(path: Path, names, payload: bytes) -> None:
    digest = hashlib.sha256(payload).hexdigest()
    path.write_text("".join(f"{digest}  {n}\n" for n in names))


def test_normal_mode_fails_when_required_file_missing_from_manifest(tmp_path: Path):
    """Normal verification mode must fail if a required data file has no trusted SHA-256 entry."""
    from src import download_data

    payload = b"cached-data\n"
    required = list(download_data.REQUIRED_DATA_FILES)
    assert "toil_myeloid_markers_rsem_tpm.tsv.gz" in required
    for name in required:
        (tmp_path / name).write_bytes(payload)

    # Complete manifest: verification passes.
    _write_sums(tmp_path / "SHA256SUMS.txt", required, payload)
    download_data.main(data_dir=tmp_path, verify_only=True)

    # Drop the myeloid-marker entry: both --verify-only and a normal download run must fail
    # instead of silently skipping the unlisted file.
    _write_sums(tmp_path / "SHA256SUMS.txt", required[:-1], payload)
    with pytest.raises(download_data.MissingChecksumEntryError) as exc_verify:
        download_data.main(data_dir=tmp_path, verify_only=True)
    assert "toil_myeloid_markers_rsem_tpm.tsv.gz" in str(exc_verify.value)

    with pytest.raises(download_data.MissingChecksumEntryError) as exc_normal:
        download_data.main(data_dir=tmp_path, force=False)
    assert "toil_myeloid_markers_rsem_tpm.tsv.gz" in str(exc_normal.value)

    # A required pipeline file missing from the manifest also fails.
    _write_sums(tmp_path / "SHA256SUMS.txt", [n for n in required if n != "toil_32genes_rsem_tpm.tsv.gz"], payload)
    with pytest.raises(download_data.MissingChecksumEntryError) as exc_expr:
        download_data.main(data_dir=tmp_path, verify_only=True)
    assert "toil_32genes_rsem_tpm.tsv.gz" in str(exc_expr.value)


def test_committed_manifest_covers_every_required_data_file():
    """The committed SHA256SUMS.txt must list every required data file, including the myeloid markers."""
    from src import download_data

    trusted = download_data.load_trusted_checksums(DATA_DIR / "SHA256SUMS.txt")
    download_data.require_complete_checksum_coverage(trusted)
    manifest = json.loads((DATA_DIR / "MANIFEST.json").read_text())
    listed = {f["file"] for f in manifest["files"]}
    assert set(download_data.REQUIRED_DATA_FILES) <= listed
