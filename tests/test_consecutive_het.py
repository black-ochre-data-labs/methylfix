"""Integration tests for consecutive het SNPs (chrConsecU / chrConsecP)."""

from __future__ import annotations

from pathlib import Path

import polars as pl
import pytest

from methylfix.io import load_cpg_bed, load_vcf
from methylfix.snps import partition_variants
from methylfix.snps_process import process_consecutive_het
from tests.conftest import index_vcf

SAMPLE = "SAMPLE"

CHR_UNPHASED = "chrConsecU"
CHR_PHASED = "chrConsecP"

# --- Unphased: C>T + A>G at 0-based 6, 7 (dev doc case 1) ---
UNPHASED_SNP_EXPECTATIONS: list[tuple[int, str]] = [
    (6, "ambiguous"),
    (7, "ambiguous"),
]
UNPHASED_CPG_EXPECTATIONS: list[tuple[int, int, str, bool]] = [
    (6, 8, "ambiguous", True),
]

# --- Phased: A>T + T>C at 0-based 5, 6 (opposite-dyad confounding) ---
PHASED_SNP_EXPECTATIONS: list[tuple[int, str]] = [
    (5, "ignore"),
    (6, "confounding"),
]
PHASED_CPG_EXPECTATIONS: list[tuple[int, int, str, bool]] = [
    (6, 8, "confounding", True),
]


@pytest.fixture(scope="module")
def consecutive_unphased_vcf(vcfs_dir: Path) -> Path:
    path = vcfs_dir / "consecutive_unphased.vcf.gz"
    assert path.exists(), f"Missing {path}"
    return index_vcf(path)


@pytest.fixture(scope="module")
def consecutive_phased_vcf(vcfs_dir: Path) -> Path:
    path = vcfs_dir / "consecutive_phased.vcf.gz"
    assert path.exists(), f"Missing {path}"
    return index_vcf(path)


@pytest.fixture(scope="module")
def unphased_consec_snps(consecutive_unphased_vcf: Path) -> pl.DataFrame:
    df = load_vcf(consecutive_unphased_vcf, SAMPLE, [CHR_UNPHASED])
    _, het, het_consecutive = partition_variants(df)
    assert het.is_empty()
    assert het_consecutive.height == 2
    return het_consecutive


@pytest.fixture(scope="module")
def phased_consec_snps(consecutive_phased_vcf: Path) -> pl.DataFrame:
    df = load_vcf(consecutive_phased_vcf, SAMPLE, [CHR_PHASED])
    _, het, het_consecutive = partition_variants(df)
    assert het.is_empty()
    assert het_consecutive.height == 2
    return het_consecutive


@pytest.fixture(scope="module")
def unphased_pipeline(ref_fasta: Path, unphased_consec_snps: pl.DataFrame) -> dict:
    ref_cpgs = load_cpg_bed(ref_fasta, [CHR_UNPHASED])
    snps, cpgs = process_consecutive_het(
        unphased_consec_snps, ref_fasta, (ref_cpgs, ref_cpgs)
    )
    return {"snps": snps, "cpgs": cpgs}


@pytest.fixture(scope="module")
def phased_pipeline(ref_fasta: Path, phased_consec_snps: pl.DataFrame) -> dict:
    ref_cpgs = load_cpg_bed(ref_fasta, [CHR_PHASED])
    snps, cpgs = process_consecutive_het(
        phased_consec_snps, ref_fasta, (ref_cpgs, ref_cpgs)
    )
    return {"snps": snps, "cpgs": cpgs}


def test_unphased_consecutive_partition(unphased_consec_snps: pl.DataFrame):
    """Adjacent 0/1 hets route to het_consecutive, not standalone het."""
    assert unphased_consec_snps["chrom"].unique().to_list() == [CHR_UNPHASED]
    assert set(unphased_consec_snps["start"].to_list()) == {6, 7}
    assert unphased_consec_snps["group"].n_unique() == 1
    assert not unphased_consec_snps["phased"].any()


def test_phased_consecutive_partition(phased_consec_snps: pl.DataFrame):
    """Adjacent phased hets form one consecutive group."""
    assert phased_consec_snps["chrom"].unique().to_list() == [CHR_PHASED]
    assert set(phased_consec_snps["start"].to_list()) == {5, 6}
    assert phased_consec_snps["group"].n_unique() == 1
    assert phased_consec_snps["phased"].all()
    assert phased_consec_snps["GT"].to_list() == ["0|1", "1|0"]


@pytest.mark.parametrize(
    "start,expected",
    UNPHASED_SNP_EXPECTATIONS,
    ids=[str(s) for s, _ in UNPHASED_SNP_EXPECTATIONS],
)
def test_unphased_snp_classification(
    unphased_pipeline: dict, start: int, expected: str
):
    """Unphased local dyad model: SNP–SNP ambiguous."""
    row = unphased_pipeline["snps"].filter(pl.col("start") == start)
    assert row.height == 1
    assert row["group_phased"][0] is False
    assert row["classification"][0] == expected


@pytest.mark.parametrize(
    "start,expected",
    PHASED_SNP_EXPECTATIONS,
    ids=[str(s) for s, _ in PHASED_SNP_EXPECTATIONS],
)
def test_phased_snp_classification(phased_pipeline: dict, start: int, expected: str):
    """Phased haplotype model: opposite-dyad confounding on CpG-forming SNP."""
    row = phased_pipeline["snps"].filter(pl.col("start") == start)
    assert row.height == 1
    assert row["group_phased"][0] is True
    assert row["classification"][0] == expected


def test_unphased_cpg_annotations(unphased_pipeline: dict):
    """Unphased group yields one ambiguous de novo CpG."""
    cpgs = unphased_pipeline["cpgs"]
    assert cpgs.height == len(UNPHASED_CPG_EXPECTATIONS)

    actual = {
        (r["start"], r["end"], r["de_novo"]): r["classification"]
        for r in cpgs.iter_rows(named=True)
    }
    assert len(actual) == len(UNPHASED_CPG_EXPECTATIONS)

    for start, end, cls, de_novo in UNPHASED_CPG_EXPECTATIONS:
        key = (start, end, de_novo)
        assert actual[key] == cls


def test_phased_cpg_annotations(phased_pipeline: dict):
    """Phased group yields one confounding de novo CpG."""
    cpgs = phased_pipeline["cpgs"]
    assert cpgs.height == len(PHASED_CPG_EXPECTATIONS)

    actual = {
        (r["start"], r["end"], r["de_novo"]): r["classification"]
        for r in cpgs.iter_rows(named=True)
    }
    assert len(actual) == len(PHASED_CPG_EXPECTATIONS)

    for start, end, cls, de_novo in PHASED_CPG_EXPECTATIONS:
        key = (start, end, de_novo)
        assert actual[key] == cls


def test_unphased_consecutive_metadata(unphased_pipeline: dict):
    """add_consecutive_metadata: row_idx and group_size on pipeline output."""
    snps = unphased_pipeline["snps"].sort("start")
    assert snps["group_size"].unique().to_list() == [2]
    assert snps["row_idx"].to_list() == [1, 2]


def test_phased_global_flank_context(phased_pipeline: dict):
    """chrConsecP: global 5′ C at index 4 flanks the phased group."""
    first = phased_pipeline["snps"].filter(pl.col("start") == 5)
    assert first["five_prime"][0] == "C"
