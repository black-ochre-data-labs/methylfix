"""Integration tests for standalone het SNP processing (chrHet + standalone_het.vcf.gz)."""

from __future__ import annotations

from pathlib import Path

import polars as pl
import pytest

from methylfix.io import load_cpg_bed, load_vcf
from methylfix.snps import partition_variants
from methylfix.snps_process import process_het
from tests.conftest import index_vcf

CHR = "chrHet"
SAMPLE = "SAMPLE"

# 0-based SNP start → expected SNP classification
SNP_EXPECTATIONS: list[tuple[int, str]] = [
    (12, "confounding"),  # existing CpG: C>T
    (26, "non-confounding"),  # existing CpG: C>A
    (41, "confounding"),  # offset C>G (offset_cpg=True)
    (57, "confounding"),  # existing CpG: G>A
    (70, "non-confounding"),  # de novo ApG: A>C
    (85, "non-confounding"),  # de novo GpG: G>C
    (100, "confounding"),  # de novo TpG: T>C
]

# (start, end, classification, de_novo) — 8 CpG rows from full VCF
CPG_EXPECTATIONS: list[tuple[int, int, str, bool]] = [
    (12, 14, "confounding", False),
    (26, 28, "non-confounding", False),
    (40, 42, "confounding", True),  # offset de novo dyad
    (41, 43, "non-confounding", False),  # existing CpG (offset SNP)
    (56, 58, "confounding", False),
    (70, 72, "non-confounding", True),
    (85, 87, "non-confounding", True),
    (100, 102, "confounding", True),
]


@pytest.fixture(scope="module")
def standalone_het_vcf(vcfs_dir: Path) -> Path:
    path = vcfs_dir / "standalone_het.vcf.gz"
    assert path.exists(), f"Missing {path}"
    return index_vcf(path)


@pytest.fixture(scope="module")
def standalone_het_snps(standalone_het_vcf: Path) -> pl.DataFrame:
    """Non-consecutive 0/1 calls on chrHet."""
    df = load_vcf(standalone_het_vcf, SAMPLE, [CHR])
    _, het, het_consecutive = partition_variants(df)
    assert het_consecutive.is_empty()
    return het


@pytest.fixture(scope="module")
def het_pipeline(ref_fasta: Path, standalone_het_snps: pl.DataFrame) -> dict:
    """Run process_het on chrHet (no hom subs → ref CpGs == intermediate CpGs)."""
    ref_cpgs = load_cpg_bed(ref_fasta, [CHR])
    snps, cpgs = process_het(standalone_het_snps, ref_fasta, (ref_cpgs, ref_cpgs))
    return {"snps": snps, "cpgs": cpgs, "ref_cpgs": ref_cpgs}


def test_standalone_het_partition(standalone_het_snps: pl.DataFrame):
    """All variants are isolated 0/1 hets (not consecutive)."""
    assert standalone_het_snps.height == len(SNP_EXPECTATIONS)
    assert standalone_het_snps["chrom"].unique().to_list() == [CHR]
    assert set(standalone_het_snps["start"].to_list()) == {
        s for s, _ in SNP_EXPECTATIONS
    }


@pytest.mark.parametrize(
    "start,expected", SNP_EXPECTATIONS, ids=[str(s) for s, _ in SNP_EXPECTATIONS]
)
def test_process_het_snp_classification(het_pipeline: dict, start: int, expected: str):
    """SNP classifications match classification-logic.md §3 (via real flanking)."""
    row = het_pipeline["snps"].filter(pl.col("start") == start)
    assert row.height == 1
    assert row["classification"][0] == expected


def test_process_het_cpg_annotations(het_pipeline: dict):
    """CpG table: existing + de novo rows with expected classes."""
    cpgs = het_pipeline["cpgs"].sort("start", "end", "de_novo")
    assert cpgs.height == len(CPG_EXPECTATIONS)

    actual = {
        (r["start"], r["end"], r["de_novo"]): r["classification"]
        for r in cpgs.iter_rows(named=True)
    }

    assert len(actual) == len(CPG_EXPECTATIONS)

    for start, end, cls, de_novo in CPG_EXPECTATIONS:
        key = (start, end, de_novo)
        assert key in actual, f"missing CpG {key}"
        assert actual[key] == cls


def test_process_het_offset_snp_vs_cpg(het_pipeline: dict):
    """Offset: SNP is confounding; existing CpG classified on dyad only."""
    snps = het_pipeline["snps"]
    cpgs = het_pipeline["cpgs"]

    snp = snps.filter(pl.col("start") == 41)
    assert snp["offset_cpg"][0] is True
    assert snp["classification"][0] == "confounding"

    existing = cpgs.filter((pl.col("start") == 41) & ~pl.col("de_novo"))
    denovo = cpgs.filter((pl.col("start") == 40) & pl.col("de_novo"))

    assert existing.height == 1
    assert existing["classification"][0] == "non-confounding"
    assert denovo.height == 1
    assert denovo["classification"][0] == "confounding"


def test_process_het_flanking_from_reference(het_pipeline: dict):
    """add_flanking pulls real 5'/3' context from ref.fa."""
    row = het_pipeline["snps"].filter(pl.col("start") == 41)
    assert row["five_prime"][0] == "C"
    assert row["three_prime"][0] == "G"
