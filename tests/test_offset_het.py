"""Integration tests for offset het SNP on chrOffset (offset_het.vcf.gz)."""

from __future__ import annotations

import gzip
from pathlib import Path

import polars as pl
import pytest

from methylfix.core import run_methylfix
from methylfix.io import load_cpg_bed, load_vcf
from methylfix.snps import partition_variants
from methylfix.snps_process import process_het
from tests.conftest import index_vcf

CHR = "chrOffset"
SAMPLE = "SAMPLE"
PREFIX = "offset"

SNP_START = 13  # 0-based; VCF POS 14

EXISTING_CPG = (CHR, 13, 15)
DENOVO_CPG = (CHR, 12, 14)

# (start, end, classification, de_novo)
CPG_EXPECTATIONS: list[tuple[int, int, str, bool]] = [
    (12, 14, "confounding", True),  # offset de novo dyad
    (13, 15, "non-confounding", False),  # existing CpG
]


@pytest.fixture(scope="module")
def offset_het_vcf(vcfs_dir: Path) -> Path:
    path = vcfs_dir / "offset_het.vcf.gz"
    assert path.exists(), f"Missing {path}"
    return index_vcf(path)


@pytest.fixture(scope="module")
def offset_het_snps(offset_het_vcf: Path) -> pl.DataFrame:
    """Single isolated 0/1 het on chrOffset."""
    df = load_vcf(offset_het_vcf, SAMPLE, [CHR])
    _, het, het_consecutive = partition_variants(df)
    assert het_consecutive.is_empty()
    assert het.height == 1
    return het


@pytest.fixture(scope="module")
def offset_pipeline(ref_fasta: Path, offset_het_snps: pl.DataFrame) -> dict:
    """Run process_het on chrOffset."""
    ref_cpgs = load_cpg_bed(ref_fasta, [CHR])
    snps, cpgs = process_het(offset_het_snps, ref_fasta, (ref_cpgs, ref_cpgs))
    return {"snps": snps, "cpgs": cpgs}


def test_offset_het_partition(offset_het_snps: pl.DataFrame):
    """One standalone 0/1 het at 0-based start 13."""
    assert offset_het_snps["chrom"].unique().to_list() == [CHR]
    assert offset_het_snps["start"].to_list() == [SNP_START]
    assert offset_het_snps["ref"].to_list() == ["C"]
    assert offset_het_snps["alt"].to_list() == ["G"]


def test_offset_snp_is_confounding(offset_pipeline: dict):
    """Offset SNP is always confounding regardless of dyad class."""
    snp = offset_pipeline["snps"].filter(pl.col("start") == SNP_START)
    assert snp.height == 1
    assert snp["in_cpg"][0] is True
    assert snp["offset_cpg"][0] is True
    assert snp["creates_denovo"][0] is True
    assert snp["classification"][0] == "confounding"


def test_offset_cpg_annotations(offset_pipeline: dict):
    """CpG classifications are independent of SNP offset flag."""
    cpgs = offset_pipeline["cpgs"].sort("start", "de_novo")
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


def test_offset_snp_vs_cpg_classes_differ(offset_pipeline: dict):
    """Core offset contract: SNP confounding, existing CpG non-confounding."""
    snp = offset_pipeline["snps"].filter(pl.col("start") == SNP_START)
    existing = offset_pipeline["cpgs"].filter(
        (pl.col("start") == 13) & ~pl.col("de_novo")
    )
    denovo = offset_pipeline["cpgs"].filter((pl.col("start") == 12) & pl.col("de_novo"))

    assert snp["classification"][0] == "confounding"
    assert existing["classification"][0] == "non-confounding"
    assert denovo["classification"][0] == "confounding"


def test_offset_flanking_from_reference(offset_pipeline: dict):
    """CCG context: 5' C enables offset at the CpG C position."""
    snp = offset_pipeline["snps"].filter(pl.col("start") == SNP_START)
    assert snp["five_prime"][0] == "C"
    assert snp["three_prime"][0] == "G"


@pytest.fixture(scope="module")
def offset_out(
    indexed_ref: Path,
    offset_het_vcf: Path,
    tmp_path_factory: pytest.TempPathFactory,
) -> Path:
    """Full pipeline on chrOffset."""
    outdir = tmp_path_factory.mktemp("offset_out")
    run_methylfix(
        ref=indexed_ref,
        vcf=offset_het_vcf,
        chrom=CHR,
        chrom_file=None,
        sample=SAMPLE,
        prefix=PREFIX,
        outdir=outdir,
    )
    return outdir


def _bed_rows(bed_dir: Path, name: str) -> list[tuple[str, int, int]]:
    with gzip.open(bed_dir / name, "rt") as fh:
        return [
            (chrom, int(start), int(end))
            for chrom, start, end in (line.split("\t") for line in fh)
        ]


def _count(bed_dir: Path, name: str) -> int:
    with gzip.open(bed_dir / name, "rt") as fh:
        return sum(1 for _ in fh)


def test_offset_e2e_bed_counts(offset_out: Path) -> None:
    """Offset non-confounding CpGs are excluded from quantifiable BEDs only."""
    bed_dir = offset_out / "bed"
    assert _count(bed_dir, f"{PREFIX}.all.bed.gz") == 2
    assert _count(bed_dir, f"{PREFIX}.core_strict.bed.gz") == 0
    assert _count(bed_dir, f"{PREFIX}.core_relaxed.bed.gz") == 0
    assert _count(bed_dir, f"{PREFIX}.shared_ref.bed.gz") == 1


def test_offset_e2e_all_bed_includes_both_cpgs(offset_out: Path) -> None:
    """Both offset CpGs remain in the full CpG set."""
    rows = set(_bed_rows(offset_out / "bed", f"{PREFIX}.all.bed.gz"))
    assert EXISTING_CPG in rows
    assert DENOVO_CPG in rows


def test_offset_e2e_core_relaxed_excludes_offset_cpgs(offset_out: Path) -> None:
    """Non-confounding offset existing CpG must not appear in core_relaxed."""
    rows = set(_bed_rows(offset_out / "bed", f"{PREFIX}.core_relaxed.bed.gz"))
    assert EXISTING_CPG not in rows
    assert DENOVO_CPG not in rows  # confounding, excluded by classification


def test_offset_e2e_shared_ref_keeps_existing_cpg(offset_out: Path) -> None:
    """Offset exclusion applies to quantifiable BEDs only, not shared_ref."""
    rows = set(_bed_rows(offset_out / "bed", f"{PREFIX}.shared_ref.bed.gz"))
    assert EXISTING_CPG in rows


def test_offset_e2e_annotated_table(offset_out: Path) -> None:
    """Final TSV retains offset_cpg annotation on both CpGs."""
    tsv = offset_out / f"{PREFIX}.all_cpgs.tsv.gz"
    df = pl.read_csv(tsv, separator="\t").sort("start", "de_novo")
    assert df.height == 2
    existing = df.filter((pl.col("start") == 13) & ~pl.col("de_novo"))
    denovo = df.filter((pl.col("start") == 12) & pl.col("de_novo"))
    assert existing["classification"][0] == "non-confounding"
    assert existing["offset_cpg"][0] is True
    assert denovo["classification"][0] == "confounding"
    assert denovo["offset_cpg"][0] is True
