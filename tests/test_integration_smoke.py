"""End-to-end integration smoke test: full run_methylfix on chrSmoke."""

from __future__ import annotations

import gzip
from pathlib import Path

import polars as pl
import pytest
from pyfaidx import Fasta

from methylfix.core import run_methylfix
from tests.conftest import index_vcf

CHR = "chrSmoke"
SAMPLE = "SAMPLE"
PREFIX = "smoke"


@pytest.fixture(scope="module")
def smoke_vcf(vcfs_dir: Path) -> Path:
    path = vcfs_dir / "integration_smoke.vcf.gz"
    assert path.exists(), f"Missing {path}"
    return index_vcf(path)


@pytest.fixture
def smoke_out(
    indexed_ref: Path,
    smoke_vcf: Path,
    tmp_path: Path,
) -> Path:
    """Run full pipeline into a temp directory."""
    outdir = tmp_path / "smoke_out"
    run_methylfix(
        ref=indexed_ref,
        vcf=smoke_vcf,
        chrom=CHR,
        chrom_file=None,
        sample=SAMPLE,
        prefix=PREFIX,
        outdir=outdir,
    )
    return outdir


def test_smoke_outputs_exist(smoke_out: Path, indexed_ref: Path) -> None:
    ref_stem = indexed_ref.name.split(".")[0]
    expected = [
        smoke_out / f"{PREFIX}_{ref_stem}.fa",
        smoke_out / f"{PREFIX}.all_cpgs.tsv.gz",
        smoke_out / "bed" / f"{PREFIX}.all.bed.gz",
        smoke_out / "bed" / f"{PREFIX}.core_strict.bed.gz",
        smoke_out / "bed" / f"{PREFIX}.core_relaxed.bed.gz",
        smoke_out / "bed" / f"{PREFIX}.lost.bed.gz",
        smoke_out / "bed" / f"{PREFIX}.shared_ref.bed.gz",
    ]
    for path in expected:
        assert path.exists(), f"Missing output: {path}"
        assert path.stat().st_size > 0, f"Empty output: {path}"


def test_smoke_modified_fasta_masks_confounding_snp(
    smoke_out: Path, indexed_ref: Path
) -> None:
    ref_stem = indexed_ref.name.split(".")[0]
    mod_fa = smoke_out / f"{PREFIX}_{ref_stem}.fa"
    seq = str(Fasta(str(mod_fa))[CHR])
    assert seq == "ATATATNGATATATAT"


def test_smoke_annotated_cpg_table(smoke_out: Path) -> None:
    tsv = smoke_out / f"{PREFIX}.all_cpgs.tsv.gz"
    df = pl.read_csv(tsv, separator="\t")
    assert df.height == 1
    row = df.row(0, named=True)
    assert row["chrom"] == CHR
    assert row["start"] == 6
    assert row["end"] == 8
    assert row["classification"] == "confounding"
    assert row["genotype"] == "het"
    assert row["de_novo"] is False


def test_smoke_bed_counts(smoke_out: Path) -> None:
    bed_dir = smoke_out / "bed"

    def _count(name: str) -> int:
        with gzip.open(bed_dir / name, "rt") as fh:
            return sum(1 for _ in fh)

    assert _count(f"{PREFIX}.all.bed.gz") == 1
    assert _count(f"{PREFIX}.shared_ref.bed.gz") == 1
    assert _count(f"{PREFIX}.core_strict.bed.gz") == 0  # het CpG excluded
    assert _count(f"{PREFIX}.core_relaxed.bed.gz") == 0  # confounding excluded
    assert _count(f"{PREFIX}.lost.bed.gz") == 0
