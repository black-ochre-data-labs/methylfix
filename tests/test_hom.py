"""Integration tests for homozygous SNP processing (chrHom + hom.vcf)."""

from __future__ import annotations

from pathlib import Path

import polars as pl
import pytest
from pyfaidx import Fasta

from methylfix.io import find_cpgs, load_cpg_bed, load_reference, load_vcf, sub_hom
from methylfix.snps import partition_variants
from methylfix.snps_process import process_hom
from tests.conftest import index_vcf

CHR = "chrHom"
SAMPLE = "SAMPLE"


@pytest.fixture(scope="module")
def hom_vcf(vcfs_dir: Path) -> Path:
    path = vcfs_dir / "hom.vcf.gz"
    assert path.exists(), f"Missing {path}"
    return index_vcf(path)


@pytest.fixture(scope="module")
def hom_snps(hom_vcf: Path) -> pl.DataFrame:
    """Hom ALT calls on chrHom from hom.vcf."""
    df = load_vcf(hom_vcf, SAMPLE, [CHR])
    hom, _, _ = partition_variants(df)
    return hom


@pytest.fixture
def hom_pipeline(ref_fasta: Path, hom_snps: pl.DataFrame, tmp_path: Path):
    """Reference CpGs, intermediate CpGs after sub_hom, and modified FASTA."""
    ref = load_reference(ref_fasta)
    mod_fa = tmp_path / "chrHom_mod.fa"
    sub_hom(ref, hom_snps, [CHR], mod_fa)
    ref_cpgs = load_cpg_bed(ref_fasta, [CHR])
    int_cpgs = find_cpgs(mod_fa, [CHR], export=False)
    seq = str(Fasta(str(mod_fa))[CHR])
    return {
        "ref_cpgs": ref_cpgs,
        "int_cpgs": int_cpgs,
        "mod_fa": mod_fa,
        "seq": seq,
    }


def test_process_hom_destroy_and_create(hom_snps: pl.DataFrame, hom_pipeline: dict):
    """C>T at ref CpG → destroy; T>C upstream of G → create in intermediate."""
    out = process_hom(hom_snps, (hom_pipeline["ref_cpgs"], hom_pipeline["int_cpgs"]))
    by_start = {row["start"]: row["impact"] for row in out.iter_rows(named=True)}

    assert set(by_start.values()) == {"destroy", "create"}


def test_process_hom_both_impact():
    """Join logic labels SNPs overlapping CpGs in both ref and intermediate."""
    snps = pl.DataFrame(
        {
            "chrom": [CHR],
            "start": [12],
            "end": [13],
            "id": [""],
            "ref": ["C"],
            "alt": ["T"],
            "qual": [60.0],
            "filter": ["PASS"],
            "GT": ["1/1"],
            "phased": [False],
        }
    )
    cpgs = pl.DataFrame({"chrom": [CHR], "start": [12], "end": [14]})
    snps.config_meta.set(coordinate_system_zero_based=True)
    cpgs.config_meta.set(coordinate_system_zero_based=True)

    out = process_hom(snps, (cpgs, cpgs))
    assert out["impact"][0] == "both"


def test_process_hom_none_impact():
    """Hom SNP outside any CpG interval → impact none."""
    snps = pl.DataFrame(
        {
            "chrom": [CHR],
            "start": [0],
            "end": [1],
            "id": [""],
            "ref": ["A"],
            "alt": ["T"],
            "qual": [60.0],
            "filter": ["PASS"],
            "GT": ["1/1"],
            "phased": [False],
        }
    )
    cpgs = pl.DataFrame({"chrom": [CHR], "start": [12], "end": [14]})
    snps.config_meta.set(coordinate_system_zero_based=True)
    cpgs.config_meta.set(coordinate_system_zero_based=True)

    out = process_hom(snps, (cpgs, cpgs))
    assert out["impact"][0] == "none"


def test_sub_hom_applies_both_substitutions(hom_pipeline: dict):
    """sub_hom writes ALT bases at 0-based positions 12 and 24."""
    seq = hom_pipeline["seq"]
    assert seq[12] == "T"
    assert seq[24] == "C"
    assert len(seq) == 48


def test_sub_hom_destroy_removes_ref_cpg(
    ref_fasta: Path, hom_snps: pl.DataFrame, tmp_path: Path
):
    """C>T alone removes the only ref CpG on chrHom."""
    destroy_only = hom_snps.filter(pl.col("start") == 12)
    ref = load_reference(ref_fasta)
    mod_fa = tmp_path / "destroy.fa"
    sub_hom(ref, destroy_only, [CHR], mod_fa)

    seq = str(Fasta(str(mod_fa))[CHR])
    assert seq[12:14] == "TG"  # was CG

    with pytest.raises(RuntimeError, match="Failed to find CpGs"):
        find_cpgs(mod_fa, [CHR], export=False)


def test_sub_hom_create_adds_intermediate_cpg(
    ref_fasta: Path, hom_snps: pl.DataFrame, tmp_path: Path
):
    """T>C alone creates CpG at 24-26 (TG → CG); ref CpG at 12-14 remains."""
    create_only = hom_snps.filter(pl.col("start") == 24)
    ref = load_reference(ref_fasta)
    mod_fa = tmp_path / "create.fa"

    sub_hom(ref, create_only, [CHR], mod_fa)

    seq = str(Fasta(str(mod_fa))[CHR])
    assert seq[12:14] == "CG"  # ref CpG unchanged
    assert seq[24:26] == "CG"  # de novo CpG created

    cpgs = find_cpgs(mod_fa, [CHR], export=False)
    assert cpgs.height == 2
    assert (CHR, 12, 14) in cpgs.rows()
    assert (CHR, 24, 26) in cpgs.rows()


def test_hom_pipeline_intermediate_cpgs(hom_pipeline: dict):
    """Both SNPs applied: ref CpG gone, one new CpG at 24-26."""
    int_cpgs = hom_pipeline["int_cpgs"]
    assert int_cpgs.height == 1
    assert int_cpgs.row(0) == (CHR, 24, 26)


def test_sub_hom_ref_mismatch_raises(
    ref_fasta: Path, hom_snps: pl.DataFrame, tmp_path: Path
):
    """sub_hom rejects SNPs whose REF does not match the reference base."""
    bad = hom_snps.filter(pl.col("start") == 12).with_columns(pl.lit("G").alias("ref"))
    ref = load_reference(ref_fasta)
    with pytest.raises(ValueError, match="REF mismatch"):
        sub_hom(ref, bad, [CHR], tmp_path / "bad.fa")
