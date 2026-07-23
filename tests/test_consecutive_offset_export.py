"""Consecutive stagger offset CpGs excluded from quantifiable BED export."""

from __future__ import annotations

import gzip
import shutil
import subprocess
from pathlib import Path

import polars as pl
import pytest

from methylfix.constants import HET_CLASSES
from methylfix.cpg import reconcile_cpg_annotations
from methylfix.io import find_cpgs, load_cpg_bed, write_bed
from methylfix.snps_process import process_consecutive_het

CHR = "chrStagger"
PREFIX = "stagger"
SEQ = "ATATATATA" + "CCGG" + "TATATATATAT"

# Stagger pair from phased consecutive engine (mirrors test_phased_stagger_overlap + neighbour SNP)
NONCONF_OFFSET_CPG = (CHR, 10, 12)
DENOVO_OFFSET_CPG = (CHR, 9, 11)


@pytest.fixture(scope="module")
def stagger_ref(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Minimal reference with a consecutive phased stagger offset scenario."""
    if shutil.which("samtools") is None:
        pytest.skip("samtools not found on PATH")

    ref_dir = tmp_path_factory.mktemp("stagger_ref")
    ref = ref_dir / "ref.fa"
    ref.write_text(f">{CHR}\n{SEQ}\n")
    subprocess.run(["samtools", "faidx", str(ref)], check=True)
    find_cpgs(ref, [CHR], export=True)
    return ref


@pytest.fixture(scope="module")
def stagger_het_c() -> pl.DataFrame:
    """Two adjacent phased hets: C>G at 10 (stagger) + G>T at 11 (ignore)."""
    return pl.DataFrame(
        {
            "chrom": [CHR, CHR],
            "start": [10, 11],
            "end": [11, 12],
            "ref": ["C", "G"],
            "alt": ["G", "T"],
            "phased": [True, True],
            "GT": ["0|1", "0|1"],
            "group": [1, 1],
        }
    )


@pytest.fixture(scope="module")
def stagger_pipeline(stagger_ref: Path, stagger_het_c: pl.DataFrame) -> dict:
    ref_cpgs = load_cpg_bed(stagger_ref, [CHR])
    int_cpgs = find_cpgs(stagger_ref, [CHR], export=False)
    cpgs_df = (ref_cpgs, int_cpgs)

    _, het_c_cpgs = process_consecutive_het(stagger_het_c, stagger_ref, cpgs_df)

    het_empty = pl.DataFrame(
        schema={
            "chrom": pl.String,
            "start": pl.UInt32,
            "end": pl.UInt32,
            "classification": HET_CLASSES,
            "de_novo": pl.Boolean,
            "offset_cpg": pl.Boolean,
        }
    )
    cpgs = reconcile_cpg_annotations(cpgs_df, het_empty, het_c_cpgs, [CHR])
    return {"het_c_cpgs": het_c_cpgs, "cpgs": cpgs}


@pytest.fixture(scope="module")
def stagger_bed_out(
    stagger_pipeline: dict, tmp_path_factory: pytest.TempPathFactory
) -> Path:
    outdir = tmp_path_factory.mktemp("stagger_bed")
    write_bed(stagger_pipeline["cpgs"], PREFIX, outdir)
    return outdir


def _bed_rows(bed_dir: Path, name: str) -> set[tuple[str, int, int]]:
    with gzip.open(bed_dir / name, "rt") as fh:
        return {
            (chrom, int(start), int(end))
            for chrom, start, end in (line.split("\t") for line in fh)
        }


def test_consecutive_stagger_marks_offset_cpgs(stagger_pipeline: dict) -> None:
    """process_consecutive_het sets offset_cpg on staggered CpG hits."""
    cpgs = stagger_pipeline["het_c_cpgs"].sort("start")
    assert cpgs.height == 2
    assert cpgs.filter(pl.col("offset_cpg")).height == 2

    nonconf = cpgs.filter(
        (pl.col("start") == 10) & (pl.col("end") == 12) & ~pl.col("de_novo")
    )
    assert nonconf.height == 1
    assert nonconf["classification"][0] == "non-confounding"


def test_consecutive_stagger_core_relaxed_excludes_offset_nonconfounding(
    stagger_bed_out: Path,
) -> None:
    """Offset non-confounding CpG from consecutive engine stays out of core_relaxed."""
    bed_dir = stagger_bed_out / "bed"
    all_rows = _bed_rows(bed_dir, f"{PREFIX}.all.bed.gz")
    core_rows = _bed_rows(bed_dir, f"{PREFIX}.core_relaxed.bed.gz")

    assert NONCONF_OFFSET_CPG in all_rows
    assert DENOVO_OFFSET_CPG in all_rows
    assert NONCONF_OFFSET_CPG not in core_rows
    assert DENOVO_OFFSET_CPG not in core_rows  # confounding, excluded anyway
    assert len(core_rows) == 0
