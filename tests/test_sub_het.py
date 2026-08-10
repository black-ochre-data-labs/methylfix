"""Unit tests for heterozygous FASTA substitution (sub_het)."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import polars as pl
import pytest
from pyfaidx import Fasta

from methylfix.io import sub_het

CHR = "chrSubHet"
# CA dyad at 0-based 6–7 (same motif as manuscript consec_phased / chrConsecU)
SEQ = "ATATATCAATATAT"


def _empty_het() -> pl.DataFrame:
    return pl.DataFrame(
        schema={
            "chrom": pl.String,
            "start": pl.UInt32,
            "end": pl.UInt32,
            "ref": pl.String,
            "alt": pl.String,
            "in_cpg": pl.Boolean,
            "classification": pl.String,
        }
    )


@pytest.fixture
def ref_fa(tmp_path: Path) -> Path:
    if shutil.which("samtools") is None:
        pytest.skip("samtools not found on PATH")
    path = tmp_path / "ref.fa"
    path.write_text(f">{CHR}\n{SEQ}\n")
    subprocess.run(["samtools", "faidx", str(path)], check=True)
    return path


def test_sub_het_consecutive_nonconfounding_keeps_ref_c_writes_g(
    ref_fa: Path,
) -> None:
    """Phased CA→(CG/TA): keep REF C, substitute A→G → CG (not TG)."""
    het_c = pl.DataFrame(
        {
            "chrom": [CHR, CHR],
            "start": pl.Series([6, 7], dtype=pl.UInt32),
            "end": pl.Series([7, 8], dtype=pl.UInt32),
            "ref": ["C", "A"],
            "alt": ["T", "G"],
            "in_cpg": [False, False],
            "classification": ["non-confounding", "non-confounding"],
            "edit_base": [None, "G"],
        }
    )

    sub_het(ref_fa, _empty_het(), het_c, [CHR])

    seq = str(Fasta(str(ref_fa))[CHR])
    assert seq[6:8] == "CG"
    assert seq == "ATATATCGATATAT"


def test_sub_het_consecutive_ref_c_alt_g_keeps_c(ref_fa: Path) -> None:
    """Regression: C>G + A>G cis CG must keep REF C (old code wrote both ALTs → GG)."""
    het_c = pl.DataFrame(
        {
            "chrom": [CHR, CHR],
            "start": pl.Series([6, 7], dtype=pl.UInt32),
            "end": pl.Series([7, 8], dtype=pl.UInt32),
            "ref": ["C", "A"],
            "alt": ["G", "G"],
            "in_cpg": [False, False],
            "classification": ["non-confounding", "non-confounding"],
            "edit_base": [None, "G"],
        }
    )
    sub_het(ref_fa, _empty_het(), het_c, [CHR])
    seq = str(Fasta(str(ref_fa))[CHR])
    # Must be CG; the pre-fix behaviour wrote GG.
    assert seq[6:8] == "CG"
    assert seq == "ATATATCGATATAT"
