"""Shared fixtures for methylfix tests."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

DATA_DIR = Path(__file__).resolve().parent / "data"
REF_FASTA = DATA_DIR / "ref.fa"
CPG_BED = DATA_DIR / "ref.cpg.bed"
MANIFEST = DATA_DIR / "scenarios.tsv"
VCFS_DIR = DATA_DIR / "vcfs"


@pytest.fixture(scope="session")
def data_dir() -> Path:
    return DATA_DIR


@pytest.fixture(scope="session")
def ref_fasta(data_dir: Path) -> Path:
    path = data_dir / "ref.fa"
    assert path.exists(), f"Missing test reference: {path}"
    return path


@pytest.fixture(scope="session")
def cpg_bed(data_dir: Path) -> Path:
    path = data_dir / "ref.cpg.bed"
    assert path.exists(), f"Missing CpG BED: {path}"
    return path


@pytest.fixture(scope="session")
def manifest(data_dir: Path) -> Path:
    return data_dir / "scenarios.tsv"


@pytest.fixture(scope="session")
def vcfs_dir(data_dir: Path) -> Path:
    path = data_dir / "vcfs"
    assert path.is_dir(), f"Missing VCF directory: {path}"
    return path


def _run_cmd(cmd: list[str]) -> None:
    subprocess.run(cmd, check=True, capture_output=True, text=True)


@pytest.fixture(scope="session")
def indexed_ref(ref_fasta: Path) -> Path:
    """Ensure FASTA and .fai exist (requires samtools on PATH)."""
    fai = Path(f"{ref_fasta}.fai")
    if fai.exists():
        return ref_fasta

    if shutil.which("samtools") is None:
        pytest.skip("samtools not found on PATH (needed to index test FASTA)")

    _run_cmd(["samtools", "faidx", str(ref_fasta)])
    return ref_fasta


def index_vcf(vcf_path: Path) -> Path:
    """Ensure VCF tabix index exists (requires bcftools on PATH)."""
    for ext in (".tbi", ".csi"):
        if Path(f"{vcf_path}{ext}").exists():
            return vcf_path

    if shutil.which("bcftools") is None:
        pytest.skip("bcftools not found on PATH (needed to index test VCF)")

    _run_cmd(["bcftools", "index", "-t", str(vcf_path)])
    return vcf_path
