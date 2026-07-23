"""Smoke tests for package import and bootstrap fixtures."""

from pathlib import Path

import methylfix


def test_import():
    assert methylfix.__name__ == "methylfix"


def test_bootstrap_paths_exist(
    data_dir: Path, ref_fasta: Path, cpg_bed: Path, vcfs_dir: Path
):
    assert data_dir.is_dir()
    assert ref_fasta.name == "ref.fa"
    assert cpg_bed.name == "ref.cpg.bed"
    assert vcfs_dir.is_dir()
