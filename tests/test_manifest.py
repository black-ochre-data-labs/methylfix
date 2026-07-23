"""Validate scenarios.tsv against ref.fa and VCF files."""

from tests.data.validate_scenarios import validate_manifest


def test_manifest_matches_reference_and_vcfs(manifest):
    errors = validate_manifest(manifest_path=manifest)
    assert errors == []
