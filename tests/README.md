# Tests

Pytest suite for methylfix. Fixtures and synthetic genomes live in
[`data/`](data/README.md).

## Requirements

- Package installed in the active environment (`poetry install`)
- `samtools` and `bcftools` on `PATH` for integration tests (FASTA/VCF indexing)

Unit/classification tests that do not touch indexed files can run without those
tools; integration tests skip if they are missing.

## Run

From the repo root:

```bash
poetry run pytest

# Useful variants
poetry run pytest -q
poetry run pytest tests/test_classification.py
poetry run pytest -k offset

# Validate fixture consistency (manifest <-> FAST <-> VCF)
poetry run python tests/data/validate_scenarios.py
```

## Layout

| Path | Role |
| ---- | ---- |
| `conftest.py` | Shared fixtures (`ref.fa`, CpG BED, VCF paths, indexing helpers) |
| `test_*.py` | Unit and integration tests |
| `data/` | Synthetic reference, scenarios, and VCFs |