"""Unit tests for BED export filtering."""

from __future__ import annotations

import polars as pl
import pytest

from methylfix.io import _exclude_unquantifiable_offset


@pytest.fixture
def annotated_cpgs() -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": ["c1", "c1", "c1", "c1"],
            "start": [1, 2, 3, 4],
            "end": [3, 4, 5, 6],
            "classification": [
                "non-confounding",
                "confounding",
                "non-confounding",
                "ambiguous",
            ],
            "offset_cpg": [True, True, False, True],
            "genotype": ["het", "het", "hom", "het"],
        }
    )


def test_exclude_unquantifiable_offset_drops_offset_non_confounding_only(
    annotated_cpgs: pl.DataFrame,
) -> None:
    """Only offset + non-confounding rows are removed from quantifiable exports."""
    out = _exclude_unquantifiable_offset(annotated_cpgs)
    assert out.height == 3
    starts = out["start"].to_list()
    assert 1 not in starts  # offset + non-confounding → dropped
    assert 2 in starts  # offset + confounding → kept (classification handles export)
    assert 3 in starts  # non-offset + non-confounding → kept
    assert 4 in starts  # offset + ambiguous → kept


def test_exclude_unquantifiable_offset_no_column_passthrough() -> None:
    """Dataframes without offset_cpg pass through unchanged."""
    df = pl.DataFrame({"chrom": ["c1"], "start": [1], "end": [3]})
    assert _exclude_unquantifiable_offset(df).equals(df)


def test_exclude_unquantifiable_offset_empty() -> None:
    df = pl.DataFrame(
        schema={
            "chrom": pl.String,
            "start": pl.UInt32,
            "end": pl.UInt32,
            "classification": pl.String,
            "offset_cpg": pl.Boolean,
        }
    )
    assert _exclude_unquantifiable_offset(df).is_empty()
