"""Tests for CpG helper functions in cpg.py."""

import polars as pl
import pytest

from methylfix.classification import classify_het
from methylfix.cpg import denovo_cpg_coords, populate_cpg_forming_info


def _snp_row(
    *,
    ref: str,
    alt: str,
    five_prime: str = "A",
    three_prime: str = "G",
    in_cpg: bool | None = False,
    start: int = 50,
    chrom: str = "chr1",
) -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": [chrom],
            "start": [start],
            "ref": [ref],
            "alt": [alt],
            "five_prime": [five_prime],
            "three_prime": [three_prime],
            "in_cpg": [in_cpg],
        }
    )


def _populate(row: pl.DataFrame) -> pl.DataFrame:
    return populate_cpg_forming_info(row)


# --- populate_cpg_forming_info: existing CpG ---


@pytest.mark.parametrize(
    "ref, alt, five, three, creates_denovo, offset_cpg",
    [
        ("C", "G", "C", "G", True, True),  # C>G offset, 5' = C
        ("G", "C", "A", "G", True, True),  # G>C offset, 3' = G
        ("C", "A", "A", "G", False, False),
        ("C", "G", "A", "G", False, False),  # C>G but 5' != C
        ("G", "C", "A", "A", False, False),  # G>C but 3' != G
        ("C", "T", "A", "G", False, False),
        ("G", "A", "C", "G", False, False),
    ],
    ids=[
        "c_to_g_offset",
        "g_to_c_offset",
        "c_to_a",
        "c_to_g_non_offset",
        "g_to_c_non_offset",
        "c_to_t",
        "g_to_a",
    ],
)
def test_populate_cpg_forming_info_existing_cpg(
    ref, alt, five, three, creates_denovo, offset_cpg
):
    row = _snp_row(ref=ref, alt=alt, five_prime=five, three_prime=three, in_cpg=True)
    out = _populate(row)
    assert out["creates_denovo"][0] is creates_denovo
    assert out["offset_cpg"][0] is offset_cpg


# --- populate_cpg_forming_info: de novo ---


@pytest.mark.parametrize(
    "ref, alt, five, three, creates_denovo",
    [
        ("A", "G", "C", "T", True),  # CpH
        ("A", "C", "T", "G", True),  # ApG
        ("T", "C", "A", "G", True),  # TpG
        ("A", "T", "C", "G", False),
        ("A", "G", "T", "G", False),
        ("A", "C", "C", "A", False),
    ],
    ids=["cph", "apg", "tpg", "alt_not_c_or_g", "alt_g_no_c_five", "alt_c_no_g_three"],
)
def test_populate_cpg_forming_info_denovo(ref, alt, five, three, creates_denovo):
    row = _snp_row(ref=ref, alt=alt, five_prime=five, three_prime=three, in_cpg=False)
    out = _populate(row)
    assert out["creates_denovo"][0] is creates_denovo
    assert out["offset_cpg"][0] is False


def test_populate_cpg_forming_info_denovo_never_sets_offset():
    row = _snp_row(ref="A", alt="G", five_prime="C", three_prime="T", in_cpg=False)
    out = _populate(row)
    assert out["creates_denovo"][0] is True
    assert out["offset_cpg"][0] is False


def test_populate_cpg_forming_info_in_cpg_null_uses_denovo_rules():
    row = _snp_row(ref="A", alt="C", five_prime="T", three_prime="G", in_cpg=None)
    out = _populate(row)
    assert out["creates_denovo"][0] is True
    assert out["offset_cpg"][0] is False


def test_populate_cpg_forming_info_case_insensitive():
    row = _snp_row(ref="c", alt="g", five_prime="c", three_prime="g", in_cpg=True)
    out = _populate(row)
    assert out["creates_denovo"][0] is True
    assert out["offset_cpg"][0] is True


# --- denovo_cpg_coords ---


def test_denovo_cpg_coords_alt_g_five_c():
    """alt=G, 5'=C: dyad at start-1 (half-open end start+1)."""
    row = _populate(
        _snp_row(ref="A", alt="G", five_prime="C", three_prime="T", start=50)
    )
    out = denovo_cpg_coords(row)
    assert out.height == 1
    assert out["denovo_start"][0] == 49
    assert out["denovo_end"][0] == 51


def test_denovo_cpg_coords_alt_c_three_g():
    """alt=C, 3'=G: dyad at start (half-open end start+2)."""
    row = _populate(
        _snp_row(ref="A", alt="C", five_prime="T", three_prime="G", start=50)
    )
    out = denovo_cpg_coords(row)
    assert out.height == 1
    assert out["denovo_start"][0] == 50
    assert out["denovo_end"][0] == 52


def test_denovo_cpg_coords_filters_non_forming():
    row = _populate(
        _snp_row(ref="C", alt="T", five_prime="A", three_prime="G", in_cpg=True)
    )
    assert denovo_cpg_coords(row).is_empty()


def test_denovo_cpg_coords_offset_c_to_g():
    row = _populate(
        _snp_row(
            ref="C", alt="G", five_prime="C", three_prime="G", in_cpg=True, start=50
        )
    )
    out = denovo_cpg_coords(row)
    assert out.height == 1
    assert out["denovo_start"][0] == 49
    assert out["denovo_end"][0] == 51


def test_denovo_cpg_coords_offset_g_to_c():
    row = _populate(
        _snp_row(
            ref="G", alt="C", five_prime="A", three_prime="G", in_cpg=True, start=50
        )
    )
    out = denovo_cpg_coords(row)
    assert out.height == 1
    assert out["denovo_start"][0] == 50
    assert out["denovo_end"][0] == 52


# --- wire to classify_het ---


@pytest.mark.parametrize(
    "ref, alt, five, three, in_cpg, expected",
    [
        ("C", "G", "C", "G", True, "confounding"),
        ("G", "C", "A", "G", True, "confounding"),  # G>C offset SNP
        ("C", "G", "A", "G", True, "non-confounding"),
        ("A", "C", "T", "G", False, "non-confounding"),
    ],
    ids=["offset_c_to_g", "offset_g_to_c", "in_cpg_non_offset", "denovo_apg"],
)
def test_populate_then_classify_het(ref, alt, five, three, in_cpg, expected):
    snps = _populate(
        _snp_row(ref=ref, alt=alt, five_prime=five, three_prime=three, in_cpg=in_cpg)
    )
    out = classify_het(snps)
    assert out["classification"][0] == expected
