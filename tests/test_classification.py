import polars as pl
import pytest

from methylfix.classification import classify_het, classify_het_cpgs
from methylfix.constants import HET_CLASSES

# ---------------------------------------------------------------------------- #
# --- classify_het ---


def _het_row(
    *,
    ref: str,
    alt: str,
    five_prime: str = "A",
    three_prime: str = "G",
    in_cpg: bool | None = False,
    offset_cpg: bool | None = False,
) -> pl.DataFrame:
    """Minimal single-row input for classify_het."""
    return pl.DataFrame(
        {
            "ref": [ref],
            "alt": [alt],
            "five_prime": [five_prime],
            "three_prime": [three_prime],
            "in_cpg": [in_cpg],
            "offset_cpg": [offset_cpg],
        }
    )


def _classify(row: pl.DataFrame) -> str:
    """Run the actual classification code in methylfix"""
    out = classify_het(row)
    return out["classification"][0]


# --- SNP creates offset (offset immediately set to confounding) ---


@pytest.mark.parametrize(
    "ref, alt, five, three, in_cpg",
    [
        ("C", "G", "C", "G", True),  # offset C>G at existing CpG
        (
            "C",
            "A",
            "A",
            "G",
            True,
        ),  # Explicitly testing offset flag (True) even though this scenario is 'non-confounding'
    ],
    ids=["offset_c_g", "offset_overrides_non_confounding"],
)
def test_classify_het_offset_is_confounding(ref, alt, five, three, in_cpg):
    row = _het_row(
        ref=ref,
        alt=alt,
        five_prime=five,
        three_prime=three,
        in_cpg=in_cpg,
        offset_cpg=True,
    )
    assert _classify(row) == "confounding"


def test_classify_het_offset_null_is_false():
    row = _het_row(ref="C", alt="A", in_cpg=True, offset_cpg=None)
    assert _classify(row) == "non-confounding"


# --- Existing CpG (in_cpg=True, offset_cpg=False) ---


@pytest.mark.parametrize(
    "ref, alt, five, three, expected",
    [
        ("C", "T", "A", "G", "confounding"),
        ("C", "A", "A", "G", "non-confounding"),
        ("C", "G", "A", "G", "non-confounding"),
        ("G", "A", "C", "G", "confounding"),
        ("G", "C", "C", "G", "confounding"),
        ("G", "T", "C", "G", "confounding"),
    ],
    ids=[
        "c_to_t",
        "c_to_a",
        "c_to_g_non_offset",
        "g_to_a",
        "g_to_c",
        "g_to_t",
    ],
)
def test_classify_het_existing_cpg(ref, alt, five, three, expected):
    row = _het_row(
        ref=ref,
        alt=alt,
        five_prime=five,
        three_prime=three,
        in_cpg=True,
        offset_cpg=False,
    )
    assert _classify(row) == expected


# --- de novo (in_cpg=False) ---


@pytest.mark.parametrize(
    "ref, alt, five, three, expected",
    [
        ("A", "C", "T", "G", "non-confounding"),  # ApG/CpG
        ("G", "C", "A", "G", "non-confounding"),  # GpG/CpG
        ("T", "C", "A", "G", "confounding"),  # TpG/CpG
        ("A", "G", "C", "T", "confounding"),  # CpH (alt=G, 5'=C)
        ("A", "T", "C", "G", "ignore"),  # ALT not in {C,G}
        ("A", "G", "T", "G", "ignore"),  # ALT=G, 5' != C
        ("A", "C", "C", "A", "ignore"),  # ALT=C, 3' != G
    ],
    ids=[
        "apg",
        "gpg",
        "tpg",
        "cph",
        "alt_not_c_or_g",
        "alt_g_no_c_five_prime",
        "alt_c_no_g_three_prime",
    ],
)
def test_classify_het_denovo(ref, alt, five, three, expected):
    row = _het_row(
        ref=ref,
        alt=alt,
        five_prime=five,
        three_prime=three,
        in_cpg=False,
    )
    assert _classify(row) == expected


# --- plumbing ---


def test_classify_het_case_insensitive():
    row = _het_row(ref="c", alt="t", in_cpg=True)
    assert _classify(row) == "confounding"


def test_classify_het_in_cpg_null_uses_denovo_branch():
    row = _het_row(ref="A", alt="T", in_cpg=None)
    assert _classify(row) == "ignore"


def test_classify_het_adds_classification_column():
    row = _het_row(ref="C", alt="T", in_cpg=True)
    out = classify_het(row)
    assert out.height == 1
    assert "classification" in out.columns
    assert out["classification"].dtype == HET_CLASSES


# --- error path ---


def test_classify_het_raises_on_unmatched_denovo():
    # GpG with 5'=C: not in-CpG, no rule matches
    # NOTE: This combo shouldn't ever happen in methylfix, but want to check code logic
    row = _het_row(ref="G", alt="C", five_prime="C", three_prime="G", in_cpg=False)
    with pytest.raises(ValueError, match="matched no defined branch"):
        classify_het(row)


# ---------------------------------------------------------------------------- #
# --- classify_het_cpgs ---


def _existing_cpg_snp(
    *,
    ref: str,
    alt: str,
    five_prime: str = "A",
    three_prime: str = "G",
    chrom: str = "chr1",
    cpg_start: int = 100,
    cpg_end: int = 102,
    offset_cpg: bool = False,
) -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": [chrom],
            "ref": [ref],
            "alt": [alt],
            "five_prime": [five_prime],
            "three_prime": [three_prime],
            "in_cpg": [True],
            "cpg_start": [cpg_start],
            "cpg_end": [cpg_end],
            "offset_cpg": [offset_cpg],
        }
    )


def _denovo_cpg(
    *,
    ref: str,
    alt: str,
    five_prime: str = "A",
    three_prime: str = "G",
    chrom: str = "chr1",
    denovo_start: int = 200,
    denovo_end: int = 202,
    offset_cpg: bool = False,
) -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": [chrom],
            "ref": [ref],
            "alt": [alt],
            "five_prime": [five_prime],
            "three_prime": [three_prime],
            "denovo_start": [denovo_start],
            "denovo_end": [denovo_end],
            "offset_cpg": [offset_cpg],
        }
    )


def _empty_denovo() -> pl.DataFrame:
    return pl.DataFrame(
        schema={
            "chrom": pl.String,
            "ref": pl.String,
            "alt": pl.String,
            "five_prime": pl.String,
            "three_prime": pl.String,
            "denovo_start": pl.Int64,
            "denovo_end": pl.Int64,
            "offset_cpg": pl.Boolean,
        }
    )


def _empty_snps() -> pl.DataFrame:
    return pl.DataFrame(
        schema={
            "chrom": pl.String,
            "ref": pl.String,
            "alt": pl.String,
            "five_prime": pl.String,
            "three_prime": pl.String,
            "in_cpg": pl.Boolean,
            "cpg_start": pl.Int64,
            "cpg_end": pl.Int64,
            "offset_cpg": pl.Boolean,
        }
    )


@pytest.mark.parametrize(
    "ref, alt, five, three, expected, offset_cpg",
    [
        ("C", "T", "A", "G", "confounding", False),
        ("C", "A", "A", "G", "non-confounding", False),
        ("C", "G", "A", "G", "non-confounding", False),
        ("C", "G", "C", "G", "non-confounding", True),  # offset C>G, 5′C
        ("G", "A", "C", "G", "confounding", False),
        ("G", "C", "C", "G", "confounding", False),
        ("G", "T", "C", "G", "confounding", False),
    ],
    ids=[
        "c_to_t",
        "c_to_a",
        "c_to_g_non_offset",
        "c_to_g_offset_flank",
        "g_to_a",
        "g_to_c",
        "g_to_t",
    ],
)
def test_classify_het_cpgs_existing_cpg(ref, alt, five, three, expected, offset_cpg):
    snps = _existing_cpg_snp(
        ref=ref, alt=alt, five_prime=five, three_prime=three, offset_cpg=offset_cpg
    )
    out = classify_het_cpgs(snps, _empty_denovo())
    assert out.height == 1
    assert out["classification"][0] == expected
    assert out["de_novo"][0] is False
    assert out["offset_cpg"][0] is offset_cpg
    assert out["start"][0] == 100
    assert out["end"][0] == 102


@pytest.mark.parametrize(
    "ref, alt, five, three, expected",
    [
        ("A", "C", "T", "G", "non-confounding"),  # ApG
        ("G", "C", "A", "G", "non-confounding"),  # GpG
        ("T", "C", "A", "G", "confounding"),  # TpG
        ("A", "G", "C", "T", "confounding"),  # CpH
    ],
    ids=["apg", "gpg", "tpg", "cph"],
)
def test_classify_het_cpgs_denovo(ref, alt, five, three, expected):
    denovo = _denovo_cpg(ref=ref, alt=alt, five_prime=five, three_prime=three)
    out = classify_het_cpgs(_empty_snps(), denovo)
    assert out.height == 1
    assert out["classification"][0] == expected
    assert out["de_novo"][0] is True


def test_classify_het_cpgs_ignores_non_cpg_snps():
    snps = _existing_cpg_snp(ref="A", alt="C").with_columns(
        pl.lit(False).alias("in_cpg")
    )
    denovo = _denovo_cpg(ref="T", alt="C", five_prime="A", three_prime="G")
    out = classify_het_cpgs(snps, denovo)
    assert out.height == 1
    assert out["de_novo"][0] is True


def test_classify_het_cpgs_combines_existing_and_denovo():
    snps = _existing_cpg_snp(ref="C", alt="T", cpg_start=100)
    denovo = _denovo_cpg(ref="A", alt="C", denovo_start=200)
    out = classify_het_cpgs(snps, denovo)
    assert out.height == 2
    assert out.sort("start")["classification"].to_list() == [
        "confounding",
        "non-confounding",
    ]
    assert out.sort("start")["de_novo"].to_list() == [False, True]


def test_classify_het_cpgs_case_insensitive():
    snps = _existing_cpg_snp(ref="c", alt="t")
    out = classify_het_cpgs(snps, _empty_denovo())
    assert out["classification"][0] == "confounding"


def test_classify_het_cpgs_raises_on_unmatched_denovo():
    denovo = _denovo_cpg(ref="A", alt="T", five_prime="C", three_prime="G")
    with pytest.raises(ValueError, match="matched no defined branch"):
        classify_het_cpgs(_empty_snps(), denovo)
