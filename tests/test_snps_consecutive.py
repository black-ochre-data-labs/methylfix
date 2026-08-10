"""Unit tests for consecutive het SNP classification (snps_consecutive.py)."""

import polars as pl
import pytest

from methylfix.snps_consecutive import (
    add_consecutive_metadata,
    build_haplotypes,
    classify_dyad,
    classify_group_phased,
    classify_group_unphased,
    discover_cpgs,
    worst_class,
)


def _unphased_group(rows: list[dict], chrom: str = "chr1") -> pl.DataFrame:
    return pl.DataFrame(
        [
            {
                **r,
                "chrom": chrom,
                "group_phased": False,
                "in_cpg": r.get("in_cpg", False),
            }
            for r in rows
        ]
    ).sort("start")


def _phased_group(rows: list[dict], chrom: str = "chr1") -> pl.DataFrame:
    return pl.DataFrame(
        [
            {
                **r,
                "chrom": chrom,
                "group_phased": True,
                "in_cpg": r.get("in_cpg", False),
            }
            for r in rows
        ]
    ).sort("start")


def _cpg_coords(hits) -> list[tuple[int, int]]:
    return sorted((h.start, h.end) for h in hits)


# --- classify_dyad ---


@pytest.mark.parametrize(
    "dyad, expected",
    [
        ("TG", "confounding"),
        ("CC", "confounding"),
        ("CT", "confounding"),
        ("CA", "confounding"),
        ("CG", "non-confounding"),
        ("AG", "non-confounding"),
        ("GC", "non-confounding"),
    ],
)
def test_classify_dyad(dyad, expected):
    """Opposite-haplotype dyad maps to confounding or non-confounding."""
    assert classify_dyad(dyad) == expected


def test_classify_dyad_case_insensitive():
    """Dyad classification treats lowercase input as uppercase."""
    assert classify_dyad("tg") == "confounding"


def test_classify_dyad_invalid_length():
    """Non–2-base dyads raise ValueError."""
    with pytest.raises(ValueError, match="Expected 2-base dyad"):
        classify_dyad("CGT")


# --- worst_class ---


@pytest.mark.parametrize(
    "classes, expected",
    [
        ((), "ignore"),
        (("ignore",), "ignore"),
        (("non-confounding", "ignore"), "non-confounding"),
        (("ambiguous", "non-confounding"), "ambiguous"),
        (("confounding", "ambiguous"), "confounding"),
    ],
)
def test_worst_class(classes, expected):
    """Picks the highest-severity class from a list (for SNPs touching multiple CpGs)."""
    assert worst_class(*classes) == expected


# --- add_consecutive_metadata ---


def test_add_consecutive_metadata():
    """Adds row_idx, group_size, and group_phased per consecutive SNP group."""
    snps = pl.DataFrame(
        {
            "group": [1, 1, 2],
            "start": [20, 10, 5],
            "phased": [True, True, False],
        }
    )
    out = add_consecutive_metadata(snps)
    assert out.sort("start")["row_idx"].to_list() == [1, 1, 2]
    assert out.filter(pl.col("group") == 1)["group_size"][0] == 2
    assert out.filter(pl.col("group") == 1)["group_phased"][0] is True
    assert out.filter(pl.col("group") == 2)["group_phased"][0] is False


def test_add_consecutive_metadata_requires_group_column():
    """Raises if the input DataFrame has no 'group' column."""
    with pytest.raises(ValueError, match="group"):
        add_consecutive_metadata(pl.DataFrame({"start": [1]}))


# --- classify_group_unphased ---


def test_unphased_snp_snp_ambiguous():
    """Adjacent SNPs may form CG but phase is unknown → ambiguous."""
    group = _unphased_group(
        [
            {
                "start": 10,
                "ref": "C",
                "alt": "T",
                "five_prime": "A",
                "three_prime": "A",
            },
            {
                "start": 11,
                "ref": "A",
                "alt": "G",
                "five_prime": "A",
                "three_prime": "A",
            },
        ]
    )
    snp_classes, hits, edits = classify_group_unphased(group)
    assert snp_classes == {10: "ambiguous", 11: "ambiguous"}
    assert edits == {10: "N", 11: "N"}
    assert len(hits) == 1
    assert hits[0].classification == "ambiguous"
    assert _cpg_coords(hits) == [(10, 12)]


def test_unphased_global_flank_confounding():
    """Invariant 5′ C + het forming CG → classified via opposite dinuc (CT > confounding)."""
    group = _unphased_group(
        [
            {
                "start": 10,
                "ref": "T",
                "alt": "G",
                "five_prime": "C",
                "three_prime": "A",
            },
        ]
    )
    snp_classes, hits, edits = classify_group_unphased(group)
    assert snp_classes == {10: "confounding"}
    assert edits == {10: "N"}
    assert hits[0].classification == "confounding"
    assert _cpg_coords(hits) == [(9, 11)]


def test_unphased_global_flank_non_confounding():
    """Variant: fixed 3′ G + het with C → opposite AG → non-confounding."""
    group = _unphased_group(
        [
            {
                "start": 10,
                "ref": "A",
                "alt": "C",
                "five_prime": "T",
                "three_prime": "G",
            },
        ]
    )
    snp_classes, hits, edits = classify_group_unphased(group)
    assert snp_classes == {10: "non-confounding"}
    assert edits == {10: "C"}
    assert hits[0].classification == "non-confounding"
    assert _cpg_coords(hits) == [(10, 12)]


def test_unphased_no_cg_possible():
    """Flanks and alleles cannot form CG → all SNPs ignore, no CpG rows."""
    group = _unphased_group(
        [
            {
                "start": 10,
                "ref": "C",
                "alt": "T",
                "five_prime": "A",
                "three_prime": "A",
            },
        ]
    )
    snp_classes, hits, edits = classify_group_unphased(group)
    assert snp_classes == {10: "ignore"}
    assert edits == {10: None}
    assert hits == []


def test_unphased_flank_cpg_overlaps_snp_snp_ambiguous():
    """Resolved flank CpG overlaps ambiguous SNP–SNP dyad → SNP offset confounding."""
    group = _unphased_group(
        [
            {
                "start": 10,
                "ref": "C",
                "alt": "G",
                "five_prime": "C",
                "three_prime": "A",
            },
            {
                "start": 11,
                "ref": "A",
                "alt": "G",
                "five_prime": "A",
                "three_prime": "A",
            },
        ]
    )
    snp_classes, hits, edits = classify_group_unphased(group)
    assert snp_classes == {10: "confounding", 11: "ambiguous"}
    assert edits == {10: "N", 11: "N"}
    assert _cpg_coords(hits) == [(9, 11), (10, 12)]
    assert {h.classification for h in hits} == {"confounding", "ambiguous"}


def test_unphased_three_snp_middle_ambiguous():
    """Middle SNP in a 3-SNP run is ambiguous (touched by two ambiguous dyads)."""
    group = _unphased_group(
        [
            {
                "start": 10,
                "ref": "C",
                "alt": "T",
                "five_prime": "A",
                "three_prime": "C",
            },
            {
                "start": 11,
                "ref": "A",
                "alt": "G",
                "five_prime": "C",
                "three_prime": "C",
            },
            {
                "start": 12,
                "ref": "C",
                "alt": "T",
                "five_prime": "G",
                "three_prime": "A",
            },
        ]
    )
    snp_classes, hits, edits = classify_group_unphased(group)
    assert snp_classes == {10: "ambiguous", 11: "ambiguous", 12: "ignore"}
    assert edits == {10: "N", 11: "N", 12: None}
    assert len(hits) == 1
    assert hits[0].classification == "ambiguous"


def test_unphased_three_snp_overlapping_ambiguous_offset():
    """Overlapping ambiguous dyads at adjacent positions → middle SNP becomes confounding."""
    group = _unphased_group(
        [
            {
                "start": 10,
                "ref": "C",
                "alt": "T",
                "five_prime": "A",
                "three_prime": "A",
            },
            {
                "start": 11,
                "ref": "C",
                "alt": "G",
                "five_prime": "A",
                "three_prime": "A",
            },
            {
                "start": 12,
                "ref": "C",
                "alt": "G",
                "five_prime": "A",
                "three_prime": "A",
            },
        ]
    )
    snp_classes, hits, edits = classify_group_unphased(group)
    assert snp_classes[11] == "confounding"
    assert edits[11] == "N"
    assert _cpg_coords(hits) == [(10, 12), (11, 13)]


def test_unphased_rejects_phased_group():
    """classify_group_unphased raises when group_phased is True."""
    group = _phased_group(
        [
            {
                "start": 10,
                "ref": "C",
                "alt": "T",
                "five_prime": "A",
                "three_prime": "A",
                "GT": "0|1",
            }
        ]
    )
    with pytest.raises(ValueError, match="group_phased=False"):
        classify_group_unphased(group)


# --- classify_group_phased ---


def test_phased_no_cpg_in_haplotypes():
    """Phased group with no CG on either haplotype → all SNPs ignore."""
    group = _phased_group(
        [
            {
                "start": 10,
                "ref": "A",
                "alt": "T",
                "five_prime": "A",
                "three_prime": "A",
                "GT": "0|1",
            },
            {
                "start": 11,
                "ref": "A",
                "alt": "T",
                "five_prime": "A",
                "three_prime": "A",
                "GT": "0|1",
            },
        ]
    )
    snp_classes, hits, edits = classify_group_phased(group)
    assert hits == []
    assert snp_classes == {10: "ignore", 11: "ignore"}
    assert edits == {10: None, 11: None}


def test_phased_confounding_via_opposite_dyad():
    """Phased CpG classified by opposite-haplotype dyad (TG → confounding)."""
    group = _phased_group(
        [
            {
                "start": 10,
                "ref": "C",
                "alt": "T",
                "five_prime": "C",
                "three_prime": "G",
                "GT": "0|1",
            },
        ]
    )
    snp_classes, hits, edits = classify_group_phased(group)
    assert hits[0].classification == "confounding"
    assert hits[0].opposite_dyad == "TG"
    assert snp_classes[10] == "confounding"
    assert edits == {10: "N"}


def test_phased_non_confounding_dph():
    """Phased de novo CpG from DpH context → non-confounding on opposite haplotype."""
    group = _phased_group(
        [
            {
                "start": 10,
                "ref": "A",
                "alt": "C",
                "five_prime": "T",
                "three_prime": "G",
                "GT": "0|1",
            },
        ]
    )
    snp_classes, hits, edits = classify_group_phased(group)
    assert hits[0].classification == "non-confounding"
    assert snp_classes[10] == "non-confounding"
    assert edits == {10: "C"}


def test_phased_stagger_overlap():
    """Phased offset: overlapping CpGs on different haplotypes → SNP confounding."""
    group = _phased_group(
        [
            {
                "start": 10,
                "ref": "C",
                "alt": "G",
                "five_prime": "C",
                "three_prime": "G",
                "GT": "0|1",
            },
        ]
    )
    snp_classes, hits, edits = classify_group_phased(group)
    assert len(hits) == 2
    assert snp_classes[10] == "confounding"


def test_phased_rejects_unphased_group():
    """classify_group_phased raises when group_phased is False."""
    group = _unphased_group(
        [{"start": 10, "ref": "C", "alt": "T", "five_prime": "A", "three_prime": "A"}]
    )
    with pytest.raises(ValueError, match="group_phased=True"):
        classify_group_phased(group)


def test_phased_edit_base_keeps_ref_c_when_alt_is_also_g():
    """CG from C>G + A>G must keep REF C (not write both ALTs as was done previously)."""
    # Testing against a previous bug - ALT would be written even if REF should be
    # kept.
    #   - edit_base must be haplotype-aware: None at C, "G" at A — not {G, G}.
    group = _phased_group(
        [
            {
                "start": 10,
                "ref": "C",
                "alt": "G",
                "five_prime": "T",
                "three_prime": "A",
                "GT": "0|1",
            },
            {
                "start": 11,
                "ref": "A",
                "alt": "G",
                "five_prime": "C",
                "three_prime": "T",
                "GT": "1|0",
            },
        ]
    )
    snp_classes, hits, edits = classify_group_phased(group)
    assert snp_classes == {10: "non-confounding", 11: "non-confounding"}
    assert edits == {10: None, 11: "G"}
    assert len(hits) == 1
    assert hits[0].classification == "non-confounding"


# --- build_haplotypes / discover_cpgs ---


def test_build_haplotypes_phased():
    """Builds haplotype strings and genomic coords from phased GT and flanks."""
    group = _phased_group(
        [
            {
                "start": 10,
                "ref": "A",
                "alt": "C",
                "five_prime": "T",
                "three_prime": "G",
                "GT": "0|1",
            },
        ]
    )
    hap_a, hap_b, coords, chrom = build_haplotypes(group)
    assert chrom == "chr1"
    assert hap_a == "TAG"
    assert hap_b == "TCG"
    assert coords == [9, 10, 11]


def test_discover_cpgs_finds_both_haplotypes():
    """Scans both haplotypes and returns a CpG hit per CG dyad found."""
    hits = discover_cpgs("CGAA", "AACG", [0, 1, 2, 3], "chr1")
    assert len(hits) == 2
    assert {(h.hap, h.start) for h in hits} == {("A", 0), ("B", 2)}


def test_build_haplotypes_requires_phased_gt():
    """build_haplotypes raises if GT is unphased (0/1 not 0|1)."""
    group = _phased_group(
        [
            {
                "start": 10,
                "ref": "C",
                "alt": "T",
                "five_prime": "A",
                "three_prime": "G",
                "GT": "0/1",
            }
        ]
    )
    with pytest.raises(ValueError, match="Expected phased GT"):
        build_haplotypes(group)
