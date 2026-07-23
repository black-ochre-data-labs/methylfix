from dataclasses import dataclass

import polars as pl

from .constants import CLASS_SEVERITY, CONFOUNDING_DYADS


def classify_dyad(dyad: str) -> str:
    """Classify a 2-base opposite-haplotype dyad."""
    dyad = dyad.upper()
    if len(dyad) != 2:
        raise ValueError(f"Expected 2-base dyad, got {dyad!r}")
    return "confounding" if dyad in CONFOUNDING_DYADS else "non-confounding"


def worst_class(*classes: str) -> str:
    """Return the most 'worst' classification."""
    if not classes:
        return "ignore"
    return max(classes, key=lambda c: CLASS_SEVERITY[c])


def add_consecutive_metadata(snps: pl.DataFrame) -> pl.DataFrame:
    """Add per-group metadata required for consecutive classification."""
    if "group" not in snps.columns:
        raise ValueError("Expected `group` column on consecutive SNP dataframe")
    return (
        snps.sort(["group", "start"])
        .with_columns(
            pl.len().over("group").alias("group_size"),
            pl.col("phased").all().over("group").alias("group_phased"),
        )
        .with_columns(
            pl.col("start")
            .rank("ordinal")
            .over("group")
            .cast(pl.UInt32)
            .alias("row_idx")
        )
    )


@dataclass(frozen=True)
class CpgHit:
    chrom: str
    start: int  # 0-based, C position
    end: int  # half-open, past G
    hap: str  # "A" or "B"
    opposite_dyad: str
    classification: str


def offset_cpg_coords(hits: list[CpgHit]) -> set[tuple[int, int]]:
    offset: set[tuple[int, int]] = set()
    for j, ha in enumerate(hits):
        for hb in hits[j + 1 :]:
            if (ha.start, ha.end) == (hb.start, hb.end):
                continue
            if ha.start < hb.end and hb.start < ha.end:
                offset.add((ha.start, ha.end))
                offset.add((hb.start, hb.end))
    return offset


def _phased_alleles(ref: str, alt: str, gt: str) -> tuple[str, str]:
    a0, a1 = gt.split("|")
    alleles = (ref.upper(), alt.upper())
    return alleles[int(a0)], alleles[int(a1)]


def build_haplotypes(group: pl.DataFrame) -> tuple[str, str, list[int], str]:
    """Build phased haplotype strings for one consecutive group."""
    group = group.sort("start")
    chrom = group["chrom"][0]
    five = group["five_prime"][0].upper()
    three = group["three_prime"][-1].upper()
    starts = group["start"].to_list()
    refs = [r.upper() for r in group["ref"].to_list()]
    alts = [a.upper() for a in group["alt"].to_list()]
    hap_a_chars: list[str] = [five]
    hap_b_chars: list[str] = [five]
    coords = [starts[0] - 1]
    for i, (ref, alt) in enumerate(zip(refs, alts)):
        gt = group["GT"][i]
        if "|" not in gt:
            raise ValueError(f"Expected phased GT, got {gt!r}")
        a, b = _phased_alleles(ref, alt, gt)
        hap_a_chars.append(a)
        hap_b_chars.append(b)
        coords.append(starts[i])
    hap_a_chars.append(three)
    hap_b_chars.append(three)
    coords.append(starts[-1] + 1)
    return "".join(hap_a_chars), "".join(hap_b_chars), coords, chrom


def discover_cpgs(
    hap_a: str, hap_b: str, coords: list[int], chrom: str
) -> list[CpgHit]:

    if not (len(hap_a) == len(hap_b) == len(coords)):
        raise ValueError("hap_a, hap_b, and coords must have equal length")

    hits: list[CpgHit] = []
    for hap_label, hap, other in (("A", hap_a, hap_b), ("B", hap_b, hap_a)):
        for i in range(len(hap) - 1):
            if hap[i : i + 2] != "CG":
                continue
            hits.append(
                CpgHit(
                    chrom=chrom,
                    start=coords[i],
                    end=coords[i + 1] + 1,
                    hap=hap_label,
                    opposite_dyad=other[i : i + 2],
                    classification=classify_dyad(other[i : i + 2]),
                )
            )
    return hits


def _cpg_touches_snp(hit: CpgHit, snp_pos: int) -> bool:
    """True if SNP sits on the C or G of this dyad."""
    return snp_pos == hit.start or snp_pos == hit.end - 1


def _stagger_snp_positions(hits: list[CpgHit], snp_positions: list[int]) -> set[int]:
    """SNP positions in overlapping but non-identical cross-haplotype CpG dyads."""
    stagger: set[int] = set()
    a_hits = [h for h in hits if h.hap == "A"]
    b_hits = [h for h in hits if h.hap == "B"]
    for ha in a_hits:
        for hb in b_hits:
            if (ha.start, ha.end) == (hb.start, hb.end):
                continue
            if ha.start < hb.end and hb.start < ha.end:
                lo, hi = max(ha.start, hb.start), min(ha.end, hb.end)
                stagger.update(p for p in snp_positions if lo <= p < hi)
    return stagger


def _classify_from_haplotypes(
    group: pl.DataFrame, hits: list[CpgHit]
) -> dict[int, str]:
    """Derive per-SNP classification from discovered CpG hits."""
    snp_positions = group.sort("start")["start"].to_list()
    if not hits:
        return dict.fromkeys(snp_positions, "ignore")
    stagger = _stagger_snp_positions(hits, snp_positions)
    snp_classes: dict[int, str] = {}
    for pos in snp_positions:
        if pos in stagger:
            snp_classes[pos] = "confounding"
            continue
        touched = [h.classification for h in hits if _cpg_touches_snp(h, pos)]
        snp_classes[pos] = worst_class(*touched) if touched else "ignore"
    return snp_classes


def _evaluate_assignment(
    group: pl.DataFrame,
) -> tuple[dict[int, str], list[CpgHit]]:
    """Run haplotype build + CpG discovery + SNP derivation for one phased group."""
    hap_a, hap_b, coords, chrom = build_haplotypes(group)
    hits = discover_cpgs(hap_a, hap_b, coords, chrom)
    return _classify_from_haplotypes(group, hits), hits


def classify_group_phased(
    group: pl.DataFrame,
) -> tuple[dict[int, str], list[CpgHit]]:
    """Classify one phased consecutive group. Returns (snp_pos → class, cpg hits)."""
    if not group["group_phased"][0]:
        raise ValueError("classify_group_phased requires group_phased=True")
    return _evaluate_assignment(group)


def _record_unphased_cpg(
    chrom: str,
    cpg_by_coord: dict[tuple[int, int], CpgHit],
    snp_touches: dict[int, list[str]],
    c_pos: int,
    cls: str,
    touch: list[int],
) -> None:
    key = (c_pos, c_pos + 2)
    if key in cpg_by_coord:
        return
    cpg_by_coord[key] = CpgHit(
        chrom=chrom,
        start=c_pos,
        end=c_pos + 2,
        hap="",
        opposite_dyad="",
        classification=cls,
    )
    for pos in touch:
        snp_touches[pos].append(cls)


def classify_group_unphased(
    group: pl.DataFrame,
) -> tuple[dict[int, str], list[CpgHit]]:
    """Classify one unphased consecutive group via local dyad evaluation."""
    if group["group_phased"][0]:
        raise ValueError("classify_group_unphased requires group_phased=False")

    group = group.sort("start")
    chrom = group["chrom"][0]
    global_5 = group["five_prime"][0].upper()
    global_3 = group["three_prime"][-1].upper()

    rows = [
        (int(s), r.upper(), a.upper())
        for s, r, a in zip(
            group["start"].to_list(),
            group["ref"].to_list(),
            group["alt"].to_list(),
        )
    ]

    n = len(rows)
    snp_positions = [r[0] for r in rows]
    snp_touches: dict[int, list[str]] = {pos: [] for pos in snp_positions}
    cpg_by_coord: dict[tuple[int, int], CpgHit] = {}

    for i, (pos, ref, alt) in enumerate(rows):
        het = {ref, alt}

        # Left dyad (i-1, i)
        if i == 0:
            if global_5 == "C" and "G" in het:
                other = ref if alt == "G" else alt
                _record_unphased_cpg(
                    chrom,
                    cpg_by_coord,
                    snp_touches,
                    pos - 1,
                    classify_dyad(global_5 + other),
                    [pos],
                )
        else:
            prev_pos, prev_ref, prev_alt = rows[i - 1]
            left = {prev_ref, prev_alt}
            if "C" in left and "G" in het:
                _record_unphased_cpg(
                    chrom,
                    cpg_by_coord,
                    snp_touches,
                    prev_pos,
                    "ambiguous",
                    [prev_pos, pos],
                )

        # Right dyad (i, i+1)
        if i == n - 1:
            if global_3 == "G" and "C" in het:
                other = ref if alt == "C" else alt
                _record_unphased_cpg(
                    chrom,
                    cpg_by_coord,
                    snp_touches,
                    pos,
                    classify_dyad(other + global_3),
                    [pos],
                )
        else:
            next_pos, next_ref, next_alt = rows[i + 1]
            right = {next_ref, next_alt}
            if "C" in het and "G" in right:
                _record_unphased_cpg(
                    chrom,
                    cpg_by_coord,
                    snp_touches,
                    pos,
                    "ambiguous",
                    [pos, next_pos],
                )

    cpg_hits = list(cpg_by_coord.values())

    offset: set[int] = set()
    for j, ha in enumerate(cpg_hits):
        for hb in cpg_hits[j + 1 :]:
            if (ha.start, ha.end) == (hb.start, hb.end):
                continue
            if ha.start < hb.end and hb.start < ha.end:
                lo, hi = max(ha.start, hb.start), min(ha.end, hb.end)
                offset.update(p for p in snp_positions if lo <= p < hi)

    snp_classes: dict[int, str] = {}
    for pos in snp_positions:
        if pos in offset:
            snp_classes[pos] = "confounding"
        elif snp_touches[pos]:
            snp_classes[pos] = worst_class(*snp_touches[pos])
        else:
            snp_classes[pos] = "ignore"

    return snp_classes, cpg_hits
