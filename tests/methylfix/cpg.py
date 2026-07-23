"""Functions relating to CpG processing"""

import polars as pl

from .overlap import overlap_cpg_sets

CPG_IMPACT_COLS = [
    "chrom",
    "start",
    "end",
    "classification",
    "de_novo",
    "offset_cpg",
]


def populate_cpg_forming_info(snps: pl.DataFrame) -> pl.DataFrame:
    """Create and populate ``creates_denovo`` and ``offset_cpg`` columns."""
    ref = pl.col("ref").str.to_uppercase()
    alt = pl.col("alt").str.to_uppercase()
    five = pl.col("five_prime").str.to_uppercase()
    three = pl.col("three_prime").str.to_uppercase()
    in_cpg = pl.col("in_cpg").fill_null(False)

    # In a pre-existing CpG: REF/ALT order picks the flank (new CpG is offset)
    in_cpg_case = ((ref == "C") & (alt == "G") & (five == "C")) | (
        (ref == "G") & (alt == "C") & (three == "G")
    )
    # Not in a CpG: ALT may pair with either flank (new CpG, not offset)
    not_in_cpg_case = ((alt == "G") & (five == "C")) | ((alt == "C") & (three == "G"))
    creates_denovo = (
        pl.when(in_cpg).then(in_cpg_case).otherwise(not_in_cpg_case).fill_null(False)
    )
    return snps.with_columns(creates_denovo.alias("creates_denovo")).with_columns(
        (pl.col("creates_denovo") & in_cpg).alias("offset_cpg")
    )


def denovo_cpg_coords(snps: pl.DataFrame) -> pl.DataFrame:
    """Return coordinates of de novo CpGs formed by het (0/1) SNPs"""
    alt = pl.col("alt").str.to_uppercase()
    five = pl.col("five_prime").str.to_uppercase()

    pairs_five = (alt == "G") & (five == "C")  # C at start-1, G(alt) at start

    # For context - `.otherwise()` below effectively handles this
    # three = pl.col("three_prime").str.to_uppercase()
    # pairs_three = (alt == "C") & (three == "G")  # C(alt) at start, G at start+1

    return snps.filter(pl.col("creates_denovo")).with_columns(
        pl.when(pairs_five)
        .then(pl.col("start") - 1)
        .otherwise(pl.col("start"))
        .alias("denovo_start"),
        pl.when(pairs_five)
        .then(pl.col("start") + 1)
        .otherwise(pl.col("start") + 2)
        .alias("denovo_end"),
    )


def reconcile_cpg_annotations(
    cpgs: tuple[pl.DataFrame, pl.DataFrame],
    het: pl.DataFrame,
    het_c: pl.DataFrame,
    chromosomes: list[str],
) -> tuple[pl.DataFrame, ...]:
    """
    Integrate CpG annotation information from different sources into a single
    CpG table.
    """

    # Combine het + het_c impacted CpGs (existing + denovo)
    all_impacted = pl.concat(
        [het.select(CPG_IMPACT_COLS), het_c.drop("group").select(CPG_IMPACT_COLS)]
    )
    denovo_impacted = (
        all_impacted.filter(pl.col("de_novo"))
        .join(cpgs[1], on=["chrom", "start", "end"], how="anti")
        .with_columns(pl.lit(False).alias("hom_created"))
        .select(
            [
                "chrom",
                "start",
                "end",
                "hom_created",
                "classification",
                "de_novo",
                "offset_cpg",
            ]
        )
    )

    # Hom: Get CpGs created/destroyed by 1/1 SNPs (ignore shared)
    shared, hom_destroy, hom_create = overlap_cpg_sets(cpgs[0], cpgs[1])
    hom_create = hom_create.with_columns(pl.lit(True).alias("hom_created"))

    # Add annotation columns to intermediate SNPs
    tmp = (
        cpgs[1]
        .join(
            hom_create,
            on=["chrom", "start", "end"],
            how="left",
        )
        .with_columns(pl.col("hom_created").fill_null(False))
        .join(all_impacted, on=["chrom", "start", "end"], how="left")
        .with_columns(
            pl.col("de_novo").fill_null(False),
            pl.col("classification").fill_null("ignore"),
            pl.col("offset_cpg").fill_null(False),
        )
        .with_columns(
            pl.when(pl.col("hom_created"))
            .then(pl.lit(True))
            .otherwise(pl.col("de_novo"))
            .alias("de_novo")
        )
    )

    # Append de novo CpGs to intermediates + add genotype status
    annotated_cpgs = (
        pl.concat([tmp, denovo_impacted])
        .with_columns(
            pl.col("chrom").cast(pl.Enum(chromosomes)),
            pl.when(pl.col("classification") == "ignore")
            .then(pl.lit("hom"))
            .otherwise(pl.lit("het"))
            .alias("genotype"),
        )
        .sort("chrom", "start")
    )

    return annotated_cpgs, hom_destroy, shared
