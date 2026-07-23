"""Functions responsible for SNP and CpG classification"""

import polars as pl
from loguru import logger

from .constants import HET_CLASSES


def classify_het(snps: pl.DataFrame) -> pl.DataFrame:
    """Classify heterozygous (0/1, 0|1) SNPs"""
    ref = pl.col("ref").str.to_uppercase()
    alt = pl.col("alt").str.to_uppercase()
    five = pl.col("five_prime").str.to_uppercase()
    three = pl.col("three_prime").str.to_uppercase()
    offset = pl.col("offset_cpg").fill_null(False)

    # in_cpg = True (non-offset; offset is handled up front as confounding).
    # Identical to `existing_class` in annotate_cpgs by design.
    in_cpg_class = (
        pl.when(ref == "G")
        .then(pl.lit("confounding"))
        .when((ref == "C") & (alt == "T"))
        .then(pl.lit("confounding"))
        .when((ref == "C") & alt.is_in(["A", "G"]))
        .then(pl.lit("non-confounding"))
        .otherwise(pl.lit("check"))
    )

    # in_cpg = False (de novo)
    denovo_class = (
        pl.when(~alt.is_in(["C", "G"]))
        .then(pl.lit("ignore"))
        .when((alt == "G") & (five != "C"))
        .then(pl.lit("ignore"))
        .when((alt == "C") & (three != "G"))
        .then(pl.lit("ignore"))
        .when((alt == "G") & (five == "C"))
        .then(pl.lit("confounding"))
        .when(ref == "T")
        .then(pl.lit("confounding"))
        .when((ref == "A") | ((ref == "G") & (five != "C")))
        .then(pl.lit("non-confounding"))
        .otherwise(pl.lit("check"))
    )

    out = snps.with_columns(
        pl.when(offset)
        .then(pl.lit("confounding"))
        .when(pl.col("in_cpg").fill_null(False))
        .then(in_cpg_class)
        .otherwise(denovo_class)
        .cast(HET_CLASSES)
        .alias("classification")
    )

    bad = out.filter(pl.col("classification") == "check")
    if bad.height:
        raise ValueError(f"{bad.height} het SNP(s) matched no defined branch:\n{bad}")

    logger.info("[classify_het] OK")
    return out


def classify_het_cpgs(snps: pl.DataFrame, denovo: pl.DataFrame) -> pl.DataFrame:
    """Assign classifications to CpGs impacted by heterozygous SNPs (existing + denovo)."""
    ref = pl.col("ref").str.to_uppercase()
    alt = pl.col("alt").str.to_uppercase()
    five = pl.col("five_prime").str.to_uppercase()
    three = pl.col("three_prime").str.to_uppercase()

    # For CpGs that exist in intermediate CpG set (i.e. `in_cpg = True`)
    existing_class = (
        pl.when(ref == "G")
        .then(pl.lit("confounding"))
        .when((ref == "C") & (alt == "T"))
        .then(pl.lit("confounding"))
        .when((ref == "C") & alt.is_in(["A", "G"]))
        .then(pl.lit("non-confounding"))
        .otherwise(pl.lit("check"))
    )

    # For CpGs formed by a SNP that were not in existing CpG set
    denovo_class = (
        pl.when((alt == "G") & (five == "C"))
        .then(pl.lit("confounding"))
        .when((alt == "C") & (three == "G") & (ref == "T"))
        .then(pl.lit("confounding"))
        .when((alt == "C") & (three == "G"))
        .then(pl.lit("non-confounding"))
        .otherwise(pl.lit("check"))
    )

    # Apply filters above
    existing = snps.filter(pl.col("in_cpg")).select(
        "chrom",
        pl.col("cpg_start").cast(pl.UInt32).alias("start"),
        pl.col("cpg_end").cast(pl.UInt32).alias("end"),
        existing_class.cast(HET_CLASSES).alias("classification"),
        pl.lit(False).alias("de_novo"),
        pl.col("offset_cpg").fill_null(False),
    )

    formed = denovo.select(
        "chrom",
        pl.col("denovo_start").cast(pl.UInt32).alias("start"),
        pl.col("denovo_end").cast(pl.UInt32).alias("end"),
        denovo_class.cast(HET_CLASSES).alias("classification"),
        pl.lit(True).alias("de_novo"),
        pl.col("offset_cpg").fill_null(False),
    )

    out = pl.concat([existing, formed]).sort("chrom", "start", "end")
    bad = out.filter(pl.col("classification") == "check")

    if bad.height:
        raise ValueError(f"{bad.height} CpG(s) matched no defined branch:\n{bad}")

    logger.info("[annotate_het_cpgs] OK")
    return out


def classify_snps(snps: pl.DataFrame, source: str):
    """Entrypoint for classifying SNPs"""

    if source == "het":
        return classify_het(snps)
    if source == "consecutive":
        return pl.DataFrame()
    else:
        raise Exception("Huh?")
