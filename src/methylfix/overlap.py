"""Any/all functions involved in intersection/overlaps"""

from typing import cast

import polars as pl
from loguru import logger
from polars_bio import overlap


def snps_in_cpg(
    snps: pl.DataFrame,
    cpgs: pl.DataFrame,
    consecutive: bool = False,
):
    """Label which SNPs are ``in`` and ``out`` of CpGs."""
    ovl = (
        cast(pl.DataFrame, overlap(snps, cpgs, output_type="polars.DataFrame"))
        .filter(
            # Filter out bookend overlaps
            ~(
                (pl.col("end_1") == pl.col("start_2"))
                | (pl.col("end_2") == pl.col("start_1"))
            )
        )
        .rename({"start_2": "cpg_start", "end_2": "cpg_end"})
        .drop("chrom_2")
        .rename(lambda nm: nm.replace("_1", ""))
        .with_columns(pl.lit(True).alias("in_cpg"))
    )

    # Add 'in_cpg' column back to 'snps' object
    snps = snps.join(ovl, on=snps.columns, how="left").with_columns(
        pl.col("in_cpg").fill_null(False)
    )

    if consecutive:
        if "group" not in snps.columns:
            raise ValueError("consecutive=True requires `group` column on snps")

        snps = snps.with_columns(
            pl.col("in_cpg").any().over("group").alias("group_touches_cpg")
        )

    logger.info("[snp_in_cpg] OK")
    return snps


def overlap_cpg_sets(a: pl.DataFrame, b: pl.DataFrame) -> tuple[pl.DataFrame, ...]:
    """Find CpG overlaps (and unique CpGs) between two CpG dataframes."""
    # Identical positions
    shared = a.join(b, on=["chrom", "start", "end"], how="inner")

    # In A, not in B
    cpg_a = a.join(
        shared, on=["chrom", "start", "end"], how="anti"
    )  # Destroyed in sample

    # In B, not in A
    cpg_b = b.join(
        shared, on=["chrom", "start", "end"], how="anti"
    )  # Created in sample

    return shared, cpg_a, cpg_b
