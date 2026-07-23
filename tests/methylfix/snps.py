import polars as pl
from loguru import logger


def partition_variants(snps: pl.DataFrame):
    # Homozygous ALT -> their own dataframe
    hom_alt = snps.filter(pl.col("_gt_norm") == "1/1").drop("_gt_norm")

    # Heterozygous calls only (0/1 or 1/0)
    het = (
        snps.filter(pl.col("_gt_norm").is_in(["0/1", "1/0"]))
        .sort(["chrom", "start"])
        .with_columns(
            (
                (pl.col("chrom") != pl.col("chrom").shift(1))
                | ((pl.col("start") - pl.col("start").shift(1)) != 1)
            )
            .fill_null(True)
            .alias("_is_break")
        )
        .with_columns(pl.col("_is_break").cum_sum().alias("_run_id"))
        .with_columns(pl.len().over("_run_id").alias("_run_size"))
    )

    # Consecutive hets: runs of >= 2, with a contiguous group id
    het_consecutive = (
        het.filter(pl.col("_run_size") >= 2)
        .with_columns(pl.col("_run_id").rank("dense").alias("group"))
        .drop(["_gt_norm", "_is_break", "_run_id", "_run_size"])
    )

    # 3) Non-consecutive hets: runs of exactly 1 (no adjacent het neighbour)
    het = het.filter(pl.col("_run_size") == 1).drop(
        ["_gt_norm", "_is_break", "_run_id", "_run_size"]
    )

    logger.info("[partition_variants] OK")

    return hom_alt, het, het_consecutive
