"""Process scripts for SNP classes"""

from pathlib import Path

import polars as pl
from loguru import logger

from .classification import classify_het, classify_het_cpgs
from .constants import CONSEC_CPG_HIT_SCHEMA, CONSEC_SNP_CLASS_SCHEMA, HET_CLASSES
from .cpg import denovo_cpg_coords, populate_cpg_forming_info
from .overlap import snps_in_cpg
from .seq_context import add_flanking
from .snps_consecutive import (
    add_consecutive_metadata,
    classify_group_phased,
    classify_group_unphased,
    offset_cpg_coords,
)


def process_hom(snps: pl.DataFrame, cpgs: tuple[pl.DataFrame, pl.DataFrame]):
    """All processing of homozygous SNPs"""

    # Establish which hom-SNPs destroy CpGs in reference/create CpGs in intermediate
    # sample genome
    snp_dest_cpg, snp_create_cpg = [
        (snps_in_cpg(snps, i).filter(pl.col("in_cpg")).drop(["cpg_start", "cpg_end"]))
        for i in [cpgs[0], cpgs[1]]
    ]

    # SNPs that both destroy and create CpGs - 'in_cpg` == True in respective intersections
    snp_dest_create_cpg = snp_dest_cpg.join(
        snp_create_cpg, on=snp_dest_cpg.columns, how="inner"
    )

    # Drop shared from respective sets - they'll get own their annotation below
    snp_dest_cpg, snp_create_cpg = [
        i.join(snp_dest_create_cpg, on=snps.columns, how="anti")
        for i in [snp_dest_cpg, snp_create_cpg]
    ]

    # Label SNPs based on their CpG creating/destroying capability
    snp_dest_cpg = snp_dest_cpg.with_columns(pl.lit("destroy").alias("impact"))
    snp_create_cpg = snp_create_cpg.with_columns(pl.lit("create").alias("impact"))
    snp_dest_create_cpg = snp_dest_create_cpg.with_columns(
        pl.lit("both").alias("impact")
    )

    # Combine together
    long_df = pl.concat([snp_dest_cpg, snp_create_cpg, snp_dest_create_cpg])

    logger.info("[process_hom] OK")

    # Adding impact column back to 'hom' SNPs object.
    return snps.join(
        long_df, on=snps.columns, how="left", maintain_order="left"
    ).with_columns(pl.col("impact").fill_null("none"))


def process_het(
    snps: pl.DataFrame, reference: Path, cpgs: tuple[pl.DataFrame, pl.DataFrame]
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Entrypoint to procesing heterozygous SNPs. Returns Tuple[snps, cpgs]"""
    # Get bases 5'/3' to SNPs
    snps_flank = add_flanking(snps, reference)

    # Hets in/out of 'intermediate' CpGs
    snps = snps_in_cpg(snps_flank, cpgs[1])

    # Label SNPs with their ability to form de novo CpGs
    snps = populate_cpg_forming_info(snps)

    # Classify het SNPs
    snps = classify_het(snps)

    # Get location of de novo CpGs formed by het SNPs
    denovo_cpg_df = denovo_cpg_coords(snps)

    # Integrates pre-existing CpGs impacted by SNPs and de novo CpGs formed by
    # SNPs into a single dataframe with classifications
    anno_het_cpgs_df = classify_het_cpgs(snps, denovo_cpg_df)

    logger.info("[process_het] OK")

    return snps, anno_het_cpgs_df


def process_consecutive_het(
    snps: pl.DataFrame, reference: Path, cpgs: tuple[pl.DataFrame, pl.DataFrame]
):
    """Classify consecutive SNPs."""
    snps = add_flanking(snps, reference)
    snps = add_consecutive_metadata(snps)
    snps = snps_in_cpg(snps, cpgs[1], consecutive=True)

    snp_class_rows: list[dict] = []
    cpg_hit_rows: list[dict] = []

    for group_id, group in snps.partition_by("group", as_dict=True).items():
        group_id = group_id[0]

        if group["group_phased"][0]:
            snp_classes, hits, edits = classify_group_phased(group)
        else:
            snp_classes, hits, edits = classify_group_unphased(group)

        for pos, cls in snp_classes.items():
            snp_class_rows.append(
                {
                    "group": group_id,
                    "start": pos,
                    "classification": cls,
                    "edit_base": edits[pos],
                }
            )

        offset_keys = offset_cpg_coords(hits)
        for hit in hits:
            cpg_hit_rows.append(
                {
                    "group": group_id,
                    "chrom": hit.chrom,
                    "start": hit.start,
                    "end": hit.end,
                    "classification": hit.classification,
                    "offset_cpg": (hit.start, hit.end) in offset_keys,
                }
            )

    snp_classes_df = pl.DataFrame(snp_class_rows, schema=CONSEC_SNP_CLASS_SCHEMA)

    if cpg_hit_rows:
        cpg_out = (
            pl.DataFrame(
                cpg_hit_rows,
                schema={
                    "group": pl.UInt32,
                    "chrom": pl.String,
                    "start": pl.UInt32,
                    "end": pl.UInt32,
                    "classification": pl.String,
                    "offset_cpg": pl.Boolean,
                },
            )
            .join(
                cpgs[1].with_columns(pl.lit(True).alias("_existing")),
                on=["chrom", "start", "end"],
                how="left",
            )
            .with_columns(pl.col("_existing").is_null().alias("de_novo"))
            .drop("_existing")
            .with_columns(pl.col("classification").cast(HET_CLASSES))
        )
    else:
        cpg_out = pl.DataFrame(schema=CONSEC_CPG_HIT_SCHEMA)

    snp_out = snps.join(snp_classes_df, on=["group", "start"], how="left").with_columns(
        pl.col("classification").cast(HET_CLASSES)
    )

    logger.info("[process_consecutive_het] OK")
    return snp_out, cpg_out
