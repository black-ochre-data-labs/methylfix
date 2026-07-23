"""Run summary reporting."""

from __future__ import annotations

import polars as pl
from loguru import logger

from .io import _exclude_unquantifiable_offset

CLASS_ORDER = ("ignore", "non-confounding", "ambiguous", "confounding")
COL_SELECT = ["chrom", "start", "end", "classification"]

UNQUANTIFIABLE_CLASSES = ("confounding", "ambiguous")


def _class_counts(df: pl.DataFrame, col: str = "classification") -> dict[str, int]:
    counts = dict.fromkeys(CLASS_ORDER, 0)
    if df.is_empty() or col not in df.columns:
        return counts
    for key, n in df[col].value_counts().iter_rows():
        if key in counts:
            counts[key] = n
    return counts


def print_run_summary(
    vcf_df: pl.DataFrame,
    ref_cpgs: pl.DataFrame,
    hom: pl.DataFrame,
    het: pl.DataFrame,
    het_c: pl.DataFrame,
    annotated_cpgs: pl.DataFrame,
    hom_destroy: pl.DataFrame,
    *,
    vcf_records_total: int | None = None,
) -> None:
    """Print SNP and CpG summary for a completed methylfix run."""

    # used_snps = hom.height + het.height + het_c.height
    het_snps = (
        pl.concat([het.select(COL_SELECT), het_c.select(COL_SELECT)], how="vertical")
        if het_c.height
        else het
    )
    snp_classes = _class_counts(het_snps)
    cpg_classes = _class_counts(annotated_cpgs)
    consec_groups = het_c["group"].n_unique() if het_c.height else 0

    quantifiable = annotated_cpgs.filter(
        ~pl.col("classification").is_in(UNQUANTIFIABLE_CLASSES)
    )
    quantifiable_exported = _exclude_unquantifiable_offset(quantifiable)

    lines = [
        "",
        "-------------------- methylfix summary --------------------",
        "",
        "                           SNPs",
        "                   --------------------"
        "\nVariant counts:\n"
        f"  SNPs used:                    {vcf_df.height:,}",
        f"  Homozygous:                   {hom.height:,}",
        f"  Heterozygous (standalone):    {het.height:,}",
        f"  Heterozygous (consecutive):   {het_c.height:,} ({consec_groups:,} groups)",
        "\nClassification (het SNPs):",
    ]
    lines.extend(f"  {label:29s} {snp_classes[label]:,}" for label in CLASS_ORDER)
    lines.extend(
        [
            "\n",
            "                           CpGs",
            "                   --------------------"
            "\nCpG counts:\n"
            f"  Reference:                    {ref_cpgs.height:,}",
            f"  Sample:                       {annotated_cpgs.height:,}",
            f"  Quantifiable:                 {quantifiable.height:,}",
            f"  Quantifiable (exported):      {quantifiable_exported.height:,}",
        ]
    )
    lines.extend(
        [
            "\nDynamics",
            f"  Created (hom):                {annotated_cpgs.filter(pl.col('hom_created')).height:,}",
            f"  Destroyed (hom):              {hom_destroy.height:,}",
            f"  De novo (het):                {annotated_cpgs.filter(pl.col('de_novo') & (pl.col('genotype') == 'het')).height:,}",
            f"  Offset:                       {annotated_cpgs.filter(pl.col('offset_cpg')).height:,}",
            "",
            "Classification:",
        ]
    )
    lines.extend(f"  {label:29s} {cpg_classes[label]:,}" for label in CLASS_ORDER)

    logger.info("\n".join(lines))
