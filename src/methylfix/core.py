"""'Pipeline' commands used by ``methylfix``."""

from pathlib import Path

from loguru import logger

from .cpg import reconcile_cpg_annotations
from .io import (
    check_input_files,
    check_reference,
    find_cpgs,
    format_chromosomes,
    load_cpg_bed,
    load_reference,
    load_vcf,
    sub_het,
    sub_hom,
    write_results,
)
from .snps import partition_variants
from .snps_process import process_consecutive_het, process_het, process_hom
from .summary import print_run_summary


def run_index(ref: Path):
    """Find CpG dinucleotides in a reference genome"""
    check_reference(ref)
    ref_file = load_reference(ref)
    chromosomes = list(ref_file.keys())  # taking all sequences

    bed_file = ref.with_suffix(".cpg.bed")
    if bed_file.exists():
        logger.warning(f"CpG BED already exists: {ref.name}")
    find_cpgs(ref, chromosomes)


def run_methylfix(
    ref: Path,
    vcf: Path,
    chrom: str | None,
    chrom_file: Path | None,
    sample: str | None,
    prefix: str,
    outdir: Path,
):
    """Methylfix pipeline"""
    check_input_files(ref, vcf, sample, prefix, outdir)

    ref_file = load_reference(ref)
    chrom_list = format_chromosomes(ref_file, vcf, chrom_file, chrom)

    cpg_df = load_cpg_bed(ref, chrom_list)
    vcf_df = load_vcf(vcf=vcf, sample=sample, chromosomes=chrom_list)

    hom, het, het_c = partition_variants(vcf_df)

    # Hom into reference
    mod_ref_file = outdir / f"{prefix}_{ref.name.split('.')[0]}.fa"
    sub_hom(ref=ref_file, snps=hom, chromosomes=chrom_list, dest=mod_ref_file)

    # Intermediate CpGs (Hom subbed in)
    cpg_int_df = find_cpgs(mod_ref_file, chrom_list, export=False)
    cpgs_df = (cpg_df, cpg_int_df)

    # Homozygous variants
    hom = process_hom(hom, cpgs_df)

    # Heterozygous variants
    het, het_cpgs_classified = process_het(het, mod_ref_file, cpgs_df)
    het_c, het_c_cpgs_classified = process_consecutive_het(het_c, mod_ref_file, cpgs_df)

    # Reconcile CpGs (destroyed_cpgs are 'lost' relative to reference)
    #   - returns: tuple(annotated_cpgs, destroyed_cpgs, shared_cpgs)
    cpgs = reconcile_cpg_annotations(
        cpgs_df, het_cpgs_classified, het_c_cpgs_classified, chrom_list
    )

    # Create final output files - modified FASTA + TSV/BED exports
    sub_het(mod_ref_file, het, het_c, chrom_list)
    write_results(cpgs, prefix, outdir)

    print_run_summary(
        vcf_df,
        cpg_df,
        hom,
        het,
        het_c,
        cpgs[0],
        cpgs[1],
        # vcf_records_total=vcf_records_total,  # optional
    )
