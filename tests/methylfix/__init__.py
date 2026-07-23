"""Methylfix"""

from __future__ import annotations

import time
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import click
from loguru import logger

from methylfix.core import run_index, run_methylfix

from .logging import configure_logging

try:
    __version__ = version("methylfix")
except PackageNotFoundError:
    __version__ = "Unknown"


def run_options(func):
    """Options for the methylfix command."""
    options = [
        click.option(
            "-o",
            "--outdir",
            help="Path to output directory (will be created).",
            required=True,
            type=click.Path(path_type=Path),
        ),
        click.option(
            "-p",
            "--prefix",
            help="Prefix for output files.",
            default="methylfix",
            required=False,
        ),
        click.option(
            "-c",
            "--chromosomes",
            help="""Chromosomes to process. Comma separated (optional)""",
            default=None,
            required=False,
        ),
        click.option(
            "-b",
            "--chromosomes_file",
            help="""Chromosomes to process. Chromosome per line (optional)""",
            default=None,
            required=False,
            type=click.Path(path_type=Path),
        ),
    ]
    for option in reversed(options):
        func = option(func)
    return func


def reference_options(func):
    """Groups that require a reference genome."""
    options = [
        click.option(
            "-r",
            "--reference",
            help="Path to reference FASTA",
            required=True,
            type=click.Path(path_type=Path),
        ),
    ]
    for option in reversed(options):
        func = option(func)
    return func


def vcf_options(func):
    """Groups that require a VCF file."""
    options = [
        click.option(
            "-i",
            "--vcf",
            help="Path to VCF file.",
            required=True,
            type=click.Path(path_type=Path),
        ),
        click.option(
            "-s",
            "--sample",
            help="Sample identifier if VCF is multi-sample.",
            required=False,
            type=str,
        ),
        # click.option(
        #     "-t",
        #     "--threads",
        #     help="Number of threads.",
        #     default=1,
        #     show_default=True,
        # ),
    ]
    for option in reversed(options):
        func = option(func)
    return func


@click.group()
@click.help_option("-h", "--help")
@click.version_option(__version__, "-V", "--version")
def main_cli():
    """Methylfix: Create personalized reference genomes for methylation analysis."""
    pass


@main_cli.command()
@reference_options
# @common_options
@click.help_option("-h", "--help")
def index(reference):
    """Index CpG locations"""
    start_time = time.time()

    configure_logging(None)
    run_index(reference)

    end_time = time.time()
    elapsed_time = end_time - start_time
    logger.info(
        f"index: completed in {elapsed_time:.2f} seconds ({elapsed_time / 60:.2f} minutes)"
    )


@main_cli.command()
@reference_options
@vcf_options
@run_options
# @common_options
@click.help_option("-h", "--help")
def run(
    reference,
    chromosomes,
    chromosomes_file,
    vcf,
    sample,
    outdir,
    prefix,
    # threads,
    # lenient,
    # force,
):
    """Run methylfix pipeline."""
    # Configure logging
    start_time = time.time()

    time_str = time.strftime("%Y%m%d-%H%M%S")
    lfile = outdir / f"{prefix}_methylfix_{time_str}.log"
    configure_logging(lfile)

    run_methylfix(reference, vcf, chromosomes, chromosomes_file, sample, prefix, outdir)

    end_time = time.time()
    elapsed_time = end_time - start_time
    logger.info(
        f"methylfix: completed in {elapsed_time:.2f} seconds ({elapsed_time / 60:.2f} minutes)"
    )


def main():
    main_cli()


if __name__ == "__main__":
    main()
