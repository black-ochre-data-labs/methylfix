import os
import subprocess
from pathlib import Path

import numpy as np
import polars as pl
import polars_bio as pb
from loguru import logger
from pyfaidx import Fasta

from .constants import MASK_TO_N


def check_file(file: Path):
    """File exists and size > 0b?"""
    if not file.exists():
        raise FileNotFoundError(f"File not found {file}")

    if not file.stat().st_size > 0:
        raise RuntimeError(f"File is empty {file}")


def check_outdir(directory: Path):
    """Create output directory if it doesn't already exist."""
    directory.mkdir(parents=True, exist_ok=True)


def check_vcf_idx(file: Path):
    """Check VCF file has an accompanying index file."""
    file_index = (Path(str(file) + ext) for ext in (".tbi", ".csi"))
    if not any(p.exists() for p in file_index):
        raise FileNotFoundError(f"No index for {file}")


def check_cpg_bed(file: Path):
    """Check CpG BED file exists in same directory as reference FASTA."""
    bed_file = file.with_suffix(".cpg.bed")
    check_file(bed_file)


def check_reference(file: Path):
    """Check reference FASTA exists and is not empty."""
    check_file(file)


def check_mod_ref(ref: Fasta, prefix: str, outdir: Path):
    """
    Prepare modified reference FASTA.
    """
    fref = Path(ref.filename)
    fmod = outdir / f"{prefix}_{fref.name.split('.')[0]}.fa"
    fmodgz = fmod.with_suffix(".fa.gz")

    if fmod.exists() or fmodgz.exists():
        logger.warning("[check_mod_ref] Modified reference already exists")


def sample_exists(vcf, sample):
    """Check if ``sample`` is in the VCF file."""
    lf = pb.scan_vcf(str(vcf))
    samples = pb.get_metadata(lf)["header"]["sample_names"]

    if sample not in samples:
        raise RuntimeError(f"Sample {sample} not in VCF file.")


def check_vcf(file: Path, sample: str | None):
    """
    Check VCF file exists and contains sample of interest.
    """
    check_file(file)
    check_vcf_idx(file)

    if sample is not None:
        sample_exists(file, sample)


def check_input_files(
    ref: Path, vcf: Path, sample: str | None, prefix: str, outdir: Path
):
    """Wraps file checks."""
    check_outdir(outdir)
    check_cpg_bed(ref)
    check_reference(ref)
    check_vcf(vcf, sample)
    check_mod_ref(Fasta(ref), prefix, outdir)
    logger.info("[check_input_files] OK")


def dedup_chromosome_list(contigs: list[str]) -> list[str]:
    """Remove duplicate chromosome identifiers."""
    seen: set[str] = set()
    ordered: list[str] = []
    for c in contigs:
        if c not in seen:
            seen.add(c)
            ordered.append(c)
    return ordered


def chromosome_string_to_list(chromosomes: str) -> list[str]:
    """Convert comma separated string to list."""
    return dedup_chromosome_list(
        [c.strip() for c in chromosomes.split(",") if c.strip()]
    )


def chromosome_file_to_list(path: Path) -> list[str]:
    """Parse chromosome file. Expects one chromosome per line."""
    lines = path.read_text().splitlines()
    ids: list[str] = []
    for line in lines:
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        ids.append(s)

    return dedup_chromosome_list(ids)


def get_chromosomes_in_vcf(file: Path):
    """Get chromosome identifiers from VCF file."""
    logger.info("\t[get_chromosomes_in_vcf] Using all chromosomes in VCF")
    lf = pb.scan_vcf(str(file))
    ids = pb.get_metadata(lf)["header"]["contigs"]
    ids = [c["id"] for c in ids]

    return dedup_chromosome_list(ids)


def format_chromosomes(
    ref: Fasta, vcf: Path, chromosomes_file: Path | None, chromosomes: str | None
) -> list[str]:
    """Parse chromosome identifiers from CLI. Check chromosome identifiers exist
    in reference genome."""
    if chromosomes_file is not None and chromosomes:
        raise ValueError("Use either --chromosomes or --chromosome-file, not both.")

    if chromosomes_file is not None:
        chroms = chromosome_file_to_list(chromosomes_file)
    elif chromosomes:
        chroms = chromosome_string_to_list(chromosomes)
    else:
        chroms = get_chromosomes_in_vcf(vcf)

    if not chroms:
        raise ValueError("No chromosomes/contigs to process after resolution.")

    ref_ids = set(ref.keys())
    missing = [c for c in chroms if c not in ref_ids]
    if missing:
        logger.warning(
            f"\t[format_chromosomes] {len(missing)} chromosomes in VCF missing from reference genome."
        )
        logger.warning(f"[format_chromosomes] Dropping the {len(missing)} chromosomes")
        chroms = [c for c in chroms if c in ref_ids]

    if not chroms:
        raise ValueError("No chromosomes/contigs to process...")

    return chroms


def load_reference(ref: Path) -> Fasta:
    """Load reference genome as ``Fasta`` object with required chromosomes."""
    ref = Fasta(ref)
    logger.info("[load_reference] OK")
    return ref


def load_cpg_bed(ref: Path, chromosomes: list[str]) -> pl.DataFrame:
    """
    Load CpG BED file.
    """
    bed_file = ref.with_suffix(".cpg.bed")

    bed = (
        pl.scan_csv(
            str(bed_file),
            separator="\t",
            has_header=False,
            new_columns=["chrom", "start", "end"],
        )
        .filter(pl.col("chrom").is_in(chromosomes))
        .collect()
    )

    bed.config_meta.set(coordinate_system_zero_based=True)
    logger.info("[load_cpg_bed] OK")
    return bed


# def count_vcf_records(vcf: Path, chromosomes: list[str]) -> int:
#     """NOTE: Count number of SNPs, but requires parsing VCF again. Too much overhead"""
#     lf = pb.scan_vcf(str(vcf)).filter(pl.col("chrom").is_in(chromosomes))
#     return lf.select(pl.len()).collect().item()


def vcf_to_polars(vcf: str, sample: str | None, chromosomes: list[str]) -> pl.DataFrame:
    scan_kwargs = dict(info_fields=[], format_fields=["GT"])

    if sample is not None:
        scan_kwargs["samples"] = [sample]

    vcf_lazy = pb.scan_vcf(vcf, use_zero_based=True, **scan_kwargs)

    # Chromosome filter first so it can be pushed down to the TBI/CSI index.
    vcf_lazy = vcf_lazy.filter(pl.col("chrom").is_in(chromosomes))

    schema_names = vcf_lazy.collect_schema().names()
    if "GT" not in schema_names and "genotypes" in schema_names:
        # multi-sample file: GT lives in the nested genotypes struct
        vcf_lazy = vcf_lazy.with_columns(
            pl.col("genotypes").struct.field("GT").alias("GT")
        )

    return (
        vcf_lazy.filter(
            (pl.col("ref").str.len_chars() == 1)
            & (pl.col("alt").str.len_chars() == 1)
            & pl.col("ref").is_in(["A", "C", "G", "T"])
            & pl.col("alt").is_in(["A", "C", "G", "T"])
        )
        .with_columns(
            pl.col("GT").str.contains(r"\|").alias("phased"),
            pl.col("GT").str.replace_all(r"\|", "/").alias("_gt_norm"),
        )
        # Selecting only columns we need. Avoids issues where qual == null
        # and stuffs up later joins
        .select(
            "chrom",
            "start",
            "end",
            "ref",
            "alt",
            "GT",
            "phased",
            "_gt_norm",
        )
        .collect()
    )


def load_vcf(vcf, sample: str | None, chromosomes: list[str]) -> pl.DataFrame:
    """Load user provided VCF file."""
    dat = vcf_to_polars(vcf=str(vcf), chromosomes=chromosomes, sample=sample)
    logger.info("[load_vcf] OK")
    return dat


def copy_fasta(src: Path, dest: Path, chromosomes: list[str]):
    """Copy reference FASTA to output directory. Subsets for chromosomes
    in the process using ``samtools faidx``."""
    with open(dest, "w") as fout:
        subprocess.run(
            ["samtools", "faidx", str(src), *chromosomes],
            stdout=fout,
            check=True,
        )
    subprocess.run(["samtools", "faidx", str(dest)], check=True)


def _wrap_bytes(arr: np.ndarray, width: int) -> bytes:
    """Insert a newline every ``width`` bytes (vectorized)."""
    n = arr.size
    full = n // width
    chunks: list[bytes] = []
    if full:
        rows = arr[: full * width].reshape(full, width)
        newline = np.full((full, 1), 0x0A, dtype=np.uint8)  # b"\n"
        chunks.append(np.hstack([rows, newline]).tobytes())

    rest = arr[full * width :]
    if rest.size:
        chunks.append(rest.tobytes() + b"\n")

    return b"".join(chunks)


def sub_hom(
    ref: Fasta,
    snps: pl.DataFrame,
    chromosomes: list[str],
    dest: Path,
    line_width: int = 60,
    check_ref: bool = True,
):
    """
    Write a new reference FASTA containing only ``chromosomes``, with homozygous
    SNPs from ``snps`` substituted in.

    Assumes single-base SNPs on 0-based coordinates (i.e. the DataFrame came from
    ``scan_vcf(..., use_zero_based=True)``), so the sequence length never changes
    and edits are a simple scatter assignment.
    """

    # Bulk-extract edits per chromosome from polars (positions + ALT/REF byte codes).
    edits: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for (chrom,), sub in snps.group_by(["chrom"]):
        pos = sub.get_column("start").to_numpy()
        alt = np.frombuffer(
            "".join(sub.get_column("alt").to_list()).encode("ascii"), dtype=np.uint8
        )
        ref_b = np.frombuffer(
            "".join(sub.get_column("ref").to_list()).encode("ascii"), dtype=np.uint8
        )
        edits[chrom] = (pos, alt, ref_b)

    with open(dest, "wb") as out:
        for chrom in chromosomes:
            # One contiguous read, into a mutable uint8 array.
            arr = np.frombuffer(str(ref[chrom]).encode("ascii"), dtype=np.uint8).copy()

            if chrom in edits:
                pos, alt, ref_b = edits[chrom]

                if check_ref:
                    mismatch = arr[pos] != ref_b
                    if mismatch.any():
                        bad = pos[mismatch][:5].tolist()
                        raise ValueError(
                            f"REF mismatch on {chrom} at positions {bad} "
                            f"(reference base != VCF REF)"
                        )

                arr[pos] = alt  # vectorized scatter substitution

            out.write(f">{chrom}\n".encode("ascii"))
            out.write(_wrap_bytes(arr, line_width))

    logger.info("[sub_hom] OK")


def find_cpgs(ref: Path, chromosomes: list[str], export: bool = True) -> pl.DataFrame:
    """
    Find CpG dinucleotides in a reference FASTA.
    Matching is case-insensitive, so CpGs in soft-masked (lowercase) sequence
    are detected the same as upper-case sequence.
    """
    reference = Fasta(ref)
    cpg_path = ref.with_suffix(".cpg.bed")
    cpg_path.parent.mkdir(parents=True, exist_ok=True)

    chroms: list[str] = []
    starts: list[np.ndarray] = []
    for chrom in chromosomes:
        arr = np.frombuffer(str(reference[chrom]).encode("ascii"), dtype=np.uint8)
        folded = arr | 0x20  # case-insensitive fold for letters
        positions = np.nonzero((folded[:-1] == ord("c")) & (folded[1:] == ord("g")))[0]
        if positions.size:
            chroms.extend([chrom] * positions.size)
            starts.append(positions.astype(np.uint32))

    if not starts:
        raise RuntimeError("Failed to find CpGs")

    cpgs = pl.DataFrame(
        {"chrom": chroms, "start": np.concatenate(starts)},
        schema={"chrom": str, "start": pl.UInt32},
    ).with_columns((pl.col("start") + 2).alias("end"))

    cpgs.config_meta.set(coordinate_system_zero_based=True)

    if export:
        logger.info(f"Writing CpG BED: {cpg_path}")
        cpgs.write_csv(cpg_path, separator="\t", include_header=False)

    logger.info("[find_cpgs] OK")
    return cpgs


def sub_het(
    reference: Path,
    snps_het: pl.DataFrame,
    snps_het_c: pl.DataFrame,
    chromosomes: list[str],
) -> None:
    """
    Substitute heterozygous SNPs (standalone or consecutive) into the reference
    ``modified`` reference genome.
    """
    # Format SNP dataframes to key columns
    col_keys = [
        "chrom",
        "start",
        "end",
        "ref",
        "alt",
        "in_cpg",
        "classification",
        "edit_base",
    ]

    # Need to add 'edit_base' column to standalone hets (only computed for c_hets)
    het = snps_het.select(col_keys[:-1]).with_columns(
        pl.when(pl.col("classification").is_in(list(MASK_TO_N)))
        .then(pl.lit("N"))
        .when(
            (pl.col("classification") == "non-confounding")
            & ~pl.col("in_cpg").fill_null(False)
            & pl.col("alt").str.to_uppercase().is_in(["C", "G"])
        )
        .then(pl.col("alt").str.to_uppercase())
        .otherwise(None)
        .alias("edit_base")
    )

    het_c = snps_het_c.select(col_keys)

    snps = pl.concat([het, het_c]).with_columns(
        pl.col("chrom").cast(pl.Enum(chromosomes))
    )

    to_edit = snps.filter(pl.col("edit_base").is_not_null()).with_columns(
        pl.col("edit_base").alias("new_base")
    )

    if to_edit.is_empty():
        logger.info("[sub_het] No het SNPs to modify")
        return

    edits_by_chrom: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for (chrom,), sub in to_edit.group_by(["chrom"]):
        pos = sub.get_column("start").to_numpy()
        new_b = np.frombuffer(
            "".join(sub.get_column("new_base").to_list()).encode("ascii"),
            dtype=np.uint8,
        )
        ref_b = np.frombuffer(
            "".join(sub.get_column("ref").to_list()).encode("ascii"),
            dtype=np.uint8,
        )
        edits_by_chrom[chrom] = (pos, new_b, ref_b)

    ref = Fasta(str(reference))
    tmp = reference.with_suffix(reference.suffix + ".tmp")
    try:
        with open(tmp, "wb") as out:
            for chrom in ref.keys():
                arr = np.frombuffer(
                    str(ref[chrom]).encode("ascii"), dtype=np.uint8
                ).copy()
                if chrom in edits_by_chrom:
                    pos, new_b, ref_b = edits_by_chrom[chrom]
                    mismatch = arr[pos] != ref_b
                    if mismatch.any():
                        bad = pos[mismatch][:5].tolist()
                        raise ValueError(
                            f"REF mismatch on {chrom} at positions {bad} "
                            f"(reference base != VCF REF)"
                        )
                    arr[pos] = new_b
                out.write(f">{chrom}\n".encode("ascii"))
                out.write(_wrap_bytes(arr, 60))
        ref.close()
        os.replace(tmp, reference)

    except Exception:
        ref.close()
        tmp.unlink(missing_ok=True)
        raise

    subprocess.run(["samtools", "faidx", str(reference)], check=True)
    logger.info("[sub_het] OK")


def write_cpg_tsv(cpgs: tuple[pl.DataFrame, ...], prefix: str, outdir: Path):
    """
    Write TSV file of all CpGs. Zero-based half-open coordinates. Ostensibly a
    BED file with extra columns.
    """
    out = outdir / f"{prefix}.all_cpgs.tsv.gz"
    cpgs[0].write_csv(out, compression="gzip", include_header=True, separator="\t")
    logger.info("\t[write_cpg_tsv] Annotated CpG TSV written.")


def _exclude_unquantifiable_offset(cpgs_df: pl.DataFrame) -> pl.DataFrame:
    """Drop offset CpGs classified non-confounding from quantifiable BED exports."""
    if "offset_cpg" not in cpgs_df.columns:
        return cpgs_df

    return cpgs_df.filter(
        ~(pl.col("offset_cpg") & (pl.col("classification") == "non-confounding"))
    )


def write_bed(cpgs: tuple[pl.DataFrame, ...], prefix: str, outdir: Path):
    """
    Export range of CpG BED files.
        - ``all``: All CpGs.
        - ``core_strict``: Quantifiable CpGs with no het impact (hom only).
        - ``core_relaxed``: Quantifiable CpGs (hom + non-confounding het).
        - ``lost``: CpGs lost in the sample (exist in reference, not intermediate).
        - ``shared_ref``: CpGs shared between reference and sample.
    Offset CpGs classified ``non-confounding`` are excluded from quantifiable
    BEDs only (``core_strict`` / ``core_relaxed``).
    """
    out = outdir / "bed"
    out.mkdir(parents=True, exist_ok=True)

    out_all = out / f"{prefix}.all.bed.gz"
    out_core_s = out / f"{prefix}.core_strict.bed.gz"
    out_core_r = out / f"{prefix}.core_relaxed.bed.gz"
    out_lost = out / f"{prefix}.lost.bed.gz"
    out_shared = out / f"{prefix}.shared_ref.bed.gz"

    col_keys = ["chrom", "start", "end"]
    drop_rows = ["confounding", "ambiguous"]

    annotated = cpgs[0]
    quantifiable = _exclude_unquantifiable_offset(annotated)

    annotated.select(col_keys).write_csv(
        out_all, compression="gzip", include_header=False, separator="\t"
    )

    quantifiable.filter(pl.col("genotype") == "hom").select(col_keys).write_csv(
        out_core_s, compression="gzip", include_header=False, separator="\t"
    )

    quantifiable.filter(~pl.col("classification").is_in(drop_rows)).select(
        col_keys
    ).write_csv(out_core_r, compression="gzip", include_header=False, separator="\t")

    cpgs[1].select(col_keys).write_csv(
        out_lost, compression="gzip", include_header=False, separator="\t"
    )

    cpgs[2].select(col_keys).write_csv(
        out_shared, compression="gzip", include_header=False, separator="\t"
    )

    logger.info("\t[write_bed] BED files written")


def write_results(cpg_dfs: tuple[pl.DataFrame, ...], prefix: str, outdir: Path):
    """Parent export function"""
    write_cpg_tsv(cpg_dfs, prefix, outdir)
    write_bed(cpg_dfs, prefix, outdir)

    logger.info("[write_results] OK")
