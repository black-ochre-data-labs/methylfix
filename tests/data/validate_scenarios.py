"""Validate test manifest against reference FASTA and VCF files."""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import polars as pl
import polars_bio as pb
from pyfaidx import Fasta

from methylfix.io import vcf_to_polars

DATA_DIR = Path(__file__).resolve().parent
REF_FASTA = DATA_DIR / "ref.fa"
CPG_BED = DATA_DIR / "ref.cpg.bed"
MANIFEST = DATA_DIR / "scenarios.tsv"
VCFS_DIR = DATA_DIR / "vcfs"

# Same sample name as tests/test_hom.py
FIXTURE_SAMPLE = "SAMPLE"

MANIFEST_COLUMNS = (
    "scenario_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "gt",
    "vcf_file",
    "notes",
)


def load_fasta(path: Path) -> Fasta:
    if not path.exists():
        raise FileNotFoundError(f"Reference FASTA not found: {path}")
    return Fasta(str(path))


def read_manifest(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        raise FileNotFoundError(f"Manifest not found: {path}")

    with path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            return []
        missing = [c for c in MANIFEST_COLUMNS if c not in reader.fieldnames]
        if missing:
            raise ValueError(f"Manifest missing columns: {missing}")
        return list(reader)


def normalize_gt(gt: str) -> str:
    """Match vcf_to_polars GT normalization (| → /)."""
    return gt.strip().replace("|", "/")


def vcf_chromosomes(path: Path) -> list[str]:
    lf = pb.scan_vcf(str(path))
    contigs = pb.get_metadata(lf)["header"]["contigs"]
    return [c["id"] for c in contigs]


def load_vcf_for_validation(path: Path) -> pl.DataFrame:
    """
    Load a fixture VCF the same way methylfix does:
    0-based coordinates, single-base SNP filter, normalized GT.
    """
    return vcf_to_polars(
        vcf=str(path),
        sample=FIXTURE_SAMPLE,
        chromosomes=vcf_chromosomes(path),
    )


def parse_vcf_records(path: Path) -> pl.DataFrame:
    """Load VCF records via polars-bio (supports .vcf and .vcf.gz)."""
    return load_vcf_for_validation(path)


def vcf_has_manifest_row(vcf_df: pl.DataFrame, row: dict[str, str]) -> bool:
    chrom = row["chrom"].strip()
    pos = int(row["pos"])
    ref_base = row["ref"].strip().upper()
    alt_base = row["alt"].strip().upper()
    gt = normalize_gt(row["gt"])

    return (
        vcf_df.filter(
            (pl.col("chrom") == chrom)
            & (pl.col("start") == pos - 1)  # manifest pos is 1-based VCF POS
            & (pl.col("ref").str.to_uppercase() == ref_base)
            & (pl.col("alt").str.to_uppercase() == alt_base)
            & (pl.col("_gt_norm") == gt)
        ).height
        > 0
    )


def expected_cpg_bed_rows(fasta: Fasta) -> list[tuple[str, int, int]]:
    rows: list[tuple[str, int, int]] = []
    for chrom in fasta.keys():
        seq = str(fasta[chrom]).upper()
        for i in range(len(seq) - 1):
            if seq[i : i + 2] == "CG":
                rows.append((chrom, i, i + 2))
    return rows


def read_cpg_bed(path: Path) -> list[tuple[str, int, int]]:
    rows: list[tuple[str, int, int]] = []
    with path.open() as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            chrom, start, end = line.split("\t")
            rows.append((chrom, int(start), int(end)))
    return rows


def validate_cpg_bed(fasta: Fasta, bed_path: Path) -> list[str]:
    errors: list[str] = []
    expected = expected_cpg_bed_rows(fasta)
    actual = read_cpg_bed(bed_path)
    if expected != actual:
        errors.append(
            "ref.cpg.bed does not match CG dinucleotides in ref.fa\n"
            f"  expected: {expected}\n"
            f"  actual:   {actual}"
        )
    return errors


def validate_manifest(
    manifest_path: Path = MANIFEST,
    ref_path: Path = REF_FASTA,
    vcfs_dir: Path = VCFS_DIR,
    cpg_bed_path: Path = CPG_BED,
) -> list[str]:
    errors: list[str] = []
    fasta = load_fasta(ref_path)
    rows = read_manifest(manifest_path)

    if cpg_bed_path.exists():
        errors.extend(validate_cpg_bed(fasta, cpg_bed_path))

    seen_ids: set[str] = set()
    vcf_cache: dict[str, pl.DataFrame] = {}

    for row in rows:
        scenario_id = row["scenario_id"].strip()
        if not scenario_id:
            errors.append("Manifest row with empty scenario_id")
            continue
        if scenario_id in seen_ids:
            errors.append(f"Duplicate scenario_id: {scenario_id}")
        seen_ids.add(scenario_id)

        chrom = row["chrom"].strip()
        if chrom not in fasta:
            errors.append(f"{scenario_id}: chrom {chrom!r} not in reference")
            continue

        try:
            pos = int(row["pos"])
        except ValueError:
            errors.append(f"{scenario_id}: invalid pos {row['pos']!r}")
            continue

        if pos < 1:
            errors.append(f"{scenario_id}: pos must be 1-based VCF coordinate")
            continue

        ref_base = row["ref"].strip().upper()
        alt_base = row["alt"].strip().upper()
        gt = row["gt"].strip()
        vcf_file = row["vcf_file"].strip()

        try:
            fasta_ref = str(fasta[chrom][pos - 1]).upper()
        except IndexError:
            errors.append(f"{scenario_id}: pos {pos} out of range on {chrom}")
            continue

        if fasta_ref != ref_base:
            errors.append(
                f"{scenario_id}: REF mismatch at {chrom}:{pos} "
                f"(fasta={fasta_ref!r}, manifest={ref_base!r})"
            )

        vcf_path = vcfs_dir / vcf_file
        if not vcf_path.exists():
            errors.append(f"{scenario_id}: VCF not found: {vcf_path}")
            continue

        if vcf_file not in vcf_cache:
            try:
                vcf_cache[vcf_file] = parse_vcf_records(vcf_path)
            except Exception as exc:
                errors.append(f"{scenario_id}: failed to read {vcf_file}: {exc}")
                continue

        if not vcf_has_manifest_row(vcf_cache[vcf_file], row):
            errors.append(
                f"{scenario_id}: no matching record in {vcf_file} "
                f"for {chrom}:{pos} {ref_base}>{alt_base} GT={gt}"
            )

    return errors


def main() -> int:
    errors = validate_manifest()
    if errors:
        print("Manifest validation failed:", file=sys.stderr)
        for err in errors:
            print(f"  - {err}", file=sys.stderr)
        return 1

    print("Manifest validation OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
