#!/usr/bin/env python3
"""Create haplotypes that will be used to simulate sequence data. Converts variant
TSV to a bgzipped VCF and makes the two haplotype FASTA files."""

from __future__ import annotations

import argparse
import csv
import subprocess
from pathlib import Path


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "-i",
        "--tsv",
        type=Path,
        default=Path(__file__).with_name("variant-scenarios.tsv"),
    )
    p.add_argument(
        "-o",
        "--vcf",
        type=Path,
        default=Path(__file__).with_name("curated.vcf"),
    )
    p.add_argument("-s", "--sample", default="SAMPLE")
    args = p.parse_args()

    with args.tsv.open(newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    rows.sort(key=lambda r: (r["chrom"], int(r["pos"])))

    lines = [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##INFO=<ID=SID,Number=1,Type=String,Description="Scenario ID">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + args.sample,
    ]

    for r in rows:
        chrom = r["chrom"]
        pos = r["pos"]
        ref = r["ref"]
        alt = r["alt"]
        gt = r["gt"]
        sid = r["scenario_id"]
        lines.append(
            f"{chrom}\t{pos}\t{sid}\t{ref}\t{alt}\t60\tPASS\tSID={sid}\tGT\t{gt}"
        )

    args.vcf.write_text("\n".join(lines) + "\n")

    gz = args.vcf.with_suffix(args.vcf.suffix + ".gz")
    with gz.open("wb") as out:
        subprocess.run(
            ["bgzip", "-c", str(args.vcf)],
            stdout=out,
            check=True,
        )
    subprocess.run(["bcftools", "index", "-t", str(gz)], check=True)
    args.vcf.unlink(missing_ok=True)

    # Make haplotypes
    ref = Path(__file__).resolve().parent.parent / "hg38-chr1_1_1000000.fa"
    for i in (1, 2):
        hap = Path(__file__).with_name(f"haplotype_{i}.fa")
        subprocess.run(
            [
                "bcftools",
                "consensus",
                "-f",
                str(ref),
                "-s",
                args.sample,
                "-H",
                str(i),
                "-o",
                str(hap),
                str(gz),
            ],
            check=True,
        )

    # Index CpG positions
    for hap in ["haplotype_1.fa", "haplotype_2.fa"]:
        subprocess.run(["methylfix", "index", "-r", str(hap)], check=True)

if __name__ == "__main__":
    main()
