#!/usr/bin/env python3
"""Modify simulated reads to reflect 'known' methylation rates.
"""

from __future__ import annotations

import argparse
import csv
import re
import subprocess
from pathlib import Path

import numpy as np

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

def revcomp(seq: str) -> str:
    """Reverse-complement a DNA sequence."""
    return seq.translate(_COMP)[::-1]

def load_cpg_starts(bed: Path) -> set[int]:
    """0-based starts of CpG C bases from methylfix .cpg.bed."""
    starts: set[int] = set()
    with bed.open() as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            _, start, _ = line.split("\t")[:3]
            starts.add(int(start))
    return starts


def load_beta_overrides(path: Path, hap: int) -> dict[int, float]:
    """Map 0-based CpG start → β for the given haplotype (skips NA / absent)."""
    col = f"beta_hap{hap}"
    present_col = f"present_hap{hap}"
    out: dict[int, float] = {}
    with path.open(newline="") as file:
        for row in csv.DictReader(file):
            if row[present_col] != "True":
                continue
            val = row[col]
            if val.upper() == "NA" or val == "":
                continue
            out[int(row["start"])] = float(val)
    return out


def convert_seq(
    seq: str,
    pos_1based: int,
    cigar: str,
    cpg_starts: set[int],
    beta_override: dict[int, float],
    default_beta: float,
    ch_convert: float,
    rng: np.random.Generator,
    is_reverse: bool,
) -> str:
    """
    Apply bisulfite/EM-seq conversion.

    SAM POS is 1-based, while cpg_starts / beta_override use 0-based.

    Forward strand: C>T (Watson cytosines).
    Reverse strand: G>A in reference-forward SEQ (Crick cytosines).
    CpG β is always keyed by the C-start of the CG dinucleotide.
    """
    out = list(seq)
    ref_pos = pos_1based - 1  # make 0-based
    qi = 0

    for n_str, op in CIGAR_RE.findall(cigar):
        n = int(n_str)

        if op in {"M", "=", "X"}:
            for _ in range(n):
                if not is_reverse:
                    # Watson
                    if out[qi] == "C":
                        if ref_pos in cpg_starts:
                            beta = beta_override.get(ref_pos, default_beta)
                            if rng.random() >= beta:
                                out[qi] = "T"
                        elif rng.random() < ch_convert:
                            out[qi] = "T"
                else:
                    # Crick (SEQ is +oriented) - "C" ref_pos == cpg_start + 1
                    if out[qi] == "G":
                        cpg_c = ref_pos - 1
                        if cpg_c in cpg_starts:
                            beta = beta_override.get(cpg_c, default_beta)
                            if rng.random() >= beta:
                                out[qi] = "A"
                        elif rng.random() < ch_convert:
                            out[qi] = "A"
                qi += 1
                ref_pos += 1

        elif op in {"I", "S"}:
            # no ref coord; treat as CH on the sequenced strand
            for _ in range(n):
                if not is_reverse:
                    if out[qi] == "C" and rng.random() < ch_convert:
                        out[qi] = "T"
                else:
                    if out[qi] == "G" and rng.random() < ch_convert:
                        out[qi] = "A"
                qi += 1

        elif op in {"D", "N"}:
            ref_pos += n
        elif op in {"H", "P"}:
            pass
        else:
            raise ValueError(f"Unsupported CIGAR op: {op}")

    if qi != len(seq):
        raise ValueError(
            f"CIGAR/SEQ length mismatch: consumed {qi} bases, SEQ len {len(seq)}"
        )
    return "".join(out)


def iter_sam(path: Path):
    with path.open() as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                continue
            (
                qname,
                flag_s,
                _rname,
                pos_s,
                _mapq,
                cigar,
                _rnext,
                _pnext,
                _tlen,
                seq,
                qual,
            ) = fields[:11]
            yield qname, int(flag_s), int(pos_s), cigar, seq, qual


def main() -> None:
    here = Path(__file__).resolve().parent

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hap", type=int, choices=(1, 2), required=True)
    p.add_argument("--sam", type=Path, required=True, help="Ground-truth SAM")
    p.add_argument("--cpg-bed", type=Path, required=True)
    p.add_argument("--beta-table", type=Path, default=here / "cpg-beta-table.csv")
    p.add_argument("--out-r1", type=Path, required=True)
    p.add_argument("--out-r2", type=Path, required=True)
    p.add_argument("--default-beta", type=float, default=0.7)
    p.add_argument("--ch-convert", type=float, default=0.99)
    p.add_argument("--seed", type=int, default=123)
    args = p.parse_args()

    seed = args.seed + args.hap # Same provided seed, offset by haplotype.
    rng = np.random.default_rng(seed)
    cpg_starts = load_cpg_starts(args.cpg_bed)
    beta_override = load_beta_overrides(args.beta_table, args.hap)
    n1 = n2 = 0
    with args.out_r1.open("w") as r1, args.out_r2.open("w") as r2:
        for qname, flag, pos, cigar, seq, qual in iter_sam(args.sam):
            if flag & 0x4:  # unmapped
                continue

            conv = convert_seq(
                seq,
                pos,
                cigar,
                cpg_starts,
                beta_override,
                args.default_beta,
                args.ch_convert,
                rng,
                is_reverse=bool(flag & 0x10),
            )

            # SAM SEQ is ref-forward; FASTQ needs as-sequenced
            if flag & 0x10:
                conv = revcomp(conv)
                qual = qual[::-1]

            if flag & 0x40:  # R1
                r1.write(f"@{qname}/1\n{conv}\n+\n{qual}\n")
                n1 += 1
            elif flag & 0x80:  # R2
                r2.write(f"@{qname}/2\n{conv}\n+\n{qual}\n")
                n2 += 1

    for fq in (args.out_r1, args.out_r2):
        subprocess.run(["bgzip", "-f", str(fq)], check=True)

    print(f"hap{args.hap}: wrote {n1} R1 → {args.out_r1}.gz; {n2} R2 → {args.out_r2}.gz")

if __name__ == "__main__":
    main()
