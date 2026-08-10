"""Functions involved in getting sequence context around SNPs"""

from pathlib import Path

import numpy as np
import polars as pl
from loguru import logger
from pyfaidx import Fasta


def _gather(arr: np.ndarray, idx: np.ndarray) -> list[str | None]:
    n = arr.size
    ok = (idx >= 0) & (idx < n)
    codes = np.zeros(idx.shape, dtype=np.uint8)
    codes[ok] = arr[idx[ok]]  # vectorized lookup
    chars = list(bytes(codes).decode("latin-1"))
    return [c if k else None for c, k in zip(chars, ok)]


def add_flanking(snps: pl.DataFrame, mod_ref_file: Path) -> pl.DataFrame:
    """Get genotypes of bases flanking SNPs."""
    if snps.is_empty():
        return snps

    ref = Fasta(str(mod_ref_file))
    out = []
    for (chrom,), sub in snps.group_by(["chrom"]):
        arr = np.frombuffer(str(ref[chrom]).encode("ascii"), dtype=np.uint8)
        pos = sub.get_column("start").to_numpy()
        out.append(
            sub.with_columns(
                pl.Series("five_prime", _gather(arr, pos - 1), dtype=pl.String),
                pl.Series("three_prime", _gather(arr, pos + 1), dtype=pl.String),
            )
        )

    out_df = pl.concat(out)
    out_df.config_meta.set(coordinate_system_zero_based=True)

    logger.info("[add_flanking]: OK")
    return out_df
