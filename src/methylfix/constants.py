"""Constants used throught the software"""

import polars as pl

HET_CLASSES = pl.Enum(
    ["non-confounding", "confounding", "ambiguous", "ignore", "check"]
)

# Opposite-haplotype dyads that confound mCG measurement.
CONFOUNDING_DYADS: frozenset[str] = frozenset({"TG", "CC", "CT", "CA"})

# For SNP classification derivation (worst wins).
CLASS_SEVERITY: dict[str, int] = {
    "ignore": 0,
    "non-confounding": 1,
    "ambiguous": 2,
    "confounding": 3,
}

MASK_TO_N: frozenset[str] = frozenset({"confounding", "ambiguous"})

CONSEC_CPG_HIT_SCHEMA = {
    "group": pl.UInt32,
    "chrom": pl.String,
    "start": pl.UInt32,
    "end": pl.UInt32,
    "classification": HET_CLASSES,
    "de_novo": pl.Boolean,
    "offset_cpg": pl.Boolean,
}
CONSEC_SNP_CLASS_SCHEMA = {
    "group": pl.UInt32,
    "start": pl.UInt32,
    "classification": HET_CLASSES,
    "edit_base": pl.String,
}

CPG_IMPACT_COLS = [
    "chrom",
    "start",
    "end",
    "classification",
    "de_novo",
    "offset_cpg",
]