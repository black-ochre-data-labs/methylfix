# methylfix

Personalise a reference genome for CpG methylation analysis using sample variants.

Methylation data distinguish methylated vs unmethylated CpGs by whether a site appears
as `CG` or `TG`. Heterozygous SNPs at or near CpGs can mimic that signal or create
unquantifiable genotypes. methylfix takes a reference FASTA and sample VCF, classifies
variant–CpG interactions, and produces a modified reference with confounding positions
masked (`N`), plus BED/TSV annotations of quantifiable CpGs.

## Requirements

- Python 3.12+
- [samtools](http://www.htslib.org/) on `PATH` (FASTA indexing and het masking)
- Indexed VCF (`.tbi` or `.csi`)

## Install

### Poetry

Recommended approach is to use `poetry` to install the software.

```bash
git clone https://github.com/black-ochre-data-labs/methylfix.git
cd methylfix
poetry install
```

This will install the software into a virtual environment which can be activated
as follows.

```bash
eval $(poetry env activate)
```

### Pip

```bash
git clone https://github.com/black-ochre-data-labs/methylfix.git
cd methylfix
pip install .

# or editable:
pip install -e .
```

## Usage

Index CpG positions in a given reference.

```bash
methylfix index --reference ref.fa
```

Run `methylfix`

```bash
methylfix run \
  --reference ref.fa \
  --vcf sample.vcf.gz \
  --chromosomes chr1,chr2 \
  --outdir results \
  --prefix out_prefix
```

Chromosomes can also be supplied via --chromosomes_file. See methylfix run
--help for all options.


## Outputs

|   File  | Description |
| ------- | ----------- |
| {prefix}_{ref}.fa | Modified reference (hom subs applied; confounding hets masked) |
| {prefix}.all_cpgs.tsv.gz | Annotated CpG table    |
| bed/{prefix}.*.bed.gz | CpG sets: `all`, `core_strict`, `core_relaxed`, `lost`, `shared_ref` |

## Documentation

[Classification logic](docs/classification-logic.md) - How SNPs/CpGs are classified.
[Tests](tests/README.md) - Running test suite

Integration tests also require `bcftools` (VCF indexing in fictures).