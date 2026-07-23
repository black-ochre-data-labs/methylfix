# methylfix

Personalise a reference genome for CpG methylation analysis using sample variants.

Short-read methylation assays (WGBS/EM-seq) typically convert unmethylated cytosines to
thymines. Along the reference genome, CpG positions covered by reads containing
`CG` dinucleotides are viewed as methylated, while `TG` containing reads are
unmethylated. 

Most reference CpGs are invariant, though some are impacted by genetic variation.
For example

- CpGs can exist in the reference but not a sample
- CpGs can exist in a sample but not the reference
- CpGs can be heterozygous, with the alternate hapltoype containing a 'confounding'
genotype

The last point reflects situations where the genotype mimics methylation e.g. `C>T`
SNP, and is indistinguishable from sequence conversion.
 
`methylfix` takes a reference FASTA and sample VCF, classifies variant–CpG interactions, 
and produces a modified reference with confounding positions masked (`N`), in
addition to BED/TSV annotation files of quantifiable CpGs.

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