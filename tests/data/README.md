# Test data for methylfix

Synthetic reference and VCF fixtures for integration tests. Coordinates are
**0-based half-open** in BED/FASTA indexing notes below; VCF `POS` in
`scenarios.tsv` is **1-based** (standard VCF).

## Layout

```
tests/data/
  ref.fa              # synthetic reference (multiple contigs)
  ref.cpg.bed         # reference CpG coordinates
  scenarios.tsv       # manifest: one row per test variant
  validate_scenarios.py
  vcfs/               # hand-edited VCF files (one per test concern)
```

## Workflow

1. Edit `ref.fa` if a scenario needs new sequence context.
2. Update `ref.cpg.bed` when `CG` dinucleotides change (or run the validator —
  it checks BED against FASTA).
3. Add a row to `scenarios.tsv`.
4. Add the matching record to the named VCF under `vcfs/`.
5. Validate:

```bash
poetry run python tests/data/validate_scenarios.py
```



## External tools

Integration tests index FASTA/VCF files with `samtools` and `bcftools`. Install
both and ensure they are on `PATH` before running integration tests.

## Contigs



### chrHom (48 bp)

Homozygous SNP scenarios: destroy / create / both CpG.


| 1-based pos | Context    | Planned use                        |
| ----------- | ---------- | ---------------------------------- |
| 13          | `CG` (CpG) | hom destroy: `C>T` `1/1`           |
| 25          | `TG`       | hom create: `T>C` `1/1` forms `CG` |
| 37          | `GG`       | reserved for hom destroy+create    |




### chrHet (113 bp)

Standalone heterozygous SNP scenarios (`classification-logic.md` §3).


| 1-based pos | Context | Planned use                       |
| ----------- | ------- | --------------------------------- |
| 13          | `CG`    | existing CpG: `C>T`, `C>A`, `C>G` |
| 27          | `CG`    | second existing CpG patch         |
| 42          | `CCG`   | offset: `C>G` with 5′ `C`         |
| 58          | `ACG`   | existing CpG: `G>` SNPs           |
| 71          | `AGG`   | de novo `ApG`: `A>C`              |
| 86          | `GGA`   | de novo `GpG`: `G>C`              |
| 101         | `TGA`   | de novo `TpG`: `T>C`              |




### chrOffset (27 bp)

Offset heterozygous SNP: SNP `confounding`, CpG classifications independent.
Also drives e2e export tests: the non-confounding existing CpG has `offset_cpg=True`
and is excluded from `core_strict` / `core_relaxed` but kept in `all` and
`shared_ref`.


| 1-based pos | Context | Planned use                                |
| ----------- | ------- | ------------------------------------------ |
| 14          | `CCG`   | existing CpG `C>G`, 5′ flank `C` at pos 13 |




### chrConsecU (14 bp)

Unphased consecutive het scenarios (`consecutive-snps-unphased-dev.md`).

```
ATATAT C A A TATAT
       ^ ^  (1-based pos 7, 8 — adjacent het SNPs)
```



### chrConsecP (15 bp)

Phased consecutive het scenario (`consecutive-snps-plan.md` §1.1).

```
ATAT C A T G A ATAT
     ^ ^ ^ ^ ^       (global 5′ C at pos 5; SNPs at 6–8; global 3′ A at pos 10)
```



### chrSmoke (16 bp)

Minimal contig for a full `run_methylfix` smoke test.


| 1-based pos | Context | Planned use               |
| ----------- | ------- | ------------------------- |
| 7           | `CG`    | simple het or hom variant |




## VCF files (add incrementally)


| File                          | Contig(s)  | When                       |
| ----------------------------- | ---------- | -------------------------- |
| `hom.vcf.gz`                  | chrHom     | hom / `sub_hom` tests      |
| `standalone_het.vcf.gz`       | chrHet     | standalone het tests       |
| `offset_het.vcf.gz`           | chrOffset  | offset classification + e2e BED export |
| `consecutive_unphased.vcf.gz` | chrConsecU | unphased consecutive tests |
| `consecutive_phased.vcf.gz`   | chrConsecP | phased consecutive tests   |
| `integration_smoke.vcf.gz`    | chrSmoke   | end-to-end smoke test      |


