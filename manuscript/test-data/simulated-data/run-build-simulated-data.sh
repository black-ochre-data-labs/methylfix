#!/usr/bin/env bash

# Build a simulated read dataset. All files to run this script exist in this
# directory (or the parent directory).

# 1. build dataset
python3 build-vcf-and-haplotypes.py -i variant-scenarios.tsv

# 2. simulate reads
for i in {1..2}; do
    art_modern \
        --id "hap${i}" \
        --mode wgs \
        --lc pe \
        --i-file "haplotype_${i}.fa" \
        --i-fcov 15 \
        --pe_frag_dist_mean 500 \
        --pe_frag_dist_std_dev 70 \
        --o-sam "haplotype_${i}.sam"
done

# 3. modify simulated reads
for i in {1..2}; do
    python3 beta-modification-simulated-data.py \
        --hap "${i}" \
        --sam "haplotype_${i}.sam" \
        --cpg-bed "haplotype_${i}.cpg.bed" \
        --beta-table cpg-beta-table.csv \
        --out-r1 "haplotype_${i}_R1.fastq" \
        --out-r2 "haplotype_${i}_R2.fastq"
done

# 4. Aggregate hap1/2 FASTQ files
cat haplotype_?_R1.fastq.gz > test_R1.fastq.gz
cat haplotype_?_R2.fastq.gz > test_R2.fastq.gz

# cleanup
if [ -z "$1" ]; then
    rm -v haplotype_?_R?.fastq.gz
    rm -v haplotype_?.fa*
    # rm -v haplotype_?.bed
    # rm -v haplotype_?.sam
fi

