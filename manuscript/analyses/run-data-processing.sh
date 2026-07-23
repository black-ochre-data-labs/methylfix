#!/usr/bin/env bash

# Run ... analyses using simulated data. Purpose of each analysis is as follows.
#   Analysis 1: Default analysis. No genotype modification. Illustrate quantification
#               issues at known 'confounding'/problematic SNPs/genotypes.
#
#   Analysis 2: Intermediate methylfix. Data is aligned to a default reference
#               genome, but quantification is performed against a modified reference
#               genome that has identical coodinates. Illustrate that quantification
#               improves just by using a modified reference without need to remap
#
#   Analysis 3: Full pipeline: Modified reference genome is created, simulated data
#               is aligned to this modified reference and quantification is
#               performed. Should produce the most accurate results, specifically
#               in relation to where reads map.

REF="../test-data/hg38-chr1_1_1000000.fa"

VCF="../test-data/simulated-data/curated.vcf.gz"

R1="../test-data/simulated-data/test_R1.fastq.gz"
R2="../test-data/simulated-data/test_R2.fastq.gz"

HERE="$PWD"

# Functions
fn_die() {
    local msg="$1"
    echo "$msg"; exit 1
}

fn_msg() {
    echo -e "${1}"
}

fn_cleanup_dir() {
    local pth="$1"

    if [ -d "$pth" ]; then
        fn_msg "\t[fn_cleanup_dir] Removing $1"
        rm -r "$pth"
    fi
}

fn_cleanup_ref() {
    local file="$1"
    fn_msg "[fn_cleanup_ref] Unlinking $1"
    rm ./$file*
}

fd_dir_setup() {
    local pth="$1"
    fn_cleanup_dir "$pth"
    mkdir -p "./$pth"
    cd "$pth" || exit 1
}

fn_bwameth_idx() {
    local ref="$1"
    fn_msg "\t[fn_bwameth_idx] Running"
    bwameth index-mem2 "$ref" 2> 'bwameth-index-mem2.log'
}

fn_configure_aln_idx() {
    local ref="$1"
    fn_msg "\t[fn_configure_aln_idx] Running"
    ln -s "${ref}" . 
    ln -s "${ref}.fai" .
    
    if [[ -f "${ref}.bwameth.c2t" ]]; then
        ln -s -t . "${ref}"*bwameth.c2t*
    fi
}

fn_align() {
    # Align reads (r1/r2) to given reference genome (ref). Writes a sorted
    # bam file with informative prefix (out).
    local ref="$1"
    local r1="$2"
    local r2="$3"
    local out="$4"
    fn_msg "\t[fn_align]: Running"

    bwameth \
        --threads 4 \
        --reference "$ref" \
        "../$r1" "../$r2" 2> 'bwameth.log' |
    samtools sort -u |
    samtools view -bh -o "${out}"

    samtools index "${out}"
}

fn_methyldackel() {
    # Quantify methylation given a reference genome (ref) and BAM file (bam).
    # Outputs a gzipped bedGraph file.
    local ref="$1"
    local bam="$2"
    local pre="$3"
    fn_msg "\t[fn_methyldackel]: Running"
    if [[ -z "$pre" ]]; then
        methyldackel extract -@ 4 --mergeContext "$ref" "$bam"
    else 
        methyldackel extract -@ 4 --mergeContext -o "./$pre" "$ref" "$bam"
    fi
    # bgzip "${out}_CpG.bedGraph"
}

fn_methylfix() {
    local ref="$1"
    local vcf="$2"
    local outdir="$3"
    local prefix="$4"
    fn_msg "\t[fn_methylfix]: Running"
    methylfix index -r "$ref"
    methylfix run -r "$ref" -i "$vcf" -o "$outdir" -p "$prefix" -c chr1
}


# Analysis 1: Default
fn_msg "Analysis 1: No modification"
fd_dir_setup 'analysis_1'
fn_bwameth_idx "../$REF" || fn_die "[fn_bwameth_idx] FAILED" 
fn_configure_aln_idx "../$REF" || fn_die "[fn_configure_aln_idx] FAILED"
fn_align "hg38-chr1_1_1000000.fa" "$R1" "$R2" 'a1.bam' || fn_die "[fn_align] FAILED"
fn_methyldackel "hg38-chr1_1_1000000.fa" "a1.bam" || fn_die "[fn_methyldackel] FAILED"
fn_cleanup_ref "hg38-chr1_1_1000000.fa"
fn_msg "\n"

cd "$HERE" || exit 1

# Analysis 2: Modified reference for quantification using Hg38 alignment (from analysis_1)
fn_msg "Analysis 2: Modified reference, Hg38 aligned reads"
fd_dir_setup 'analysis_2'
fn_methylfix "../$REF" "../$VCF" "mf_tmp" "a2" || fn_die "[fn_methylfix] FAILED"
fn_configure_aln_idx "mf_tmp/a2_hg38-chr1_1_1000000.fa" || fn_die "[fn_configure_aln_idx] FAILED"
fn_methyldackel "a2_hg38-chr1_1_1000000.fa" "../analysis_1/a1.bam" "a2" || fn_die "[fn_methyldackel] FAILED"

cd "$HERE" || exit 1

# Analysis 3: Modified reference for alignment and quantification
# 3.1 Methylfix
fn_msg "Analysis 3: Modified reference & alignments"
fd_dir_setup 'analysis_3'
fn_bwameth_idx "../analysis_2/mf_tmp/a2_hg38-chr1_1_1000000.fa" || fn_die "[fn_bwameth_idx] FAILED" 
fn_configure_aln_idx "../analysis_2/mf_tmp/a2_hg38-chr1_1_1000000.fa" || fn_die "[fn_configure_aln_idx] FAILED"
fn_align "a2_hg38-chr1_1_1000000.fa" "$R1" "$R2" 'a3.bam' || fn_die "[fn_align] FAILED"
fn_methyldackel "a2_hg38-chr1_1_1000000.fa" "a3.bam" || fn_die "[fn_methyldackel] FAILED"
fn_cleanup_ref "a2_hg38-chr1_1_1000000.fa"

cd "$HERE" || exit 1

# # Analysis 4: ...?