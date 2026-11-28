#!/usr/bin/env bash
# Usage: maf.sh [MIN_MAF] [OUT]
source "$(dirname "$0")/../lib.sh"

# Biallelic SNPs with minor allele frequency >= MIN_MAF (default 0.01)
MIN="${1:-0.01}"
mkdir -p "$OUT_DIR"
OUT="${2:-$OUT_DIR/biallelic_snps_maf$MIN.vcf.gz}"
bcftools view -v snps -m2 -M2 -q "$MIN:minor" -Oz -o "$OUT" "$VCF"
bcftools index -t "$OUT"
echo -n "records kept: "
bcftools index -n "$OUT"