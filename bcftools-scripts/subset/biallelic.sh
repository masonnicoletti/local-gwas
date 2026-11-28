#!/usr/bin/env bash
# Usage: biallelic_snps.sh [OUT]
source "$(dirname "$0")/../lib.sh"

# Write a bgzipped VCF containing only biallelic SNPs
mkdir -p "$OUT_DIR"
OUT="${1:-$OUT_DIR/biallelic_snps.vcf.gz}"
bcftools view -v snps -m2 -M2 -Oz -o "$OUT" "$VCF"
bcftools index -t "$OUT"
echo "wrote $OUT"