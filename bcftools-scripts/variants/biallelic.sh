#!/usr/bin/env bash
# Usage: biallelic_snps.sh
source "$(dirname "$0")/../lib.sh"

# Count biallelic SNPs
echo "Takes a minute..."
bcftools view -H -v snps -m2 -M2 "$VCF" | wc -l | tr -d ' '