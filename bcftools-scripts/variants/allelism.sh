#!/usr/bin/env bash
# Usage: allelism.sh
source "$(dirname "$0")/../lib.sh"

# Biallelic vs multiallelic record counts
# -m/-M set the minimum/maximum number of alleles 
echo "Takes a minute..."
echo -n "biallelic (2 alleles):    "
bcftools view -H -m2 -M2 "$VCF" | wc -l | tr -d ' '
echo -n "multiallelic (3+ alleles): "
bcftools view -H -m3 "$VCF" | wc -l | tr -d ' '