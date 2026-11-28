#!/usr/bin/env bash
# Usage: genotype_counts.sh CHROM:POS
source "$(dirname "$0")/../lib.sh"

# Genotype distribution across all samples at one position
POS="${1:?Usage: genotype_counts.sh CHROM:POS  (e.g. 22:16050075)}"
bcftools query -r "$POS" -f '[%GT\n]' "$VCF" | sort | uniq -c