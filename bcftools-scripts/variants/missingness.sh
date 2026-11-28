#!/usr/bin/env bash
# Usage: missingness.sh
source "$(dirname "$0")/../lib.sh"

# Records with at least one missing genotype
echo -n "records with any missing genotype: "
bcftools view -H -i 'N_MISSING>0' "$VCF" | wc -l | tr -d ' '