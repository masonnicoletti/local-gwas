#!/usr/bin/env bash
# Usage: region.sh CHROM:START-END [N]
source "$(dirname "$0")/../lib.sh"

# Variant rows in a region (default head 20)
REGION="${1:?Usage: region.sh CHROM:START-END [N]  (e.g. 22:16050000-16060000)}"
N="${2:-20}"
bcftools view -H -r "$REGION" "$VCF" | cut -f 1-8 | head -n "$N"