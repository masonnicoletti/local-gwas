#!/usr/bin/env bash
# Usage: density.sh
source "$(dirname "$0")/../lib.sh"

# Variants per megabase
bcftools query -f '%POS\n' "$VCF" \
  | awk '{ c[int($1 / 1000000)]++ } END { for (m in c) print m, c[m] }' \
  | sort -n