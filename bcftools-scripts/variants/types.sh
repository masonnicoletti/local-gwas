#!/usr/bin/env bash
# Usage: types.sh
source "$(dirname "$0")/../lib.sh"

# Count variant records by type
bcftools query -f '%TYPE\n' "$VCF" | sort | uniq -c | sort -rn