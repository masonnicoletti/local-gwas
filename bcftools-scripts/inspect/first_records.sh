#!/usr/bin/env bash
# Usage: first_records.sh [N]
source "$(dirname "$0")/../lib.sh"

# Show the first N variant rows (default 5) including the 9 fixed columns plus 3 samples
N="${1:-5}"
bcftools view -H "$VCF" | head -n "$N" | cut -f 1-12