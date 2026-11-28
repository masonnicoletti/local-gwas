#!/usr/bin/env bash
# Usage: record_stats.sh
source "$(dirname "$0")/../lib.sh"

# Run bcftools stats once and save the report
mkdir -p "$OUT_DIR"
bcftools stats "$VCF" > "$OUT_DIR/stats.txt"
echo "wrote $OUT_DIR/stats.txt"