#!/usr/bin/env bash
# Usage: samples.sh LIST.txt [OUT]
source "$(dirname "$0")/../lib.sh"

# Keep only the samples named in LIST.txt
LIST="${1:?Usage: samples.sh LIST.txt [OUT]}"
mkdir -p "$OUT_DIR"
OUT="${2:-$OUT_DIR/subset_samples.vcf.gz}"
bcftools view -S "$LIST" -Oz -o "$OUT" "$VCF"
bcftools index -t "$OUT"
echo "wrote $OUT"