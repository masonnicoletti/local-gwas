#!/usr/bin/env bash
# Usage: region.sh CHROM:START-END [OUT]
source "$(dirname "$0")/../lib.sh"

# Extract a region into its own indexed VCF
REGION="${1:?Usage: region.sh CHROM:START-END [OUT]}"
mkdir -p "$OUT_DIR"
OUT="${2:-$OUT_DIR/region_${REGION//[:-]/_}.vcf.gz}"
bcftools view -r "$REGION" -Oz -o "$OUT" "$VCF"
bcftools index -t "$OUT"
echo "wrote $OUT"