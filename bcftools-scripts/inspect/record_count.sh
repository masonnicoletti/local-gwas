#!/usr/bin/env bash
# Usage: record_count.sh
source "$(dirname "$0")/../lib.sh"

# Number of variant records
#bcftools index -n "$VCF"

# Fallback to scanning file for variant count
echo "Takes a minute..."
N=$(bcftools index -n "$VCF" 2>/dev/null || echo 0)
if [ "$N" -gt 0 ]; then
  echo "$N"
else
  bcftools view -H "$VCF" | wc -l | tr -d ' '
fi