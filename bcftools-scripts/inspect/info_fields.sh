#!/usr/bin/env bash
# Usage: info_fields.sh
source "$(dirname "$0")/../lib.sh"

# List what each INFO, FORMAT, and FILTER field means
bcftools view -h "$VCF" | grep -E '^##(INFO|FORMAT|FILTER)='