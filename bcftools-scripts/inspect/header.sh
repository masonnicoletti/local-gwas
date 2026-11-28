#!/usr/bin/env bash
# Usage: header.sh
source "$(dirname "$0")/../lib.sh"

# Print the full VCF header
bcftools view -h --no-version "$VCF"