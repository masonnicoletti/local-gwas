#!/usr/bin/env bash
# Usage: list.sh
source "$(dirname "$0")/../lib.sh"

# One sample name per line
bcftools query -l "$VCF"