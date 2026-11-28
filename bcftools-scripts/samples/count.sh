#!/usr/bin/env bash
# Usage: count.sh
source "$(dirname "$0")/../lib.sh"

# Number of samples in the VCF
bcftools query -l "$VCF" | wc -l | tr -d ' '