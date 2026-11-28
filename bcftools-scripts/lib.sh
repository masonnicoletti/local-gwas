#!/usr/bin/env bash
# Shared setup. Every script in this folder starts with:
#   source "$(dirname "$0")/../lib.sh"
#
# Override any default from the command line, for example:
#   VCF=path/to/other.vcf.gz scripts/bcftools/inspect/header.sh

set -eu
# pipefail is left off on purpose: scripts that end in `head` close the pipe
# early, and with pipefail that early close would count as a failure.

VCF="${VCF:-data/raw/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz}"
PANEL="${PANEL:-data/raw/integrated_call_samples_v3.20130502.ALL.panel}"
OUT_DIR="${OUT_DIR:-data/processed/bcftools}"

if [ ! -f "$VCF" ]; then
  echo "VCF not found: $VCF (run scripts from the repo root)" >&2
  exit 1
fi