#!/usr/bin/env bash
# Usage: section.sh CODE
source "$(dirname "$0")/../lib.sh"

# Print one section of the saved stats report
# Codes:
#   SN (summary numbers)   TSTV (transition/transversion)   AF (allele frequency bins)
#   IDD (indel lengths)    ST (substitution types)
CODE="${1:?Usage: section.sh CODE  (e.g. SN, TSTV, AF)}"
if [ ! -f "$OUT_DIR/stats.txt" ]; then
  echo "run stats/run_stats.sh first" >&2
  exit 1
fi
grep -E "^(# )?${CODE}[[:space:]]" "$OUT_DIR/stats.txt"