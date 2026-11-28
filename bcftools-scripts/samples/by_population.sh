#!/usr/bin/env bash
# Usage: by_population.sh [COLUMN]
source "$(dirname "$0")/../lib.sh"

# Samples per group from the panel file
COL="${1:-3}"
awk -v c="$COL" 'NR > 1 {print $c}' "$PANEL" | sort | uniq -c | sort -rn