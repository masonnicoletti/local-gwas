#!/usr/bin/env bash
# Usage: id_types.sh
source "$(dirname "$0")/../lib.sh"

# Distribution of IDs the ID column holds
bcftools query -f '%ID\n' "$VCF" \
  | awk '
      {
        if ($1 ~ /^rs[0-9]+/) t = "rsID |"
        else if ($1 == ".")   t = "missing (.) |"
        else                  t = "other |"
        n[t]++
      }
      END { for (t in n) print t, n[t] }
    ' \
  | sort