#!/usr/bin/env bash
# Usage: het_by_superpop.sh
source "$(dirname "$0")/../lib.sh"

# Average heterozygous-genotype count per sample, grouped by super-population
echo "Takes a minute..."
bcftools stats -s - "$VCF" \
  | awk -F'\t' -v panel="$PANEL" '
      BEGIN {
        while ((getline line < panel) > 0) {
          split(line, a, "\t")
          sp[a[1]] = a[3]
        }
      }
      $1 == "PSC" {
        g = sp[$3]
        n[g]++
        h[g] += $6
      }
      END { for (g in n) printf "%s\t%d\t%.0f\n", g, n[g], h[g] / n[g] }
    ' \
  | sort