#!/usr/bin/env bash
# Usage: ac_distribution.sh
source "$(dirname "$0")/../lib.sh"

# Site frequency spectrum over biallelic SNPs
echo "Takes a minute..."
bcftools view -v snps -m2 -M2 "$VCF" \
  | bcftools query -f '%INFO/AC\n' \
  | awk '
      {
        if      ($1 == 1)   bin = "AC = 1    |"
        else if ($1 == 2)   bin = "AC = 2    |"
        else if ($1 <= 5)   bin = "AC 3-5    |"
        else if ($1 <= 20)  bin = "AC 6-20   |"
        else if ($1 <= 100) bin = "AC 21-100 |"
        else                bin = "AC > 100  |"
        n[bin]++
      }
      END { for (b in n) print b, n[b] }
    ' \
  | sort