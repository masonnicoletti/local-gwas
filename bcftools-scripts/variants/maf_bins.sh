#!/usr/bin/env bash
# Usage: maf_bins.sh
source "$(dirname "$0")/../lib.sh"

# Histogram of minor allele frequency over biallelic SNPs
echo "Takes a minute..."
bcftools view -v snps -m2 -M2 "$VCF" \
  | bcftools query -f '%INFO/AF\n' \
  | awk '
      {
        maf = ($1 > 0.5) ? 1 - $1 : $1
        if      (maf < 0.001) bin = "1 | <0.1%  |"
        else if (maf < 0.01)  bin = "2 | 0.1-1% |"
        else if (maf < 0.05)  bin = "3 | 1-5%   |"
        else                  bin = "4 | 5-50%  |"
        n[bin]++
      }
      END { for (b in n) print b, n[b] }
    ' \
  | sort