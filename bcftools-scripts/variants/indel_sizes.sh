#!/usr/bin/env bash
# Usage: indel_sizes.sh
source "$(dirname "$0")/../lib.sh"

# Biallelic indels binned by direction and length
bcftools view -H -v indels -m2 -M2 "$VCF" \
  | cut -f 4,5 \
  | awk -F'\t' '
      $2 !~ /^</ {
        d = length($2) - length($1)
        if (d == 0) next
        kind = (d > 0) ? "insertion" : "deletion"
        a = (d < 0) ? -d : d
        if      (a == 1)  sz = "1 bp"
        else if (a <= 5)  sz = "2-5 bp"
        else if (a <= 10) sz = "6-10 bp"
        else              sz = ">10 bp"
        n[kind " " sz]++
      }
      END { for (k in n) print k, n[k] }
    ' \
  | sort