#!/usr/bin/env bash
# Usage: per_sample_counts.sh
source "$(dirname "$0")/../lib.sh"

# Per-sample genotype counts
# Columns: sample, nRefHom, nNonRefHom, nHets, nTransitions, nTransversions, nIndels, avg depth, nSingletons, nHapRef, nHapAlt, nMissing
bcftools stats -s - "$VCF" | grep -E '^(# )?PSC[[:space:]]'