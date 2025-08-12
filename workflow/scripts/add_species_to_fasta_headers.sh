#!/usr/bin/env bash
# Rename FASTA headers using a 2-column map (old_id TAB new_id).
# Only IDs present in the map are renamed; others remain unchanged.
# Snakemake passes input/output parameters via environment variables.

set -euo pipefail

rename_map="${snakemake_input[rename_map]}"
input_fasta="${snakemake_input[fasta]}"
output_fasta="${snakemake_output[0]}"

awk -v OFS="" -F'\t' '
  NR==FNR { gsub(/\r$/,"",$2); m[$1]=$2; next }
  /^>/ {
    id=$0; sub(/^>/,"",id); split(id,a,/[[:space:]]+/); key=a[1];
    if (key in m) {
      print ">", m[key]
    } else {
      print $0
    }
    next
  }
  { print $0 }
' "$rename_map" "$input_fasta" > "$output_fasta"