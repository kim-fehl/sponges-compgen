#!/usr/bin/env bash
set -euo pipefail

rename_map=""
input_fasta=""
output_fasta=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --rename-map) rename_map="$2"; shift 2 ;;
    --input-fasta) input_fasta="$2"; shift 2 ;;
    --output-fasta) output_fasta="$2"; shift 2 ;;
    *) echo "Unknown argument: $1" >&2; exit 1 ;;
  esac
done

[[ -n "$rename_map" && -n "$input_fasta" && -n "$output_fasta" ]] || {
  echo "Missing required arguments" >&2
  exit 1
}

awk -v OFS="" -F'\t' '
  NR==FNR { m[$1]=$2; next }
  /^>/ {
    id=$0
    sub(/^>/, "", id)
    split(id, a, /[[:space:]]+/)
    key=a[1]
    if (key in m) print ">", m[key]
    else print $0
    next
  }
  { print $0 }
' "$rename_map" "$input_fasta" > "$output_fasta"
