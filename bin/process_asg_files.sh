#!/usr/bin/env bash
set -euo pipefail

sample=""
annotations_dir=""
priority=""
faa_out=""
gff_out=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --sample) sample="$2"; shift 2 ;;
    --annotations-dir) annotations_dir="$2"; shift 2 ;;
    --priority) priority="$2"; shift 2 ;;
    --faa-out) faa_out="$2"; shift 2 ;;
    --gff-out) gff_out="$2"; shift 2 ;;
    *) echo "Unknown argument: $1" >&2; exit 1 ;;
  esac
done

[[ -n "$sample" && -n "$annotations_dir" && -n "$priority" && -n "$faa_out" && -n "$gff_out" ]] || {
  echo "Missing required arguments" >&2
  exit 1
}

preferred=""
IFS=',' read -r -a priority_list <<< "$priority"
for software in "${priority_list[@]}"; do
  aa_xz_path="${annotations_dir}/${sample}/${software}.aa.xz"
  gtf_xz_path="${annotations_dir}/${sample}/${software}.gtf.xz"
  if [[ -f "$aa_xz_path" && -f "$gtf_xz_path" ]]; then
    preferred="$software"
    break
  fi
done

if [[ -z "$preferred" ]]; then
  echo "Error: no annotation files found for sample ${sample}" >&2
  exit 1
fi

aa_xz_path="${annotations_dir}/${sample}/${preferred}.aa.xz"
gtf_xz_path="${annotations_dir}/${sample}/${preferred}.gtf.xz"

mkdir -p "$(dirname "$faa_out")" "$(dirname "$gff_out")"

unxz -c --force "$aa_xz_path" | sed -E "s|^>(.*)|>${sample}.${preferred}.\\1|" > "$faa_out"

tmp_gff="${gff_out}.tmp"
unxz -c --force "$gtf_xz_path" | sed -E "s/(gene_id|transcript_id) \"([^\"]+)\"/\\1 \"${sample}.${preferred}.\\2\"/g" > "$tmp_gff"

agat_convert_sp_gxf2gxf.pl --gff "$tmp_gff" --output "$gff_out" >/dev/null 2>&1
rm -f "$tmp_gff"
