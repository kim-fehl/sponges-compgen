#!/bin/bash
set -euo pipefail

# Snakemake-provided associative arrays / variables
SAMPLE="${snakemake_wildcards[sample]}"
FAA_OUT="${snakemake_output[faa]}"
GFF_OUT="${snakemake_output[gff]}"
ANNOT_DIR="$(dirname "${snakemake_input[0]}")"
LOG_OUT="${snakemake_log[0]}"

# Expect annot_software_priority to be space-separated in the config entry
PRIORITY_SOFTWARE_LIST=(${snakemake_config[annot_software_priority]})

# Select preferred software that has both .aa.xz and .gtf.xz
PREFERRED=""
for software in "${PRIORITY_SOFTWARE_LIST[@]}"; do
    AA_XZ_PATH="${ANNOT_DIR}/${software}.aa.xz"
    GTF_XZ_PATH="${ANNOT_DIR}/${software}.gtf.xz"
    if [ -f "$AA_XZ_PATH" ] && [ -f "$GTF_XZ_PATH" ]; then
        PREFERRED=$software
        break
    fi
done

if [ -z "$PREFERRED" ]; then
    echo "Error: no annotation files found for sample ${SAMPLE}" >&2
    exit 1
fi
echo "Using preferred annotation: $PREFERRED for sample ${SAMPLE}"

# Ensure output directories exist
mkdir -p "$(dirname "$FAA_OUT")"
mkdir -p "$(dirname "$LOG_OUT")"

# === FAA: decompress and prefix FASTA headers ===
unxz -c --force "$AA_XZ_PATH" | \
    sed -E "s|^>(.*)|>${SAMPLE}.${PREFERRED}.\1|" > "$FAA_OUT"

# === GTF: decompress, prefix IDs, convert with AGAT ===
unxz -c --force "$GTF_XZ_PATH" | \
    sed -E "s/(gene_id|transcript_id) \"([^\"]+)\"/\1 \"${SAMPLE}.${PREFERRED}.\2\"/g" > "${GFF_OUT}.tmp"

agat_convert_sp_gxf2gxf.pl --gff "${GFF_OUT}.tmp" -o "$GFF_OUT" &> "$LOG_OUT"
rm "${GFF_OUT}.tmp"

AGAT_LOG="$(basename "${GFF_OUT}.agat.log")"
if [ -f "$AGAT_LOG" ]; then
    cat "$AGAT_LOG" >> "$LOG_OUT"
    rm "$AGAT_LOG"
fi
