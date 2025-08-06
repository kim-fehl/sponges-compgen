#!/usr/bin/env bash
# Snakemake "script:" compatible bash wrapper.
# Inputs:
#   snakemake.input[0]  -> results/gff/{sample}.representative.gff
#   snakemake.input[1]  -> results/genepainter/transcripts_renamed.tsv (old_id\tnew_id)
# Outputs:
#   snakemake.output[0] -> directory results/gff/transcript_level_raw/{sample}
# Behavior:
#   - Split CDS features into per-transcript files.
#   - Apply renaming based on transcripts_renamed.tsv:
#       * output file basename becomes new_id.gff (if mapping exists)
#       * attributes: transcript_id=OLD becomes transcript_id=NEW
#   - Other attributes remain unchanged.

set -euo pipefail

# Access Snakemake variables
GFF="${snakemake_input[0]}"
RENAME_MAP="${snakemake_input[1]}"
OUTDIR="${snakemake_output[0]}"

mkdir -p "${OUTDIR}"

# The AWK logic is identical to the inlined version previously in Snakefile.
# Keep the logic unchanged as requested.
awk -F'\t' -v OFS='\t' -v outdir="${OUTDIR}" '
  NR==FNR { gsub(/\r$/,"",$2); map[$1]=$2; next }
  BEGIN { FS="\t" }
  $3 == "CDS" {
    # Parse attributes to find transcript_id
    tid = ""
    n = split($9, a, /;/)
    for (i=1; i<=n; i++) {
      split(a[i], kv, /=/)
      if (kv[1] == "transcript_id") { tid = kv[2]; break }
    }
    if (tid == "") next
    new_id = (tid in map ? map[tid] : tid)

    # Rewrite transcript_id=old to transcript_id=new (attribute field only)
    # Do token-safe replacement between semicolons or ends
    gsub("(^|;)transcript_id=" tid "([;]|$)","\\1transcript_id=" new_id "\\2",$9)

    # Write into per-transcript file named by new_id
    fname = outdir "/" new_id ".gff"
    print $1,$2,$3,$4,$5,$6,$7,$8,$9 >> fname
  }
' "${RENAME_MAP}" "${GFF}"