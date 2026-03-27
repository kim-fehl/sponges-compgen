#!/usr/bin/env bash
# Snakemake "script:" compatible bash wrapper.
# Inputs:
#   snakemake.input[0]  -> results/{geneset}/gff/{sample}.representative.gff
#   snakemake.input[1]  -> results/{geneset}/introns/transcripts_renamed.tsv (old_id\tnew_id)
# Outputs:
#   snakemake.output[0] -> directory results/{geneset}/gff/transcript_level_raw/{sample}


GFF="${snakemake_input[0]}"
RENAME_MAP="${snakemake_input[1]}"
OUTDIR="${snakemake_output[0]}"

mkdir -p "${OUTDIR}"

awk -F'\t' -v OFS='\t' -v outdir="${OUTDIR}" '
  # Trim helper
  function trim(s){ sub(/^[ \t\r\n]+/,"",s); sub(/[ \t\r\n]+$/,"",s); return s }

  # Load rename map: old_id -> new_id
  NR==FNR {
    sub(/\r$/,"",$0)
    n = split($0, f, "\t")
    if (n >= 2 && f[1] != "" && f[2] != "") map[f[1]] = f[2]
    next
  }

  # Process only CDS features
  $3 == "CDS" {
    attrs = $9
    tid = ""

    # ---- 1) Try explicit transcript_id ----
    n = split(attrs, a, /;/)
    for (i = 1; i <= n; i++) {
      s = trim(a[i])
      if (s == "") continue
      k = s; v = ""; m = index(s, "=")
      if (m > 0) { k = substr(s, 1, m-1); v = substr(s, m+1) }
      if (k == "transcript_id") { tid = v; break }
    }

    # ---- 2) Fallback: Parent=rna-XXXX (take first before comma) ----
    if (tid == "") {
      for (i = 1; i <= n; i++) {
        s = trim(a[i])
        if (s == "") continue
        k = s; v = ""; m = index(s, "=")
        if (m > 0) { k = substr(s, 1, m-1); v = substr(s, m+1) }
        if (k == "Parent") {
          # take first parent
          pc = v; m = index(pc, ","); if (m > 0) pc = substr(pc, 1, m-1)
          # strip leading rna-
          if (substr(pc,1,4) == "rna-") pc = substr(pc,5)
          tid = pc
          break
        }
      }
    }

    if (tid == "") next

    new_id = (tid in map ? map[tid] : tid)

    # ---- 3) Rebuild attributes with transcript_id set/added ----
    has_tid = 0
    new_attrs = ""
    for (i = 1; i <= n; i++) {
      s = trim(a[i])
      if (s == "") continue
      k = s; v = ""; m = index(s, "=")
      if (m > 0) { k = substr(s, 1, m-1); v = substr(s, m+1) }
      if (k == "transcript_id") {
        v = new_id
        has_tid = 1
      }
      if (new_attrs == "") new_attrs = k "=" v
      else new_attrs = new_attrs ";" k "=" v
    }
    if (!has_tid) {
      if (new_attrs == "") new_attrs = "transcript_id=" new_id
      else new_attrs = new_attrs ";transcript_id=" new_id
    }
    $9 = new_attrs

    # ---- 4) Emit per-transcript file ----
    fname = outdir "/" new_id ".gff"
    print $1,$2,$3,$4,$5,$6,$7,$8,$9 >> fname
    close(fname)
  }
' "${RENAME_MAP}" "${GFF}"
