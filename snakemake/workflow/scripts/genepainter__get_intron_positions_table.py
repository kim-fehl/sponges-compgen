from Bio import SeqIO
import pandas as pd
import re, sys, collections

genepainter_fasta = snakemake.input.fasta
sample_table      = snakemake.config["sample_table"]
out_tsv           = snakemake.output.tsv

SUFFIX = "_structure"
norm = lambda s: re.sub(r"[_\s]+", " ", str(s).strip().lower())

# --- mapping
m = pd.read_csv(sample_table, dtype=str, keep_default_na=False)[["species","class"]]
m["key"] = m["species"].map(norm)
cls_map = dict(zip(m["key"], m["class"]))

# --- parse FASTA
seqs, structs = {}, {}
for r in SeqIO.parse(genepainter_fasta, "fasta"):
    rid = r.id  # first token in header
    if rid.endswith(SUFFIX):
        base = rid[:-len(SUFFIX)]
        structs[base] = str(r.seq)
    else:
        seqs[rid] = str(r.seq)

# --- build rows
rows = []
mismatches = 0
for sid, seq in seqs.items():
    if sid not in structs:
        continue
    S = structs[sid]
    if len(seq) != len(S):
        if mismatches < 5:
            print(f"[len] mismatch {sid}: seq={len(seq)} struct={len(S)}", file=sys.stderr)
        mismatches += 1
        # continue  # comment out if you still want positions despite mismatch
    counts = collections.Counter(S)
    p = {ph: [i+1 for i,c in enumerate(S) if c==ph] for ph in "012"}  # 1-based columns
    sp = ".".join(sid.split(".")[:-2]).replace("_", " ")
    tax_class = cls_map.get(norm(sp), "NA")
    rows.append({
        "seq_id": sid,
        "species": sp,
        "class": tax_class,
        "intron_positions_phase_0": ",".join(map(str,p["0"])),
        "intron_positions_phase_1": ",".join(map(str,p["1"])),
        "intron_positions_phase_2": ",".join(map(str,p["2"])),
    })

pd.DataFrame(rows, columns=[
    "seq_id","species","class",
    "intron_positions_phase_0",
    "intron_positions_phase_1",
    "intron_positions_phase_2",
]).to_csv(out_tsv, sep="\t", index=False)