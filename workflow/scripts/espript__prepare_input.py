#!/usr/bin/env python3
# scripts/espript__prepare_input.py
from Bio import SeqIO
import pandas as pd
from pathlib import Path
import sys, re

# ---------- IO ----------
ALN_IN  = Path(snakemake.input.aln)
TSV     = Path(snakemake.input.introns)
CDD     = Path(snakemake.input.cdd)
ALN_OUT = Path(snakemake.output.aln)
INP_OUT = Path(snakemake.output.inp)
LEGEND  = Path(snakemake.output.legend)

WRAP    = int(snakemake.params.wrap)
QCLASS  = str(snakemake.params.query_class)
COLORS  = Path(snakemake.params.colors)            # e.g. config/espript_colors.tsv

# ---------- alignment ----------
recs = list(SeqIO.parse(str(ALN_IN), "fasta"))
if not recs:
    raise SystemExit(f"No sequences in {ALN_IN}")
seq_by_id = {r.id: str(r.seq) for r in recs}
orig = pd.DataFrame({"seq_id":[r.id for r in recs]}).assign(orig_idx=lambda d: d.index+1)

# ---------- introns ----------
df = pd.read_csv(TSV, sep="\t", dtype=str, keep_default_na=False, skip_blank_lines=True)
req_cols = {"seq_id","class","intron_positions_phase_0","intron_positions_phase_1","intron_positions_phase_2"}
miss = sorted(req_cols - set(df.columns))
if miss:
    raise SystemExit(f"Missing columns in introns TSV: {miss}")
df = df.merge(orig, on="seq_id", how="inner")

order_pref = [QCLASS, "Demospongiae", "Hexactinellida", "Homoscleromorpha", "Calcarea"]
order_pref = [c for i,c in enumerate(order_pref) if c and c not in order_pref[:i]]
rest = [c for c in df["class"].unique() if c not in order_pref]
cat = pd.CategoricalDtype(order_pref + rest, ordered=True)
df = df.astype({"class":"string"}).assign(class_cat=lambda d: d["class"].astype(cat))
df = df.sort_values(["class_cat","orig_idx"]).reset_index(drop=True)
df["new_idx"] = df.index + 1

first_seq_id = df.loc[0, "seq_id"]

# write grouped alignment
def wrapseq(s,w): return "\n".join(s[i:i+w] for i in range(0, len(s), w)) if w else s
with open(ALN_OUT, "w") as out:
    for sid in df["seq_id"]:
        out.write(f">{sid}\n{wrapseq(seq_by_id[sid], WRAP)}\n")

# Q lines (phase colors: R/O/P)
def parse_pos(v):
    s = "" if v is None else str(v).strip()
    return [] if not s or s.lower()=="nan" else [t for t in s.split(",") if t]

Q = []
for _, r in df.iterrows():
    for ph, col in (("0","R"),("1","O"),("2","P")):
        cols = parse_pos(r.get(f"intron_positions_phase_{ph}", ""))
        if cols:
            Q.append(f"Q {col} {r.new_idx} " + " ".join(cols))
q_block = "\n".join(Q)

# ---------- colors from config ----------
colors_df = pd.read_csv(COLORS, sep="\t", dtype={"color_char":str,"r":float,"g":float,"b":float})
if colors_df.empty or not {"color_char","r","g","b"} <= set(colors_df.columns):
    raise SystemExit(f"Bad colors file {COLORS}: expect columns color_char,r,g,b")
color_defs = {row["color_char"]: f"{row['r']} {row['g']} {row['b']}" for _, row in colors_df.iterrows()}
for need in ["R","O","P"]:
    if need not in color_defs:
        raise SystemExit(f"Color '{need}' required for intron phases is missing in {COLORS}")

# ---------- CDD annotations (U/K) ----------
def normalize_coords(s: str):
    """Return tokens: single 'n' or range 'a..b'. Accepts 'R601-F624', '601-624', 'a..b', 'n'."""
    if pd.isna(s) or not str(s).strip(): return []
    items = re.split(r"[;,]\s*", str(s).strip())
    out = []
    for it in items:
        it = it.strip()
        if not it: continue
        m = re.match(r"^[A-Za-z]?\s*(\d+)\s*[-–]\s*[A-Za-z]?\s*(\d+)$", it)
        if m:
            a,b = int(m.group(1)), int(m.group(2))
            if a>b: a,b=b,a
            out.append(f"{a}..{b}"); continue
        m2 = re.match(r"^(\d+)\.\.(\d+)$", it)
        if m2:
            a,b = int(m2.group(1)), int(m2.group(2))
            if a>b: a,b=b,a
            out.append(f"{a}..{b}"); continue
        m3 = re.search(r"(\d+)", it)
        if m3: out.append(str(int(m3.group(1))))
    return out

cdd = pd.read_csv(CDD, sep="\t", dtype=str, comment="#", skip_blank_lines=True).fillna("")
need_cdd = {"Query","Title","coordinates"}
miss = sorted(need_cdd - set(cdd.columns))
if miss:
    raise SystemExit(f"CDD table missing required columns: {miss}")

# normalize Query like "Q#1 - >name" -> "name" if needed
if cdd["Query"].str.contains(">").any():
    cdd["Query"] = cdd["Query"].str.extract(r">([\w\.\-]+)")[0].fillna(cdd["Query"])

if "domain_annot" not in cdd.columns:
    # build on the fly to be safe
    acc = cdd.get("Accession","").astype(str)
    sn  = cdd.get("Short_name","").astype(str)
    cdd["domain_annot"] = [
        ("" if a.lower()=="nan" else a, "" if s.lower()=="nan" else s, t)
        for a,s,t in zip(acc, sn, cdd["Title"])
    ]
    cdd["domain_annot"] = [
        (f"{a} | {s} | {t}" if a and s else t) for (a,s,t) in cdd["domain_annot"]
    ]

cdd_q = cdd.loc[cdd["Query"] == first_seq_id].copy()
cdd_q["domain_key"] = cdd_q["domain_annot"].astype(str)

agg = (cdd_q.groupby("domain_key", sort=True, as_index=False)
             .agg({"coordinates": lambda x: ";".join([t for t in x if str(t).strip()])}))

palette = ["R","G","O","P","B","Y","C","M","W"]
domain_to_color = {dom: palette[i % len(palette)] for i, dom in enumerate(agg["domain_key"])}

# flat annotations: (symbol, color_char, intervals, label)
annots = []
for _, row in agg.iterrows():
    col = domain_to_color[row["domain_key"]]
    toks = normalize_coords(row["coordinates"])
    if not toks: continue
    if len(toks) == 1 and re.match(r"^\d+\.\.\d+$", toks[0]):  # single continuous range => stroke
        a,b = map(int, toks[0].split(".."));  a,b = (a,b) if a<=b else (b,a)
        annots.append(("K", col, [(a,b)], row["domain_key"]))
    else:
        ivals = []
        for t in toks:
            if re.match(r"^\d+$", t):
                p = int(t); ivals.append((p,p))
            elif re.match(r"^\d+\.\.\d+$", t):
                a,b = map(int, t.split(".."));  a,b = (a,b) if a<=b else (b,a)
                ivals.append((a,b))
        if ivals:
            annots.append(("U", col, ivals, row["domain_key"]))

def overlaps(a,b):  # inclusive
    return not (a[1] < b[0] or b[1] < a[0])

# pack into non-overlapping layers (by interval hull)
layers = []
for sym,col,ivals,label in annots:
    hull = (min(i[0] for i in ivals), max(i[1] for i in ivals))
    for L in layers:
        if all(not overlaps(hull, (min(j for j,_ in x[2]), max(j for _,j in x[2]))) for x in L):
            L.append((sym,col,ivals,label)); break
    else:
        layers.append([(sym,col,ivals,label)])

# per-layer U/K command blocks
layer_blocks = []
for L in layers:
    lines = []
    for sym,col,ivals,_ in L:
        if sym == "K":
            a,b = ivals[0]
            lines.append(f"K {col} {a}-{b}")
        else:
            toks = [ (str(a) if a==b else f"{a}-{b}") for (a,b) in ivals ]
            lines.append("U " + col + " " + " ".join(toks))
    layer_blocks.append("\n".join(lines))

# ---------- INP assembly (multi-series) ----------
ps_name = ALN_OUT.with_suffix(".ps").name
used_colors = {"R","O","P"} | set(domain_to_color.values())
col_lines = [f"@col {c} {color_defs.get(c,'0 0 0')}" for c in sorted(used_colors)]

series_blocks = []
num_layers = max(1, len(layer_blocks))

for i in range(num_layers):
    # series header (lines 1–5)
    plus = " +" if i < (num_layers - 1) else ""
    # shift rule: first series uses 0; series >=2 use negative layer index: -2, -3, ...
    if i == 0:
        shift = 0
    else:
        shift = -(i+1)
    header_lines = [
        f"{ALN_OUT.name}{plus}",
        ".",
        f"{ps_name}  L SEQ",
        "0.7 0.5 R",
        f"7 500 6 {shift} 0 0 C P0",
    ]
    block = "\n".join(header_lines)

    if i == 0:
        # only first series defines ruler/colors and Q-lines
        block += "\n@ruler"
        if col_lines:
            block += "\n" + "\n".join(col_lines)
        if q_block:
            block += "\n" + q_block
        if layer_blocks:
            block += "\n" + layer_blocks[0]
    else:
        # later series: no @ruler/@col/Q; just @skip + layer commands
        block += "\n@skip"
        if i < len(layer_blocks) and layer_blocks[i]:
            block += "\n" + layer_blocks[i]

    block += "\n.\n"
    series_blocks.append(block)

# groups once at the end
groups = []
for cls in order_pref + rest:
    idxs = df.loc[df["class"]==cls, "new_idx"].tolist()
    if idxs:
        groups.append(" ".join(map(str, idxs)))
groups_block = "\n".join(groups)

content = "\n".join(series_blocks)
if groups_block:
    content += groups_block + "\n"
content += ".\n\n"
INP_OUT.write_text(content)

# ---------- legend.tsv ----------
legend_rows = [("Q","R","intron, phase 0"),
               ("Q","O","intron, phase 1"),
               ("Q","P","intron, phase 2")]
seen = set()
for L in layers:
    for sym,col,_ivals,label in L:
        if label in seen: continue
        seen.add(label)
        legend_rows.append((sym,col,label))
pd.DataFrame(legend_rows, columns=["symbol","color_char","label"]).to_csv(LEGEND, sep="\t", index=False)

print(f"[ok] wrote: {ALN_OUT}, {INP_OUT}, {LEGEND}", file=sys.stderr)
