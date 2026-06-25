#!/usr/bin/env python3
# scripts/espript__prepare_input.py
from Bio import SeqIO
import pandas as pd
from pathlib import Path
import sys

# ----------------------------- I/O & Params -----------------------------

ALN_IN  = Path(snakemake.input.aln)
TSV     = Path(snakemake.input.introns)
CDD     = Path(snakemake.input.cdd)
ALN_OUT = Path(snakemake.output.aln)
INP_OUT = Path(snakemake.output.inp)
LEGEND  = Path(snakemake.output.legend)

WRAP    = int(snakemake.params.wrap)
QCLASS  = str(snakemake.params.query_class)
COLORS  = Path(snakemake.params.colors)              # e.g. config/espript_colors.tsv

# ----------------------------- Utilities -------------------------------

def fail(msg: str):
    raise SystemExit(msg)

def read_colors_table(path: Path):
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    need = {"color_char", "r", "g", "b", "color_char_type"}
    if not need.issubset(df.columns):
        missing = sorted(need - set(df.columns))
        fail(f"[colors] Missing columns in {path}: {missing}")
    # keep only rows with non-empty all four core fields
    df = df[(df["color_char"]!="") & (df["r"]!="") & (df["g"]!="") & (df["b"]!="")]
    if df.empty:
        fail(f"[colors] No usable rows in {path}")
    # build @col lines in file order
    col_lines = [f"@col {row['color_char']} {row['r']} {row['g']} {row['b']}"
                 for _, row in df.iterrows()]
    # list of available custom color chars, in order
    custom_chars = [row["color_char"] for _, row in df.iterrows()
                    if row["color_char_type"].strip().lower() == "custom"]
    # ensure mandatory chars exist
    needed = {"B", "W", "V", "X", "Z"}  # B for defaults, W for overlay, V/X/Z for introns
    missing = sorted(ch for ch in needed if ch not in set(df["color_char"]))
    if missing:
        fail(f"[colors] Required color chars missing in {path}: {missing}")
    return col_lines, custom_chars

def read_alignment(path: Path):
    recs = list(SeqIO.parse(str(path), "fasta"))
    if not recs:
        fail(f"[aln] No sequences in {path}")
    seq_by_id = {r.id: str(r.seq) for r in recs}
    order = [r.id for r in recs]
    meta = pd.DataFrame({"seq_id": order, "orig_idx": range(1, len(order)+1)})
    return seq_by_id, meta

def write_grouped_alignment(out_path: Path, seq_by_id: dict, ordered_ids: list, wrap: int):
    def wrapseq(s, w):
        return "\n".join(s[i:i+w] for i in range(0, len(s), w)) if w else s
    with open(out_path, "w") as out:
        for sid in ordered_ids:
            out.write(f">{sid}\n{wrapseq(seq_by_id[sid], wrap)}\n")

def read_introns_table(path: Path, meta: pd.DataFrame, qclass: str):
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, skip_blank_lines=True)
    need = {"seq_id","class","intron_positions_phase_0","intron_positions_phase_1","intron_positions_phase_2"}
    if not need.issubset(df.columns):
        fail(f"[introns] Missing columns in {path}: {sorted(need - set(df.columns))}")
    df = df.merge(meta, on="seq_id", how="inner")
    # order: query class first, then others
    pref = [qclass, "Demospongiae", "Hexactinellida", "Homoscleromorpha", "Calcarea"]
    pref = [c for i,c in enumerate(pref) if c and c not in pref[:i]]
    rest = [c for c in df["class"].unique() if c not in pref]
    cat = pd.CategoricalDtype(pref + rest, ordered=True)
    df = df.astype({"class":"string"}).assign(class_cat=lambda d: d["class"].astype(cat))
    df = df.sort_values(["class_cat","orig_idx"]).reset_index(drop=True)
    df["new_idx"] = df.index + 1
    return df, pref, rest

def parse_positions(csv_str: str):
    s = (csv_str or "").strip()
    if not s or s.lower() == "nan":
        return []
    return [tok.strip() for tok in s.split(",") if tok.strip()]

def build_q_and_overlay_lines(df: pd.DataFrame):
    """
    Build Q lines with intron phase colors (0/1/2 -> V/X/Z) and matching V W overlay lines.
    Returns a list of strings.
    """
    phase_color = {"0":"V", "1":"X", "2":"Z"}
    lines = []
    for _, r in df.iterrows():
        idx = r["new_idx"]
        for ph in ("0","1","2"):
            pos = parse_positions(r.get(f"intron_positions_phase_{ph}", ""))
            if not pos:
                continue
            cols = " ".join(pos)
            c = phase_color[ph]
            # Q: colored boxes for intron positions
            lines.append(f"Q {c} {idx} {cols}")
            # V W: white bold symbol overlay on same cells
            lines.append(f"V W {idx} {cols}")
    return lines

def read_cdd_for_query(path: Path, first_seq_id: str):
    cdd = pd.read_csv(path, sep="\t", dtype=str, comment="#", skip_blank_lines=True).fillna("")
    need = {"Query","Title","coordinates"}
    if not need.issubset(cdd.columns):
        fail(f"[CDD] Missing columns in {path}: {sorted(need - set(cdd.columns))}")
    # normalize Query like "Q#1 - >name" → "name" if needed
    if cdd["Query"].str.contains(">").any():
        cdd["Query"] = cdd["Query"].str.extract(r">([\w.\-]+)")[0].fillna(cdd["Query"])
    if "domain_annot" not in cdd.columns:
        # make domain_annot = "Accession | Short_name | Title" else Title
        acc = cdd.get("Accession","")
        sn  = cdd.get("Short_name","")
        acc = acc.where(acc.str.lower()!="nan","")
        sn  = sn.where(sn.str.lower()!="nan","")
        cdd["domain_annot"] = acc.where((acc!="") & (sn!=""), "") + \
                              acc.where((acc!="") & (sn!=""), "").map(lambda _: " | " if _!="" else "") + \
                              sn.where((acc!="") & (sn!=""), "") + \
                              sn.where((acc!="") & (sn!=""), "").map(lambda _: " | " if _!="" else "") + \
                              cdd["Title"]
        cdd.loc((acc=="" ) | (sn=="" ), "domain_annot", cdd["Title"])  # clarity; not strictly needed
    cdd_q = cdd.loc[cdd["Query"] == first_seq_id, ["domain_annot","coordinates"]].copy()
    if cdd_q.empty:
        return []
    # group by domain, concatenate coordinates strings
    g = (cdd_q.groupby("domain_annot", sort=True, as_index=False)
               .agg({"coordinates": lambda x: ";".join([t for t in x if str(t).strip()])}))
    return list(g.itertuples(index=False, name=None))  # [(domain_annot, coords), ...]

def split_coord_tokens(coords: str):
    """
    Split 'coords' by ',' or ';' into tokens.
    Each token can be:
      - single index: '78'
      - range: '20-30' or '20..30'
      - with residue letters: 'R601-F624' -> '601-624'
    Returns list of tokens with digits only, ranges using '-'.
    """
    if not coords or str(coords).strip() == "":
        return []
    tokens = []
    for raw in [t.strip() for t in coords.replace("..","-").replace("–","-").split(",")]:
        for t in [s.strip() for s in raw.split(";")]:
            if not t:
                continue
            # strip non-digits at ends
            left = 0
            right = len(t)-1
            while left <= right and not t[left].isdigit(): left += 1
            while right >= left and not t[right].isdigit(): right -= 1
            if left > right:
                continue
            core = t[left:right+1]
            if "-" in core:
                a,b = core.split("-",1)
                if a.isdigit() and b.isdigit():
                    a,b = int(a), int(b)
                    if a > b: a,b = b,a
                    tokens.append(f"{a}-{b}")
            else:
                if core.isdigit():
                    tokens.append(str(int(core)))
    return tokens

def build_domain_annots(domain_coords, custom_chars):
    """
    domain_coords: list[(domain_annot, coords_string)]
    custom_chars: ordered list of available color chars for domains
    Returns:
      annots: list[(symbol, color_char, list[(a,b)], label)]
    """
    domains = [d for d,_ in domain_coords]
    if len(domains) > len(custom_chars):
        fail(f"[CDD] Not enough custom colors ({len(custom_chars)}) for {len(domains)} domains. "
             f"Add more rows with color_char_type=custom.")
    annots = []
    for i, (label, coords) in enumerate(domain_coords):
        col = custom_chars[i]
        toks = split_coord_tokens(coords)
        if not toks:
            continue
        if len(toks) == 1 and "-" in toks[0]:
            a,b = map(int, toks[0].split("-",1))
            annots.append(("K", col, [(a,b)], label))  # single continuous range → stroke
        else:
            ivals = []
            for t in toks:
                if "-" in t:
                    a,b = map(int, t.split("-",1))
                    if a > b: a,b = b,a
                    ivals.append((a,b))
                else:
                    p = int(t)
                    ivals.append((p,p))
            annots.append(("U", col, ivals, label))
    return annots

def pack_layers(annots):
    """
    Greedy interval packing into non-overlapping layers using annotation hulls.
    Returns list of layers; each layer is list of (sym,col,ivals,label).
    """
    def overlaps(a, b):
        return not (a[1] < b[0] or b[1] < a[0])  # inclusive overlap
    layers = []
    for sym,col,ivals,label in annots:
        hull = (min(a for a,_ in ivals), max(b for _,b in ivals))
        for L in layers:
            if all(not overlaps(hull, (min(a for a,_ in x[2]), max(b for _,b in x[2]))) for x in L):
                L.append((sym,col,ivals,label))
                break
        else:
            layers.append([(sym,col,ivals,label)])
    return layers

def render_layer_commands(layer):
    """Return lines ('U ...'/'K ...') for one layer."""
    lines = []
    for sym,col,ivals,_ in layer:
        if sym == "K" and len(ivals) == 1:
            a,b = ivals[0]
            lines.append(f"K {col} {a} {b}")
        else:
            toks = [ (str(a) if a==b else f"{a}-{b}") for (a,b) in ivals ]
            lines.append("U " + col + " " + " ".join(toks))
    return "\n".join(lines)

def build_groups_block(df, order_pref, rest):
    groups = []
    for cls in order_pref + rest:
        idxs = df.loc[df["class"]==cls, "new_idx"].tolist()
        if idxs:
            groups.append(" ".join(map(str, idxs)))
    return "\n".join(groups)

# ----------------------------- Main flow -------------------------------

# colors
col_lines, custom_chars = read_colors_table(COLORS)

# alignment, order, introns
seq_by_id, meta = read_alignment(ALN_IN)
df, order_pref, rest = read_introns_table(TSV, meta, QCLASS)
first_seq_id = df.loc[0, "seq_id"]

# write grouped alignment FASTA
write_grouped_alignment(ALN_OUT, seq_by_id, list(df["seq_id"]), WRAP)

# Q + overlay lines
q_lines = build_q_and_overlay_lines(df)

# CDD → domain annotations → layers
domain_coords = read_cdd_for_query(CDD, first_seq_id)
annots = build_domain_annots(domain_coords, custom_chars)
layers = pack_layers(annots)
layer_blocks = [render_layer_commands(L) for L in layers]

# groups
groups_block = build_groups_block(df, order_pref, rest)

# ----------------------------- INP render ------------------------------

ps_name = ALN_OUT.with_suffix(".ps").name
num_layers = max(1, len(layer_blocks))  # at least one series
series_blocks = []

for i in range(num_layers):
    plus = " +" if i < (num_layers - 1) else ""
    shift = 0 if i == 0 else -(i+1)  # per spec: second layer => -2, third => -3, ...
    header = [
        f"{ALN_OUT.name}{plus}",
        ".",
        f"{ps_name}  L SEQ",
        "0.7 0.5 R",
        f"7 500 6 {shift} 0 0 C P0 N",
    ]
    block = "\n".join(header)

    if i == 0:
        # First series only: ruler, colors, defaults, Q+overlay, and layer 1 commands
        block += "\n@ruler"
        if col_lines:
            block += "\n" + "\n".join(col_lines)
        block += "\nI B 1-4500\nH B 1-4500\nB B 1-4500\n"
        if q_lines:
            block += "\n".join(q_lines)
        if layer_blocks:
            block += "\n" + layer_blocks[0]
    else:
        # Subsequent series: vertical shift + this layer's commands only
        block += "\n@skip"
        if i < len(layer_blocks) and layer_blocks[i]:
            block += "\n" + layer_blocks[i]

    block += "\n.\n"
    series_blocks.append(block)

content = "\n".join(series_blocks)
if groups_block:
    content += "\n" + groups_block + "\n"
content += ".\n\n"
INP_OUT.write_text(content)

# ----------------------------- Legend TSV -----------------------------

legend_rows = [
    ("Q","V","intron, phase 0"),
    ("Q","X","intron, phase 1"),
    ("Q","Z","intron, phase 2"),
]
seen = set()
for L in layers:
    for sym,col,_ivals,label in L:
        if label in seen:
            continue
        seen.add(label)
        legend_rows.append((sym,col,label))

pd.DataFrame(legend_rows, columns=["symbol","color_char","label"]).to_csv(LEGEND, sep="\t", index=False)

print(f"[ok] wrote: {ALN_OUT}, {INP_OUT}, {LEGEND}", file=sys.stderr)
