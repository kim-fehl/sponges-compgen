# workflow/scripts/taxonomy__render_tree_by_class.py
from pathlib import Path
import pandas as pd
from Bio import Phylo
from Bio.Phylo.PhyloXML import BranchColor
from io import StringIO
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

nwk_path   = Path(snakemake.input["nwk"])
samples_csv= Path(snakemake.input["samples"])
pdf_path   = Path(snakemake.output["pdf"])
legend_tsv = Path(snakemake.output["legend"])

# 1) species -> class (fail fast on ambiguities)
df = pd.read_csv(samples_csv)
for col in ("species","class"):
    if col not in df.columns:
        raise SystemExit(f"'{samples_csv}': missing required column '{col}'")
df = df[["species","class"]].dropna().assign(
    species=lambda d: d["species"].astype(str).str.strip(),
    klass=lambda d: d["class"].astype(str).str.strip()
).drop(columns="class").rename(columns={"klass":"class"})
dupes = df.groupby("species")["class"].nunique()
bad = dupes[dupes>1]
if not bad.empty:
    raise SystemExit(f"Multiple classes per species not allowed: {list(bad.index)}")

sp2class = dict(zip(df["species"], df["class"]))

# 2) read tree
nwk = nwk_path.read_text()
tree = Phylo.read(StringIO(nwk), "newick")

# 3) map classes present -> deterministic colors (alphabetical order)
classes = sorted(set(sp2class.values()))
base_palette = [
    "#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd",
    "#8c564b","#e377c2","#7f7f7f","#bcbd22","#17becf"
]
if len(classes) > len(base_palette):
    # extend using tab20 deterministically (minimize surprises)
    import matplotlib as mpl
    cmap = mpl.cm.get_cmap("tab20", len(classes))
    extra = [mpl.colors.to_hex(cmap(i)) for i in range(len(classes))]
    palette = extra
else:
    palette = base_palette[:len(classes)]
class2color = dict(zip(classes, palette))

# 4) attach class to each leaf; verify coverage
def leaf_species_name(leaf_name: str) -> str:
    s = "" if leaf_name is None else str(leaf_name)
    # strip surrounding single quotes if present, and unescape doubled quotes
    if len(s) >= 2 and s[0] == s[-1] == "'":
        s = s[1:-1].replace("''", "'")
    # accept either underscores or spaces (works with older trees too)
    s = s.replace("_", " ")
    return s.strip()

missing = []
for tip in tree.get_terminals():
    sp = leaf_species_name(tip.name)
    if sp not in sp2class:
        missing.append(sp or "(empty)")
if missing:
    raise SystemExit(f"Species missing in samples table (no class): {missing}")

# 5) color branches: if all descendants share one class => color that branch; otherwise neutral
NEUTRAL = "#444444"

def annotate_colors(clade):
    if clade.is_terminal():
        sp = leaf_species_name(clade.name)
        klass = sp2class[sp]
        color_hex = class2color[klass]
        r,g,b = [int(255*x) for x in plt.matplotlib.colors.to_rgb(color_hex)]
        clade.color = BranchColor(r, g, b)  # branch color
        return {klass}
    desc_sets = [annotate_colors(c) for c in clade.clades]
    union = set().union(*desc_sets)
    if len(union) == 1:
        klass = next(iter(union))
        color_hex = class2color[klass]
        r,g,b = [int(255*x) for x in plt.matplotlib.colors.to_rgb(color_hex)]
        clade.color = BranchColor(r, g, b)
    else:
        r,g,b = [int(255*x) for x in plt.matplotlib.colors.to_rgb(NEUTRAL)]
        clade.color = BranchColor(r, g, b)
    return union

annotate_colors(tree.root)

# 6) label colors for tips; labels only on leaves
label_colors = {}
for tip in tree.get_terminals():
    sp = leaf_species_name(tip.name)
    label_colors[tip.name] = class2color[sp2class[sp]]

fig = plt.figure(figsize=(8, max(4, 0.3 * tree.count_terminals())))
ax = fig.add_subplot(1,1,1)

Phylo.draw(
    tree,
    axes=ax,
    do_show=False,
    label_func=lambda c: c.name if c.is_terminal() else None,
    label_colors=label_colors
)

ax.set_axis_off()

fig.set_size_inches(fig.get_size_inches()[0] + 2.0, fig.get_size_inches()[1])
handles = [Line2D([0],[0], color=class2color[c], lw=4, label=c) for c in classes]
handles.append(Line2D([0],[0], color=NEUTRAL, lw=4, label="Mixed clade"))
ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False, title="Class")

fig.tight_layout()
fig.savefig(pdf_path, bbox_inches="tight")
plt.close(fig)

# 7) write legend for reproducibility
pd.DataFrame({"class": classes, "color": [class2color[c] for c in classes]}) \
  .to_csv(legend_tsv, sep="\t", index=False)
