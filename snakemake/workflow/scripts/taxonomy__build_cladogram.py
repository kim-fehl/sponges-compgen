# workflow/scripts/build_taxonomy_tree_from_lineages.py
# Inputs:  snakemake.input["lineages"]
# Outputs: snakemake.output["newick"], ["pdf"], ["nodes"]

from collections import OrderedDict
from pathlib import Path
import pandas as pd
from Bio import Phylo
from io import StringIO
import matplotlib.pyplot as plt

def insert_path(root, path):
    node = root
    for token in path:
        if token not in node:
            node[token] = OrderedDict()
        node = node[token]

RESERVED = set("(),;:[]")  # Newick control chars

def newick_quote(name: str) -> str:
    """Quote any label so Newick parsers won't choke on (),;:[] or spaces."""
    if name is None:
        return ""
    # single quotes inside labels must be doubled per Newick
    return "'" + name.replace("'", "''") + "'"

def to_newick(node, name=None):
    children = sorted(node.items(), key=lambda kv: kv[0])  # stable order
    if not children:
        return newick_quote(name)            # leaf
    inner = ",".join(to_newick(child, cname) for cname, child in children)
    if name is None:
        return f"({inner});"                 # root
    return f"({inner}){newick_quote(name)}"  # internal node label


lineages_path = Path(snakemake.input["lineages"])
newick_path   = Path(snakemake.output["newick"])
# pdf_path      = Path(snakemake.output["pdf"])
nodes_path    = Path(snakemake.output["nodes"])

# read and sanitize
rows = []
with lineages_path.open() as fh:
    for line in fh:
        line = line.strip()
        if not line:
            continue
        parts = [p.strip() for p in line.split(";") if p.strip()]
        # fail fast on trivially bad lines
        if len(parts) < 2:
            raise ValueError(f"Lineage too short: {line}")
        rows.append(parts)

# build trie
root = OrderedDict()
for parts in rows:
    insert_path(root, parts)

# write Newick
nwk = to_newick(root, None)
newick_path.write_text(nwk)

# nodes table (deterministic DFS)
def walk(node, depth, acc, parent):
    for name, child in sorted(node.items(), key=lambda kv: kv[0]):
        is_leaf = len(child) == 0
        acc.append({"name": name, "depth": depth, "is_leaf": is_leaf, "parent": parent})
        walk(child, depth+1, acc, name)

acc = []
walk(root, 0, acc, parent=None)
pd.DataFrame(acc).to_csv(nodes_path, sep="\t", index=False)

# # quick PDF render
# tree = Phylo.read(StringIO(nwk), "newick")
# fig = plt.figure(figsize=(8, 8))#max(4, 0.3 * tree.count_terminals())))
# ax = fig.add_subplot(1, 1, 1)
# Phylo.draw(tree, axes=ax, do_show=False)   # <- key change
# fig.tight_layout()
# fig.savefig(pdf_path, bbox_inches="tight")
# plt.close(fig)