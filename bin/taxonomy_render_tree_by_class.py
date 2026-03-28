#!/usr/bin/env python3

from __future__ import annotations

import argparse
from io import StringIO
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from Bio import Phylo
from Bio.Phylo.PhyloXML import BranchColor
from matplotlib.lines import Line2D


def leaf_species_name(name: str | None) -> str:
    text = "" if name is None else str(name)
    if len(text) >= 2 and text[0] == text[-1] == "'":
        text = text[1:-1].replace("''", "'")
    return text.replace("_", " ").strip()


def main() -> None:
    parser = argparse.ArgumentParser(description="Render a taxonomy tree colored by class.")
    parser.add_argument("--newick", required=True, type=Path)
    parser.add_argument("--samples", required=True, type=Path)
    parser.add_argument("--pdf", required=True, type=Path)
    parser.add_argument("--legend", required=True, type=Path)
    args = parser.parse_args()

    df = pd.read_csv(args.samples)
    for column in ("species", "tax_class"):
        if column not in df.columns:
            raise SystemExit(f"{args.samples}: missing required column '{column}'")
    df = df[["species", "tax_class"]].dropna()
    dupes = df.groupby("species")["tax_class"].nunique()
    bad = dupes[dupes > 1]
    if not bad.empty:
        raise SystemExit(f"Multiple classes per species not allowed: {list(bad.index)}")
    species_to_class = dict(zip(df["species"], df["tax_class"]))

    tree = Phylo.read(StringIO(args.newick.read_text(encoding="utf-8")), "newick")
    classes = sorted(set(species_to_class.values()))
    palette = [
        "#1f77b4",
        "#ff7f0e",
        "#2ca02c",
        "#d62728",
        "#9467bd",
        "#8c564b",
        "#e377c2",
        "#7f7f7f",
        "#bcbd22",
        "#17becf",
    ]
    class_to_color = dict(zip(classes, palette[: len(classes)]))
    neutral = "#444444"

    def annotate_colors(clade):
        if clade.is_terminal():
            species = leaf_species_name(clade.name)
            klass = species_to_class[species]
            rgb = [int(255 * value) for value in plt.matplotlib.colors.to_rgb(class_to_color[klass])]
            clade.color = BranchColor(*rgb)
            return {klass}
        child_sets = [annotate_colors(child) for child in clade.clades]
        union = set().union(*child_sets)
        color = class_to_color[next(iter(union))] if len(union) == 1 else neutral
        rgb = [int(255 * value) for value in plt.matplotlib.colors.to_rgb(color)]
        clade.color = BranchColor(*rgb)
        return union

    annotate_colors(tree.root)

    label_colors = {}
    for tip in tree.get_terminals():
        species = leaf_species_name(tip.name)
        label_colors[tip.name] = class_to_color[species_to_class[species]]

    fig = plt.figure(figsize=(8, max(4, 0.3 * tree.count_terminals())))
    axis = fig.add_subplot(1, 1, 1)
    Phylo.draw(
        tree,
        axes=axis,
        do_show=False,
        label_func=lambda clade: clade.name if clade.is_terminal() else None,
        label_colors=label_colors,
    )
    axis.set_axis_off()
    handles = [Line2D([0], [0], color=class_to_color[name], lw=4, label=name) for name in classes]
    handles.append(Line2D([0], [0], color=neutral, lw=4, label="Mixed clade"))
    axis.legend(handles=handles, loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False, title="Class")
    fig.tight_layout()
    args.pdf.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.pdf, bbox_inches="tight")
    plt.close(fig)

    pd.DataFrame({"tax_class": classes, "color": [class_to_color[name] for name in classes]}).to_csv(
        args.legend, sep="\t", index=False
    )


if __name__ == "__main__":
    main()
