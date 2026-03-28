#!/usr/bin/env python3

from __future__ import annotations

import argparse
from collections import OrderedDict
from pathlib import Path

import pandas as pd


def insert_path(root, path):
    node = root
    for token in path:
        if token not in node:
            node[token] = OrderedDict()
        node = node[token]


def newick_quote(name: str | None) -> str:
    if name is None:
        return ""
    return "'" + name.replace("'", "''") + "'"


def to_newick(node, name=None):
    children = sorted(node.items(), key=lambda item: item[0])
    if not children:
        return newick_quote(name)
    inner = ",".join(to_newick(child, child_name) for child_name, child in children)
    if name is None:
        return f"({inner});"
    return f"({inner}){newick_quote(name)}"


def walk(node, depth, rows, parent_name):
    for name, child in sorted(node.items(), key=lambda item: item[0]):
        rows.append({"name": name, "depth": depth, "is_leaf": len(child) == 0, "parent": parent_name})
        walk(child, depth + 1, rows, name)


def main() -> None:
    parser = argparse.ArgumentParser(description="Build a cladogram Newick tree from semicolon-delimited lineages.")
    parser.add_argument("--lineages", required=True, type=Path)
    parser.add_argument("--newick", required=True, type=Path)
    parser.add_argument("--nodes", required=True, type=Path)
    args = parser.parse_args()

    root = OrderedDict()
    with open(args.lineages, encoding="utf-8") as handle:
        for line in handle:
            tokens = [item.strip() for item in line.strip().split(";") if item.strip()]
            if not tokens:
                continue
            if len(tokens) < 2:
                raise SystemExit(f"Invalid lineage: {line.strip()}")
            insert_path(root, tokens)

    args.newick.parent.mkdir(parents=True, exist_ok=True)
    args.newick.write_text(to_newick(root), encoding="utf-8")

    rows = []
    walk(root, 0, rows, parent_name=None)
    pd.DataFrame(rows).to_csv(args.nodes, sep="\t", index=False)


if __name__ == "__main__":
    main()
