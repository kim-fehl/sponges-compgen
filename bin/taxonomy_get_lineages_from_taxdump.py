#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
import sys
import tarfile
from pathlib import Path


def parse_names(stream):
    taxid_to_name = {}
    name_to_taxid = {}
    for raw in stream:
        parts = [part.strip() for part in raw.decode("utf-8").split("|")]
        if len(parts) < 4:
            continue
        taxid, name_txt, _, name_class = parts[0], parts[1], parts[2], parts[3]
        if name_class == "scientific name":
            taxid_int = int(taxid)
            taxid_to_name[taxid_int] = name_txt
            name_to_taxid[name_txt.lower()] = taxid_int
    return taxid_to_name, name_to_taxid


def parse_nodes(stream):
    parent = {}
    for raw in stream:
        parts = [part.strip() for part in raw.decode("utf-8").split("|")]
        if len(parts) < 2:
            continue
        parent[int(parts[0])] = int(parts[1])
    return parent


def lineage(taxid: int, parent_map: dict[int, int]) -> list[int]:
    result = []
    current = taxid
    while True:
        result.append(current)
        parent = parent_map.get(current, current)
        if parent == current:
            break
        current = parent
    return list(reversed(result))


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract taxonomy lineages from an NCBI taxdump archive.")
    parser.add_argument("--taxdump", required=True, type=Path)
    parser.add_argument("--species-csv", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    if not tarfile.is_tarfile(args.taxdump):
        raise SystemExit(f"{args.taxdump}: not a valid taxdump archive")

    with tarfile.open(args.taxdump, "r:*") as archive:
        names_stream = archive.extractfile("names.dmp")
        nodes_stream = archive.extractfile("nodes.dmp")
        if names_stream is None or nodes_stream is None:
            raise SystemExit("taxdump archive must contain names.dmp and nodes.dmp")
        taxid_to_name, name_to_taxid = parse_names(names_stream)
        parent_map = parse_nodes(nodes_stream)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.species_csv, newline="", encoding="utf-8") as csv_handle, open(args.output, "w", encoding="utf-8") as out_handle:
        reader = csv.DictReader(csv_handle)
        if "species" not in (reader.fieldnames or []):
            raise SystemExit(f"{args.species_csv}: missing 'species' column")
        for row in reader:
            species = row["species"].strip()
            taxid = name_to_taxid.get(species.lower())
            if taxid is None:
                print(f"Warning: '{species}' not found in taxdump", file=sys.stderr)
                out_handle.write("\n")
                continue
            names = [taxid_to_name.get(node_id, str(node_id)) for node_id in lineage(taxid, parent_map)]
            out_handle.write(";".join(names) + "\n")


if __name__ == "__main__":
    main()
