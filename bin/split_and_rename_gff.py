#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from common import parse_gff_attributes


def main() -> None:
    parser = argparse.ArgumentParser(description="Split a representative GFF into one CDS-only file per transcript.")
    parser.add_argument("--gff", required=True, type=Path)
    parser.add_argument("--rename-map", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()

    rename = {}
    with open(args.rename_map, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            rename[row["transcript_id"]] = row["new_header"]

    args.outdir.mkdir(parents=True, exist_ok=True)
    output_handles = {}
    try:
        with open(args.gff, encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t", 8)
                if len(parts) != 9 or parts[2] != "CDS":
                    continue
                attrs = parse_gff_attributes(parts[8])
                transcript_id = attrs.get("transcript_id")
                if not transcript_id:
                    parent = attrs.get("Parent", "")
                    transcript_id = parent.split(",")[0].strip()
                    if transcript_id.startswith("rna-"):
                        transcript_id = transcript_id[4:]
                if not transcript_id:
                    continue
                new_id = rename.get(transcript_id, transcript_id)
                attrs["transcript_id"] = new_id
                parts[8] = ";".join(f"{key}={value}" for key, value in attrs.items())
                target = args.outdir / f"{new_id}.gff"
                if target not in output_handles:
                    output_handles[target] = open(target, "w", encoding="utf-8")
                output_handles[target].write("\t".join(parts) + "\n")
    finally:
        for handle in output_handles.values():
            handle.close()


if __name__ == "__main__":
    main()
