#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from common import open_maybe_gzip, parse_gff_attributes


def keep_feature(attrs: dict[str, str], transcript_ids: set[str]) -> bool:
    if attrs.get("transcript_id") in transcript_ids:
        return True
    parent = attrs.get("Parent", "")
    for candidate in parent.split(","):
        token = candidate.strip()
        if token.startswith("rna-"):
            token = token[4:]
        if token in transcript_ids:
            return True
    feature_id = attrs.get("ID", "")
    if feature_id.startswith("rna-"):
        feature_id = feature_id[4:]
    return feature_id in transcript_ids


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract representative GFF features for a single sample.")
    parser.add_argument("--representatives", required=True, type=Path)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--gff", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    transcript_ids: set[str] = set()
    with open(args.representatives, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if row["genome"] == args.sample_id:
                transcript_ids.add(row["transcript_id"])
    if not transcript_ids:
        raise SystemExit(f"No representative transcript IDs found for sample '{args.sample_id}'")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as out_handle:
        with open_maybe_gzip(args.gff, "rt") as in_handle:
            for line in in_handle:
                if line.startswith("#"):
                    out_handle.write(line)
                    continue
                parts = line.rstrip("\n").split("\t", 8)
                if len(parts) != 9:
                    continue
                attrs = parse_gff_attributes(parts[8])
                if keep_feature(attrs, transcript_ids):
                    out_handle.write(line)


if __name__ == "__main__":
    main()
