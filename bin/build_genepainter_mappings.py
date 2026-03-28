#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from common import normalized_species_prefix, sanitize_token, write_tsv


def main() -> None:
    parser = argparse.ArgumentParser(description="Build GenePainter rename and species maps from representative hits.")
    parser.add_argument("--representatives", required=True, type=Path)
    parser.add_argument("--species-map", required=True, type=Path)
    parser.add_argument("--rename-map", required=True, type=Path)
    parser.add_argument("--metadata-map", required=True, type=Path)
    args = parser.parse_args()

    rename_rows = []
    metadata_rows = []
    seen = set()
    with open(args.representatives, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            transcript_id = row["transcript_id"]
            if transcript_id in seen:
                continue
            species_prefix = normalized_species_prefix(row["species"])
            new_header = f"{species_prefix}.{sanitize_token(row['gene_name'])}.{sanitize_token(transcript_id)}"
            rename_rows.append({"transcript_id": transcript_id, "new_header": new_header})
            metadata_rows.append(
                {
                    "transcript_id": transcript_id,
                    "new_header": new_header,
                    "species": row["species"],
                    "class": row["class"],
                    "gene_name": row["gene_name"],
                }
            )
            seen.add(transcript_id)

    args.species_map.parent.mkdir(parents=True, exist_ok=True)
    with open(args.species_map, "w", encoding="utf-8") as handle:
        for row in metadata_rows:
            handle.write(f'{row["new_header"]}:"{row["species"]}"\n')

    write_tsv(args.rename_map, rename_rows, ["transcript_id", "new_header"])
    write_tsv(args.metadata_map, metadata_rows, ["transcript_id", "new_header", "species", "class", "gene_name"])


if __name__ == "__main__":
    main()
