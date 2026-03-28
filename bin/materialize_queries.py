#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from Bio import SeqIO

from common import ensure_columns, write_tsv


def load_queries(path: Path) -> list[dict[str, str]]:
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        ensure_columns(reader.fieldnames, ["query_id", "fasta", "record_id", "query_species", "query_class"], str(path))
        rows = list(reader)
    query_ids = [row["query_id"] for row in rows]
    if len(query_ids) != len(set(query_ids)):
        raise SystemExit(f"{path}: duplicate query_id values are not allowed")
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description="Materialize canonical query FASTA records from a query sheet.")
    parser.add_argument("--queries", required=True, type=Path)
    parser.add_argument("--output-fasta", required=True, type=Path)
    parser.add_argument("--output-table", required=True, type=Path)
    args = parser.parse_args()

    rows = load_queries(args.queries)
    metadata_rows: list[dict[str, str]] = []

    args.output_fasta.parent.mkdir(parents=True, exist_ok=True)
    found = set()
    with open(args.output_fasta, "w", encoding="utf-8") as fasta_handle:
        for row in rows:
            fasta_path = Path(row["fasta"])
            record_id = row["record_id"]
            match = None
            for record in SeqIO.parse(fasta_path, "fasta"):
                if record.id == record_id:
                    match = record
                    break
            if match is None:
                raise SystemExit(f"{fasta_path}: record_id '{record_id}' was not found")
            match.id = row["query_id"]
            match.name = row["query_id"]
            match.description = row.get("display_name", row["query_id"]).strip() or row["query_id"]
            SeqIO.write(match, fasta_handle, "fasta")
            metadata_rows.append(
                {
                    "query_id": row["query_id"],
                    "record_id": record_id,
                    "source_fasta": str(fasta_path),
                    "query_species": row["query_species"],
                    "query_class": row["query_class"],
                    "display_name": row.get("display_name", row["query_id"]),
                }
            )
            found.add(row["query_id"])

    if len(found) != len(rows):
        raise SystemExit("Not all queries were materialized")

    write_tsv(
        args.output_table,
        metadata_rows,
        ["query_id", "record_id", "source_fasta", "query_species", "query_class", "display_name"],
    )


if __name__ == "__main__":
    main()
