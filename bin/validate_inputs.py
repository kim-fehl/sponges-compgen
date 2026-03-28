#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from common import ensure_columns


def validate_sample_sheet(path: Path) -> None:
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        ensure_columns(reader.fieldnames, ["sample_id", "species", "tax_class", "source"], str(path))
        rows = list(reader)
    sample_ids = [row["sample_id"] for row in rows]
    if len(sample_ids) != len(set(sample_ids)):
        raise SystemExit(f"{path}: duplicate sample_id values are not allowed")

    for row in rows:
        source = row["source"]
        if source == "ASG":
            if not row.get("asg_sample_id"):
                raise SystemExit(f"{path}: ASG sample '{row['sample_id']}' is missing asg_sample_id")
        elif source == "RefSeq":
            if not row.get("refseq_accession"):
                raise SystemExit(f"{path}: RefSeq sample '{row['sample_id']}' is missing refseq_accession")
        elif source == "local":
            for column in ("genome_fasta", "gff", "protein_fasta"):
                value = row.get(column, "")
                if not value:
                    raise SystemExit(f"{path}: local sample '{row['sample_id']}' is missing {column}")
                if not Path(value).exists():
                    raise SystemExit(f"{path}: local sample '{row['sample_id']}' references missing file {value}")
        else:
            raise SystemExit(f"{path}: unsupported source '{source}' for sample '{row['sample_id']}'")


def validate_query_sheet(path: Path) -> None:
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        ensure_columns(reader.fieldnames, ["query_id", "fasta", "record_id", "query_species", "query_class"], str(path))
        rows = list(reader)
    query_ids = [row["query_id"] for row in rows]
    if len(query_ids) != len(set(query_ids)):
        raise SystemExit(f"{path}: duplicate query_id values are not allowed")
    for row in rows:
        fasta_path = Path(row["fasta"])
        if not fasta_path.exists():
            raise SystemExit(f"{path}: query '{row['query_id']}' references missing FASTA {fasta_path}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate strict sample and query sheet interfaces.")
    parser.add_argument("--samples", required=True, type=Path)
    parser.add_argument("--queries", type=Path)
    args = parser.parse_args()
    validate_sample_sheet(args.samples)
    if args.queries:
        validate_query_sheet(args.queries)


if __name__ == "__main__":
    main()
