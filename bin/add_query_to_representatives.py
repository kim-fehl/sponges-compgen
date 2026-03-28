#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from Bio import SeqIO


def add_query_to_representatives(
    rep_fasta: Path,
    rep_table: Path,
    query_fasta: Path,
    query_table: Path,
    output_fasta: Path,
    output_table: Path,
) -> None:
    rep_df = pd.read_csv(rep_table, sep="\t")
    queries = pd.read_csv(query_table, sep="\t")
    query_meta = {row["query_id"]: row for _, row in queries.iterrows()}
    query_entries = []

    output_fasta.parent.mkdir(parents=True, exist_ok=True)
    with open(output_fasta, "w", encoding="utf-8") as out_fasta:
        for record in SeqIO.parse(rep_fasta, "fasta"):
            SeqIO.write(record, out_fasta, "fasta")

        for record in SeqIO.parse(query_fasta, "fasta"):
            if record.id not in query_meta:
                raise SystemExit(f"Query FASTA record '{record.id}' does not exist in {query_table}")
            meta = query_meta[record.id]
            SeqIO.write(record, out_fasta, "fasta")
            query_entries.append(
                {
                    "gene_name": record.id,
                    "genome": "query",
                    "species": meta["query_species"],
                    "class": meta["query_class"],
                    "transcript_id": record.id,
                    "gene_id": record.id,
                    "len_diff": 0,
                    "qcovhsp": 100,
                    "pident": 100,
                    "ppos": 100,
                    "length": len(record.seq),
                    "qlen": len(record.seq),
                    "slen": len(record.seq),
                    "qstart": 1,
                    "qend": len(record.seq),
                    "sstart": 1,
                    "send": len(record.seq),
                    "mismatch": 0,
                    "gapopen": 0,
                    "evalue": 0.0,
                    "bitscore": float("inf"),
                }
            )

    query_df = pd.DataFrame(query_entries)
    for column in rep_df.columns:
        if column not in query_df.columns:
            query_df[column] = None
    combined = pd.concat([rep_df, query_df[rep_df.columns]], ignore_index=True)
    combined.to_csv(output_table, sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description="Add canonical queries to representative FASTA and table.")
    parser.add_argument("--rep-fasta", required=True, type=Path)
    parser.add_argument("--rep-table", required=True, type=Path)
    parser.add_argument("--query-fasta", required=True, type=Path)
    parser.add_argument("--query-table", required=True, type=Path)
    parser.add_argument("--output-fasta", required=True, type=Path)
    parser.add_argument("--output-table", required=True, type=Path)
    args = parser.parse_args()
    add_query_to_representatives(
        rep_fasta=args.rep_fasta,
        rep_table=args.rep_table,
        query_fasta=args.query_fasta,
        query_table=args.query_table,
        output_fasta=args.output_fasta,
        output_table=args.output_table,
    )


if __name__ == "__main__":
    main()
