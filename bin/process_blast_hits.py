#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import pandas as pd

from common import ensure_columns


def process_blast_hits(
    input_file: Path,
    output_file: Path,
    protein_table: Path,
    blast_fields: list[str],
    mode: str,
    max_gene_results: int,
) -> None:
    df = pd.read_csv(input_file, sep="\t", header=None, names=blast_fields)
    protein_sep = "\t" if protein_table.suffix == ".tsv" else ","
    proteins = pd.read_csv(protein_table, sep=protein_sep)
    required = ["protein_id", "sample_id", "species", "tax_class", "gene_id"]
    missing = [column for column in required if column not in proteins.columns]
    if missing:
        raise SystemExit(f"{protein_table}: missing required columns: {', '.join(missing)}")

    merged = df.merge(proteins, left_on="sseqid", right_on="protein_id", how="left", validate="m:1")
    if merged["sample_id"].isna().any():
        bad_ids = merged.loc[merged["sample_id"].isna(), "sseqid"].drop_duplicates().tolist()
        raise SystemExit(f"Protein IDs not found in protein table: {bad_ids[:10]}")

    merged["len_diff"] = (merged["length"] - merged["qlen"]).abs()
    merged = merged.sort_values(
        by=["qseqid", "sample_id", "pident", "len_diff", "sseqid"],
        ascending=[True, True, False, True, True],
    )

    if mode in {"collapse_genes", "count_genes"}:
        processed = merged.drop_duplicates(subset=["qseqid", "sample_id", "gene_id"], keep="first")
    elif mode == "select_representatives":
        gene_best = merged.drop_duplicates(subset=["qseqid", "sample_id", "gene_id"], keep="first")
        processed = gene_best.groupby(["qseqid", "sample_id"], as_index=False, sort=False).head(max_gene_results)
    else:
        raise SystemExit(f"Unsupported mode: {mode}")

    processed = processed.rename(
        columns={
            "qseqid": "gene_name",
            "sample_id": "genome",
            "tax_class": "class",
            "protein_id": "transcript_id",
        }
    )
    meta_cols = ["gene_name", "genome", "species", "class", "transcript_id", "gene_id", "len_diff"]
    blast_cols = [field for field in blast_fields[2:] if field in processed.columns]
    processed = processed[meta_cols + blast_cols]

    if mode == "count_genes":
        gene_counts = processed.groupby(["gene_name", "species"]).size().reset_index(name="gene_count")
        processed = gene_counts.pivot(index="species", columns="gene_name", values="gene_count").fillna(0).astype(int)
        processed["missing_count"] = (processed == 0).sum(axis=1)
        processed = processed.reset_index()

    processed.to_csv(output_file, sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description="Collapse or select BLAST hits using explicit protein metadata.")
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--protein-table", required=True, type=Path)
    parser.add_argument("--blast-fields", required=True, nargs="+")
    parser.add_argument("--mode", required=True, choices=["collapse_genes", "select_representatives", "count_genes"])
    parser.add_argument("--max-gene-results", type=int, default=1)
    args = parser.parse_args()

    process_blast_hits(
        input_file=args.input,
        output_file=args.output,
        protein_table=args.protein_table,
        blast_fields=args.blast_fields,
        mode=args.mode,
        max_gene_results=max(1, args.max_gene_results),
    )


if __name__ == "__main__":
    main()
