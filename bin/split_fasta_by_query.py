#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO

from common import sanitize_token


def main() -> None:
    parser = argparse.ArgumentParser(description="Split representative FASTA into one file per query/gene.")
    parser.add_argument("--fasta", required=True, type=Path)
    parser.add_argument("--representatives", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()

    sequences = {record.id: record for record in SeqIO.parse(args.fasta, "fasta")}
    ids_by_gene: dict[str, list[str]] = defaultdict(list)
    with open(args.representatives, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            ids_by_gene[row["gene_name"]].append(row["transcript_id"])

    args.outdir.mkdir(parents=True, exist_ok=True)
    manifest = []
    for gene_name, transcript_ids in ids_by_gene.items():
        output = args.outdir / f"{sanitize_token(gene_name)}.raw.faa"
        with open(output, "w", encoding="utf-8") as handle:
            for transcript_id in transcript_ids:
                if transcript_id in sequences:
                    SeqIO.write(sequences[transcript_id], handle, "fasta")
        manifest.append({"gene_name": gene_name, "fasta": str(output.resolve())})

    with open(args.outdir / "manifest.tsv", "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["gene_name", "fasta"], delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest)


if __name__ == "__main__":
    main()
