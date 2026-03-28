#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

from Bio import SeqIO

from common import normalized_species_prefix


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract only records for the configured query species from a renamed FASTA.")
    parser.add_argument("--input-fasta", required=True, type=Path)
    parser.add_argument("--species", required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    prefix = normalized_species_prefix(args.species) + "."
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as handle:
        for record in SeqIO.parse(args.input_fasta, "fasta"):
            if record.id.startswith(prefix):
                SeqIO.write(record, handle, "fasta")


if __name__ == "__main__":
    main()
