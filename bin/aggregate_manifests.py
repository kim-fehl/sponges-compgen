#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from common import ensure_columns, write_csv


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        return list(reader.fieldnames or []), rows


def aggregate(inputs: list[Path], output: Path) -> None:
    fieldnames: list[str] | None = None
    rows: list[dict[str, str]] = []
    for path in inputs:
        cols, part_rows = read_tsv(path)
        if fieldnames is None:
            fieldnames = cols
        elif cols != fieldnames:
            raise SystemExit(f"{path}: field order does not match aggregation schema")
        rows.extend(part_rows)
    write_csv(output, rows, fieldnames or [])


def main() -> None:
    parser = argparse.ArgumentParser(description="Aggregate per-sample TSV manifests into workflow-level CSV manifests.")
    parser.add_argument("--samples", nargs="+", type=Path, required=True)
    parser.add_argument("--genes", nargs="+", type=Path, required=True)
    parser.add_argument("--transcripts", nargs="+", type=Path, required=True)
    parser.add_argument("--proteins", nargs="+", type=Path, required=True)
    parser.add_argument("--features", nargs="+", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    aggregate(args.samples, args.outdir / "samples.csv")
    aggregate(args.genes, args.outdir / "genes.csv")
    aggregate(args.transcripts, args.outdir / "transcripts.csv")
    aggregate(args.proteins, args.outdir / "proteins.csv")
    aggregate(args.features, args.outdir / "features.csv")


if __name__ == "__main__":
    main()
