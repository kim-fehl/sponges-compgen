#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract unique values from a table column, optionally filtered by another column.")
    parser.add_argument("--table", required=True, type=Path)
    parser.add_argument("--column", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--filter-column")
    parser.add_argument("--filter-value")
    args = parser.parse_args()

    seen = []
    with open(args.table, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            if args.filter_column and row.get(args.filter_column) != args.filter_value:
                continue
            value = row.get(args.column, "")
            if value and value not in seen:
                seen.append(value)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text("\n".join(seen) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
