#!/usr/bin/env python3

from __future__ import annotations

import csv
import gzip
import json
import re
from pathlib import Path
from typing import Iterable


def open_maybe_gzip(path: str | Path, mode: str = "rt"):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, mode)
    return open(path, mode, encoding=None if "b" in mode else "utf-8")


def parse_gff_attributes(attr_text: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for raw_item in attr_text.strip().strip(";").split(";"):
        item = raw_item.strip()
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
        elif " " in item:
            key, value = item.split(" ", 1)
            value = value.strip().strip('"')
        else:
            key, value = item, ""
        attrs[key.strip()] = value.strip().strip('"')
    return attrs


def ensure_columns(fieldnames: Iterable[str] | None, required: list[str], source: str) -> None:
    names = set(fieldnames or [])
    missing = [column for column in required if column not in names]
    if missing:
        raise SystemExit(f"{source}: missing required columns: {', '.join(missing)}")


def read_csv_rows(path: str | Path) -> list[dict[str, str]]:
    with open(path, newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        return list(reader)


def write_tsv(path: str | Path, rows: list[dict], fieldnames: list[str]) -> None:
    output_path = Path(path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path: str | Path, rows: list[dict], fieldnames: list[str]) -> None:
    output_path = Path(path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def sanitize_token(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", text.strip())


def normalized_species_prefix(species: str) -> str:
    return sanitize_token(species.replace(" ", "_"))


def parse_normalized_protein_id(protein_id: str) -> dict[str, str]:
    parts = protein_id.split(".")
    record = {
        "protein_id": protein_id,
        "annotation_source": "",
        "gene_id": protein_id,
        "transcript_id": protein_id,
        "isoform": "",
    }
    if len(parts) >= 4:
        record["annotation_source"] = parts[1]
        record["gene_id"] = parts[2]
        record["isoform"] = parts[3]
    return record


def write_json(path: str | Path, payload: dict) -> None:
    output_path = Path(path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
