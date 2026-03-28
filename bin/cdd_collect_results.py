#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description="Join CDD feats and hits tables into a clean annotation table.")
    parser.add_argument("--feats", required=True, type=Path)
    parser.add_argument("--hits", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    feats = pd.read_csv(args.feats, sep="\t", skiprows=7, skip_blank_lines=True, dtype=str).fillna("")
    hits = pd.read_csv(args.hits, sep="\t", skiprows=7, skip_blank_lines=True, dtype=str).fillna("")

    feats["Query"] = feats["Query"].str.extract(r">([\w.\-]+)")[0]
    hits["Query"] = hits["Query"].str.extract(r">([\w.\-]+)")[0]

    required_feats = ["Query", "Type", "Title", "coordinates", "source domain"]
    required_hits = ["Query", "PSSM-ID", "Accession", "Short name"]
    for source, frame, columns in (("feats", feats, required_feats), ("hits", hits, required_hits)):
        missing = [column for column in columns if column not in frame.columns]
        if missing:
            raise SystemExit(f"{source}: missing required columns: {', '.join(missing)}")

    hits_sub = hits[required_hits].copy()
    duplicates = hits_sub.duplicated(subset=["Query", "PSSM-ID"], keep=False)
    if duplicates.any():
        raise SystemExit("CDD hits table must be unique on (Query, PSSM-ID)")

    merged = (
        feats.merge(
            hits_sub.rename(columns={"Short name": "Short_name"}),
            how="left",
            left_on=["Query", "source domain"],
            right_on=["Query", "PSSM-ID"],
            validate="m:1",
        )
        .rename(columns={"source domain": "source_domain"})
        .fillna("")
    )

    merged["domain_annot"] = merged.apply(
        lambda row: f"{row['Accession']} | {row['Short_name']} | {row['Title']}"
        if row["Accession"] and row["Short_name"]
        else row["Title"],
        axis=1,
    )
    merged.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
