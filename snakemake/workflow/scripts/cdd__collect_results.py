#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path
import pandas as pd

feats_tsv = Path(snakemake.input["feats"])
hits_tsv  = Path(snakemake.input["hits"])
out_tsv   = Path(snakemake.output[0])

# Load, ignoring comment lines
feats = pd.read_csv(feats_tsv, sep="\t", skiprows=7, skip_blank_lines=True, dtype=str).fillna("")
hits  = pd.read_csv(hits_tsv,  sep="\t", skiprows=7, skip_blank_lines=True, dtype=str).fillna("")

feats["Query"] = feats["Query"].str.extract(r">([\w\.\-]+)")[0]
hits["Query"] = hits["Query"].str.extract(r">([\w\.\-]+)")[0]

# Required columns
req_feats = ["Query", "Type", "Title", "coordinates", "source domain"]
req_hits  = ["Query", "PSSM-ID", "Accession", "Short name"]
missing_f = [c for c in req_feats if c not in feats.columns]
missing_h = [c for c in req_hits  if c not in hits.columns]
if missing_f:
    raise SystemExit(f"Missing required columns in feats: {missing_f}")
if missing_h:
    raise SystemExit(f"Missing required columns in hits: {missing_h}")

# Ensure (Query, PSSM-ID) is unique in hits (so feats->hits is many-to-one)
hits_sub = hits[req_hits].copy()
dups = hits_sub.duplicated(subset=["Query", "PSSM-ID"], keep=False)
if dups.any():
    bad = (hits_sub.loc[dups, ["Query", "PSSM-ID"]]
           .value_counts()
           .reset_index(name="n")
           .sort_values("n", ascending=False)
           .head(10))
    raise SystemExit(
        "Right table not unique on (Query, PSSM-ID); cannot do m:1 merge.\n"
        "Top offending keys (showing up to 10):\n" + bad.to_string(index=False)
    )

# Join feats → hits on (Query, source domain) = (Query, PSSM-ID)
merged = (
    feats.merge(
        hits_sub.rename(columns={"Short name": "Short_name"}),
        how="left",
        left_on=["Query", "source domain"],
        right_on=["Query", "PSSM-ID"],
        validate="m:1",
    )
    .rename(columns={"source domain": "source_domain"})
)

for col in ["Accession", "Short_name"]:
    merged[col] = merged[col].replace("nan", "").fillna("")

merged["domain_annot"] = merged.apply(
    lambda r: f"{r['Accession']} | {r['Short_name']} | {r['Title']}"
    if r["Accession"] and r["Short_name"] else r["Title"],
    axis=1
)


# Stable column order; extras kept at end
cols = [
    "Query", "Type", "Title",
    "coordinates",
    "source_domain", "PSSM-ID",
    "Accession", "Short_name",
    "domain_annot",
]
final_cols = [c for c in cols if c in merged.columns] + [c for c in merged.columns if c not in cols]
merged[final_cols].to_csv(out_tsv, sep="\t", index=False)
