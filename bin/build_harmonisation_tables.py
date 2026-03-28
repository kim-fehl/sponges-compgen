#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from Bio import SeqIO

from common import open_maybe_gzip, parse_gff_attributes, parse_normalized_protein_id, sanitize_token, write_tsv


def feature_rows_from_gff(sample_id: str, gff_path: Path) -> tuple[list[dict], list[dict], list[dict]]:
    genes: list[dict] = []
    transcripts: list[dict] = []
    features: list[dict] = []
    with open_maybe_gzip(gff_path, "rt") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            seqid, source, feature_type, start, end, score, strand, phase, attrs_text = line.rstrip("\n").split("\t", 8)
            attrs = parse_gff_attributes(attrs_text)
            row = {
                "sample_id": sample_id,
                "seqid": seqid,
                "source": source,
                "feature_type": feature_type,
                "start": start,
                "end": end,
                "score": score,
                "strand": strand,
                "phase": phase,
                "feature_id": attrs.get("ID", ""),
                "gene_id": attrs.get("gene_id", attrs.get("gene", "")),
                "transcript_id": attrs.get("transcript_id", attrs.get("Parent", "")),
                "parent_id": attrs.get("Parent", ""),
                "attributes": attrs_text,
            }
            features.append(row)
            lowered = feature_type.lower()
            if lowered in {"gene", "pseudogene"}:
                genes.append(
                    {
                        "sample_id": sample_id,
                        "gene_id": row["gene_id"] or row["feature_id"],
                        "feature_id": row["feature_id"],
                        "seqid": seqid,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "source": source,
                    }
                )
            if lowered in {"transcript", "mrna"}:
                transcripts.append(
                    {
                        "sample_id": sample_id,
                        "transcript_id": row["transcript_id"] or row["feature_id"],
                        "gene_id": row["gene_id"],
                        "feature_id": row["feature_id"],
                        "seqid": seqid,
                        "start": start,
                        "end": end,
                        "strand": strand,
                        "source": source,
                    }
                )
    return genes, transcripts, features


def protein_rows_from_fasta(sample_id: str, species: str, tax_class: str, source_name: str, fasta_path: Path) -> list[dict]:
    rows: list[dict] = []
    for record in SeqIO.parse(fasta_path, "fasta"):
        parsed = parse_normalized_protein_id(record.id)
        rows.append(
            {
                "sample_id": sample_id,
                "species": species,
                "tax_class": tax_class,
                "source": source_name,
                "protein_id": record.id,
                "transcript_id": parsed["transcript_id"],
                "gene_id": parsed["gene_id"],
                "annotation_source": parsed["annotation_source"],
                "isoform": parsed["isoform"],
                "length": len(record.seq),
            }
        )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description="Build per-sample harmonisation tables.")
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--species", required=True)
    parser.add_argument("--tax-class", required=True)
    parser.add_argument("--source", required=True)
    parser.add_argument("--genome", required=True, type=Path)
    parser.add_argument("--gff", required=True, type=Path)
    parser.add_argument("--protein-fasta", required=True, type=Path)
    parser.add_argument("--transcript-fasta", required=True, type=Path)
    parser.add_argument("--cds-fasta", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()

    sample_dir = args.outdir
    sample_dir.mkdir(parents=True, exist_ok=True)

    sample_rows = [
        {
            "sample_id": args.sample_id,
            "species": args.species,
            "tax_class": args.tax_class,
            "source": args.source,
            "genome_fasta": str(args.genome.resolve()),
            "gff": str(args.gff.resolve()),
            "transcript_fasta": str(args.transcript_fasta.resolve()),
            "cds_fasta": str(args.cds_fasta.resolve()),
            "protein_fasta": str(args.protein_fasta.resolve()),
            "sample_slug": sanitize_token(args.sample_id),
        }
    ]
    write_tsv(sample_dir / "sample.tsv", sample_rows, list(sample_rows[0].keys()))

    genes, transcripts, features = feature_rows_from_gff(args.sample_id, args.gff)
    proteins = protein_rows_from_fasta(args.sample_id, args.species, args.tax_class, args.source, args.protein_fasta)

    write_tsv(
        sample_dir / "genes.tsv",
        genes,
        ["sample_id", "gene_id", "feature_id", "seqid", "start", "end", "strand", "source"],
    )
    write_tsv(
        sample_dir / "transcripts.tsv",
        transcripts,
        ["sample_id", "transcript_id", "gene_id", "feature_id", "seqid", "start", "end", "strand", "source"],
    )
    write_tsv(
        sample_dir / "features.tsv",
        features,
        [
            "sample_id",
            "seqid",
            "source",
            "feature_type",
            "start",
            "end",
            "score",
            "strand",
            "phase",
            "feature_id",
            "gene_id",
            "transcript_id",
            "parent_id",
            "attributes",
        ],
    )
    write_tsv(
        sample_dir / "proteins.tsv",
        proteins,
        [
            "sample_id",
            "species",
            "tax_class",
            "source",
            "protein_id",
            "transcript_id",
            "gene_id",
            "annotation_source",
            "isoform",
            "length",
        ],
    )


if __name__ == "__main__":
    main()
