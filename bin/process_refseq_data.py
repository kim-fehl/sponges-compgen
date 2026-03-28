#!/usr/bin/env python3

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path

from Bio import SeqIO
from flashtext import KeywordProcessor


def process_refseq_data(
    faa_in: Path,
    gff_in: Path,
    map_tsv: Path,
    gff_out: Path,
    faa_out: Path,
    sample: str,
) -> None:
    records = []
    mrna_info: dict[str, tuple[str, str, str]] = {}
    mapping: list[tuple[str, str, str, str]] = []
    seen: set[str] = set()

    with open(gff_in, encoding="utf-8") as gff_handle:
        for line in gff_handle:
            records.append(line)
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t", 8)
            _, _, feature, _, _, _, _, _, attrs = cols
            attr = {}
            for item in attrs.split(";"):
                if not item or "=" not in item:
                    continue
                key, value = item.split("=", 1)
                attr[key] = value
            if feature == "mRNA":
                tid = attr.get("transcript_id")
                if not tid:
                    continue
                gene_id = re.sub(r".*GeneID:(\d+).*", r"\1", attrs)
                product = attr.get("product", "").replace("%2C", ",").replace("%25", "%")
                iso = "X0"
                match = re.search(r"variant X(\d+)", product)
                if match:
                    iso = f"X{match.group(1)}"
                mrna_info[tid] = (gene_id, iso, product)
            elif feature == "CDS":
                protein_id = attr.get("protein_id")
                parent = attr.get("Parent", "")
                if parent.startswith("rna-"):
                    parent = parent[4:]
                if protein_id and parent in mrna_info and protein_id not in seen:
                    gene_id, iso, product = mrna_info[parent]
                    base = re.sub(r"\.\d+$", "", protein_id)
                    new_id = f"{sample}.{base}.{gene_id}.{iso}"
                    mapping.append((parent, protein_id, new_id, product))
                    seen.add(protein_id)

    map_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(map_tsv, "w", encoding="utf-8") as handle:
        handle.write("transcript_id\tprotein_id\tnew_transcript_ID\tprotein_descr\n")
        for transcript_id, protein_id, new_id, product in mapping:
            handle.write(f"{transcript_id}\t{protein_id}\t{new_id}\t{product}\n")

    replacer = KeywordProcessor(case_sensitive=True)
    for transcript_id, _, new_id, _ in mapping:
        for tag in ("ID", "Parent", "Name", "transcript_id"):
            replacer.add_keyword(f"{tag}={transcript_id}", f"{tag}={new_id}")
            replacer.add_keyword(f"{tag}=rna-{transcript_id}", f"{tag}=rna-{new_id}")
        replacer.add_keyword(transcript_id, new_id)
        replacer.add_keyword(f"rna-{transcript_id}", f"rna-{new_id}")

    with gzip.open(gff_out, "wt", encoding="utf-8") as out_handle:
        for line in records:
            if line.startswith("#") or not line.strip():
                out_handle.write(line)
                continue
            parts = line.rstrip("\n").split("\t", 8)
            if parts[2] == "cDNA_match":
                continue
            parts[8] = replacer.replace_keywords(parts[8])
            out_handle.write("\t".join(parts) + "\n")

    protein_map = {protein_id: new_id for _, protein_id, new_id, _ in mapping}
    with open(faa_in, encoding="utf-8") as in_handle, open(faa_out, "w", encoding="utf-8") as out_handle:
        for record in SeqIO.parse(in_handle, "fasta"):
            original = record.id.split()[0]
            if original in protein_map:
                record.id = protein_map[original]
                record.name = protein_map[original]
                record.description = ""
            SeqIO.write(record, out_handle, "fasta")


def main() -> None:
    parser = argparse.ArgumentParser(description="Normalize RefSeq protein and GFF identifiers.")
    parser.add_argument("--faa-in", required=True, type=Path)
    parser.add_argument("--gff-in", required=True, type=Path)
    parser.add_argument("--map-tsv", required=True, type=Path)
    parser.add_argument("--gff-out", required=True, type=Path)
    parser.add_argument("--faa-out", required=True, type=Path)
    parser.add_argument("--sample", required=True)
    args = parser.parse_args()
    process_refseq_data(args.faa_in, args.gff_in, args.map_tsv, args.gff_out, args.faa_out, args.sample)


if __name__ == "__main__":
    main()
