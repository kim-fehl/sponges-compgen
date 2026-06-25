#!/usr/bin/env python3

from pathlib import Path
import re
import sys

from Bio import SeqIO


def parse_attributes(raw):
    attrs = {}
    for item in raw.strip().split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            key, value = item.split("=", 1)
        elif " " in item:
            key, value = item.split(None, 1)
            value = value.strip('"')
        else:
            continue
        attrs[key] = value
    return attrs


def format_attributes(attrs):
    return ";".join(f"{key}={value}" for key, value in attrs.items())


sample = snakemake.wildcards.sample
faa_in = Path(snakemake.input.faa)
gff_in = Path(snakemake.input.gff)
faa_out = Path(snakemake.output.faa)
gff_out = Path(snakemake.output.gff)

faa_out.parent.mkdir(parents=True, exist_ok=True)
gff_out.parent.mkdir(parents=True, exist_ok=True)

gff_lines = gff_in.read_text().splitlines()
transcript_map = {}

for line in gff_lines:
    if not line or line.startswith("#"):
        continue
    fields = line.split("\t")
    if len(fields) != 9 or fields[2].lower() not in {"mrna", "transcript"}:
        continue
    attrs = parse_attributes(fields[8])
    transcript_id = attrs.get("ID")
    gene_id = attrs.get("Parent") or attrs.get("gene_id")
    if transcript_id and gene_id:
        transcript_map[transcript_id] = (
            f"{sample}.local.{gene_id}.{transcript_id}"
        )

if not transcript_map:
    raise ValueError(f"No transcript-to-gene mappings found in {gff_in}")

with gff_out.open("w") as out:
    for line in gff_lines:
        if not line or line.startswith("#"):
            out.write(line + "\n")
            continue
        fields = line.split("\t")
        if len(fields) != 9:
            out.write(line + "\n")
            continue

        attrs = parse_attributes(fields[8])
        original_id = attrs.get("ID")
        parents = attrs.get("Parent", "").split(",") if attrs.get("Parent") else []
        mapped_parents = [transcript_map.get(parent, parent) for parent in parents]

        if original_id in transcript_map:
            attrs["ID"] = transcript_map[original_id]
            attrs["transcript_id"] = transcript_map[original_id]
        elif mapped_parents:
            attrs["Parent"] = ",".join(mapped_parents)
            mapped_transcript = next(
                (
                    mapped
                    for original, mapped in zip(parents, mapped_parents)
                    if mapped != original
                ),
                None,
            )
            if mapped_transcript:
                attrs["transcript_id"] = mapped_transcript

        fields[8] = format_attributes(attrs)
        out.write("\t".join(fields) + "\n")

with faa_out.open("w") as out:
    for record in SeqIO.parse(faa_in, "fasta"):
        original_id = record.id
        if original_id not in transcript_map:
            gene_match = re.search(r"(?:^|\s)gene=([^\s]+)", record.description)
            if not gene_match:
                raise ValueError(
                    f"FASTA transcript {original_id!r} has no matching GFF "
                    "transcript or gene= annotation"
                )
            gene_id = gene_match.group(1)
            transcript_map[original_id] = (
                f"{sample}.local.{gene_id}.{original_id}"
            )
            print(
                f"Warning: {original_id} is absent from the GFF; normalized "
                "the FASTA record using its gene= annotation",
                file=sys.stderr,
            )
        description = record.description[len(original_id):].lstrip()
        record.id = transcript_map[original_id]
        record.name = record.id
        record.description = description
        SeqIO.write(record, out, "fasta")
