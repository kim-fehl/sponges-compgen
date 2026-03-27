#!/usr/bin/env python3
"""
taxonomy__get_lineages_from_taxdump.py

Universal script to extract semicolon-delimited taxonomy strings for species,
reading directly from a taxdump.tar.gz archive without manual extraction.

Usage (standalone):
    python taxonomy__get_lineages_from_taxdump.py \
        --taxdump /path/to/taxdump.tar.gz \
        --species-csv species.csv \
        --output taxonomy.txt

Usage (Snakemake script):
rule extract_taxonomy:
    input:
        species_csv="config/species.csv",
        taxonomy_dump="resources/taxonomy/taxdump.tar.gz"
    output:
        taxonomy="results/taxonomy.txt"
    script:
        "scripts/taxonomy__get_lineages_from_taxdump.py"

The species CSV must have a header with a column named "species".
Output: one taxonomy string per line, matching CSV order, no header.
"""
import sys
import csv
import tarfile

# Conditionally import argparse only if not running under Snakemake
if 'snakemake' not in globals():
    import argparse


def parse_names(stream):
    taxid2name = {}
    name2taxid = {}
    for raw in stream:
        line = raw.decode('utf-8')
        parts = [p.strip() for p in line.split('|')]
        if len(parts) < 4:
            continue
        taxid, name_txt, _, name_class = parts[0], parts[1], parts[2], parts[3]
        if name_class == 'scientific name':
            tid = int(taxid)
            taxid2name[tid] = name_txt
            name2taxid[name_txt.lower()] = tid
    return taxid2name, name2taxid


def parse_nodes(stream):
    parent = {}
    for raw in stream:
        line = raw.decode('utf-8')
        parts = [p.strip() for p in line.split('|')]
        if len(parts) < 2:
            continue
        tid, parent_tid = int(parts[0]), int(parts[1])
        parent[tid] = parent_tid
    return parent


def get_lineage(taxid, parent_map):
    lineage = []
    current = taxid
    while True:
        lineage.append(current)
        parent = parent_map.get(current, current)
        if current == parent:
            break
        current = parent
    return lineage[::-1]


def main():
    # Determine mode
    if 'snakemake' in globals():
        taxdump_path = snakemake.input.taxonomy_dump
        species_csv = snakemake.input.species_csv
        output_file = snakemake.output.taxonomy
    else:
        parser = argparse.ArgumentParser(
            description="Extract taxonomy strings from taxdump.tar.gz."
        )
        parser.add_argument(
            '--taxdump', required=True,
            help='Path to taxdump.tar.gz archive'
        )
        parser.add_argument(
            '--species-csv', dest='species_csv', required=True,
            help='CSV file with a "species" column'
        )
        parser.add_argument(
            '--output', dest='output_file', required=True,
            help='Output file for taxonomy strings'
        )
        args = parser.parse_args()
        taxdump_path = args.taxdump
        species_csv = args.species_csv
        output_file = args.output_file

    # Open archive
    if not tarfile.is_tarfile(taxdump_path):
        sys.exit("Error: taxdump must be a valid .tar.gz archive containing names.dmp and nodes.dmp")
    tar = tarfile.open(taxdump_path, 'r:*')
    names_stream = tar.extractfile('names.dmp')
    nodes_stream = tar.extractfile('nodes.dmp')
    if names_stream is None or nodes_stream is None:
        sys.exit("Error: names.dmp or nodes.dmp not found in archive")

    # Parse taxdump
    taxid2name, name2taxid = parse_names(names_stream)
    parent_map = parse_nodes(nodes_stream)
    names_stream.close()
    nodes_stream.close()

    # Process species CSV
    with open(species_csv, newline='') as csvfile, open(output_file, 'w') as out:
        reader = csv.DictReader(csvfile)
        if 'species' not in reader.fieldnames:
            sys.exit("Error: CSV must contain a 'species' column.")
        for row in reader:
            species = row['species'].strip()
            key = species.lower()
            if key not in name2taxid:
                print(f"Warning: '{species}' not found in taxdump", file=sys.stderr)
                out.write("\n")
                continue
            taxid = name2taxid[key]
            lineage_ids = get_lineage(taxid, parent_map)
            lineage_names = [taxid2name.get(tid, str(tid)) for tid in lineage_ids]
            out.write(';'.join(lineage_names) + '\n')

if __name__ == '__main__':
    main()
