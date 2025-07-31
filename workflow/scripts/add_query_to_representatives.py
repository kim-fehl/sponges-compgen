#!/usr/bin/env python3

import pandas as pd
import re
from Bio import SeqIO

def add_query_to_representatives(rep_fasta, rep_table, query_fasta, output_fasta, output_table, query_species, query_class):
    """
    Add query sequences to representative hits FASTA and table

    Parameters:
    -----------
    rep_fasta : str
        Path to representative hits FASTA file
    rep_table : str
        Path to representative hits table
    query_fasta : str
        Path to query FASTA file
    output_fasta : str
        Path to output combined FASTA file
    output_table : str
        Path to output combined table
    query_species : str
        Species name for query sequences
    query_class : str
        Taxonomic class for query sequences
    """
    # Read representative table
    rep_df = pd.read_csv(rep_table, sep='\t')

    # Create new entries for query sequences
    query_entries = []

    # First concatenate the FASTA files
    with open(output_fasta, 'w') as out_fasta:
        # Copy all representative sequences
        for record in SeqIO.parse(rep_fasta, 'fasta'):
            SeqIO.write(record, out_fasta, 'fasta')

        # Add query sequences and prepare table entries
        for record in SeqIO.parse(query_fasta, 'fasta'):
            # Write sequence to output FASTA
            SeqIO.write(record, out_fasta, 'fasta')

            # Parse gene name from FASTA header (expected format: >gene_id | NP_123456...)
            gene_match = re.match(r'^([^\|]+)', record.description)
            gene_name = gene_match.group(1).strip() if gene_match else record.id

            # Create table entry
            query_entries.append({
                'gene_name': gene_name,
                'genome': 'query',
                'species': query_species,
                'class': query_class,
                'transcript_id': record.id,
                'len_diff': 0,  # No length difference as this is the reference
                'qcovhsp': 100,  # Perfect coverage
                'pident': 100,   # Perfect identity
                'ppos': 100,     # Perfect positives
                'length': len(record.seq),
                'qlen': len(record.seq),
                'slen': len(record.seq),
                'qstart': 1,
                'qend': len(record.seq),
                'sstart': 1,
                'send': len(record.seq),
                'mismatch': 0,
                'gapopen': 0,
                'evalue': 0.0,
                'bitscore': float('inf')  # Arbitrary high bitscore
            })

    # Add query entries to the table
    query_df = pd.DataFrame(query_entries)

    # Ensure query_df has the same columns as rep_df
    for col in rep_df.columns:
        if col not in query_df.columns:
            query_df[col] = None

    # Combine and save table
    combined_df = pd.concat([rep_df, query_df], ignore_index=True)
    combined_df.to_csv(output_table, sep='\t', index=False)

    print(f"Added {len(query_entries)} query sequences to representatives")

# When run as a script from Snakemake
if __name__ == "__main__":
    snakemake = globals()["snakemake"]

    add_query_to_representatives(
        rep_fasta=snakemake.input.rep_fasta,
        rep_table=snakemake.input.rep_table,
        query_fasta=snakemake.input.query,
        output_fasta=snakemake.output.combined_fasta,
        output_table=snakemake.output.combined_table,
        query_species=snakemake.config["query_species"],
        query_class=snakemake.config["query_class"]
    )
