#!/usr/bin/env python3

from snakemake.script import Snakemake
import pandas as pd

def process_blast_hits(input_file, output_file, species_meta_file, blast_fields, mode, max_gene_results=1):
    """
    Process BLAST hits with different filtering modes

    Parameters:
    -----------
    input_file : str
        Path to raw BLAST results TSV file
    output_file : str
        Path to output processed BLAST results
    species_meta_file : str
        Path to species metadata CSV file
    blast_fields : list
        List of BLAST output field names
    mode : str
        Filtering mode: 'collapse_genes', 'select_representatives', or 'count_genes'
    max_gene_results : int
        Max number of genes to keep per species for each query when selecting representatives
    """
    print(f"Processing BLAST hits in {mode} mode")
    df = pd.read_csv(input_file, sep='\t', header=None, names=blast_fields)
    species_meta = pd.read_csv(species_meta_file, sep=",", quotechar='"', escapechar='\\').set_index('sample_name')

    # Check if the sseqid follows our 4-part naming convention: species.software.gene.transcript
    parts_count = df['sseqid'].str.count('\\.') + 1
    invalid_ids = df.loc[parts_count != 4, 'sseqid'].unique()
    if len(invalid_ids) > 0:
        error_msg = "ERROR: Found sequence IDs that don't follow the required 4-part naming convention:\n"
        error_msg += "Sequence IDs must be in format: species.annotation.gene.isoform\n"
        error_msg += f"Examples of problematic IDs: {list(invalid_ids[:3])}\n"
        error_msg += "Please ensure all input FASTA files follow this convention."
        raise Exception(error_msg)

    df[['genome','software','sseqid_gene','sseqid_transcript']] = df['sseqid'].str.split('.', expand=True)
    df['len_diff'] = (df['length'] - df['qlen']).abs()

    df_sorted = df.sort_values(
        by=['qseqid','genome','pident','len_diff','sseqid'],
        ascending=[True,True,False,True,True]
    )

    if mode == 'collapse_genes' or mode == 'count_genes':
        # Collapse to gene level: keep best transcript per gene
        df_processed = df_sorted.drop_duplicates(subset=['qseqid','genome','sseqid_gene'], keep='first')
    elif mode == 'select_representatives':
        # Select representatives: up to N genes per species for each query
        # First collapse to gene level (best transcript per gene), then take top N per (qseqid, genome)
        df_gene_best = df_sorted.drop_duplicates(subset=['qseqid','genome','sseqid_gene'], keep='first')
        n = 1 if pd.isna(max_gene_results) else int(max(1, int(max_gene_results)))
        df_processed = df_gene_best.groupby(['qseqid', 'genome'], as_index=False, sort=False).head(n)

    # Add species and class information
    df_processed = df_processed.merge(
        species_meta[['species', 'class']],
        left_on='genome',
        right_index=True,
        how='left'
    ).rename(columns={
        'qseqid': 'gene_name',
        'sseqid': 'transcript_id'
    })

    df_processed['len_diff'] = df_processed['slen'] - df_processed['qlen']
    meta_cols = ['gene_name', 'genome', 'species', 'class', 'transcript_id', 'len_diff']
    blast_cols = blast_fields[2:]  # Skip qseqid and sseqid which were renamed
    df_processed = df_processed[meta_cols + blast_cols]

    if mode == 'count_genes':
        gene_counts = df_processed.groupby(['gene_name', 'species']).size().reset_index(name='gene_count')
        df_processed = gene_counts.pivot(index='species', columns='gene_name', values='gene_count').fillna(0).astype(int)

        # Calculate missing count (number of genes with zero count for each species)
        df_processed['missing_count'] = (df_processed == 0).sum(axis=1)

        # Reset index to make species a regular column
        df_processed = df_processed.reset_index()

    df_processed.to_csv(output_file, sep='\t', index=False)

# When run as a script from Snakemake
if __name__ == "__main__":
    snakemake = globals()["snakemake"]

    process_blast_hits(
        input_file=snakemake.input[0],
        output_file=snakemake.output[0],
        species_meta_file=snakemake.config["sample_table"],
        blast_fields=snakemake.config["blast_fields"].split(),
        mode=snakemake.params.mode,
        max_gene_results=snakemake.config.get("max_gene_results", 1)
    )
