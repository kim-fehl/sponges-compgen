#!/usr/bin/env python3

from snakemake.script import Snakemake
import pandas as pd

def process_blast_hits(input_file, output_file, species_meta_file, blast_fields, mode):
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
        Filtering mode: 'collapse_genes' or 'select_representatives'
    """
    print(f"Processing BLAST hits in {mode} mode")

    # Load results
    df = pd.read_csv(input_file, sep='\t', header=None, names=blast_fields)

    # Load species metadata
    species_meta = pd.read_csv(species_meta_file, sep=",", quotechar='"', escapechar='\\')
    species_meta = species_meta.set_index('sample_name')

    # Check if the sseqid follows our 4-part naming convention: species.software.gene.transcript
    parts_count = df['sseqid'].str.count('\\.') + 1
    invalid_ids = df.loc[parts_count != 4, 'sseqid'].unique()
    if len(invalid_ids) > 0:
        error_msg = "ERROR: Found sequence IDs that don't follow the required 4-part naming convention:\n"
        error_msg += "Sequence IDs must be in format: species.annotation.gene.isoform\n"
        error_msg += f"Examples of problematic IDs: {list(invalid_ids[:3])}\n"
        error_msg += "Please ensure all input FASTA files follow this convention."
        raise Exception(error_msg)

    # Split sseqid into fields
    df[['genome','software','sseqid_gene','sseqid_transcript']] = df['sseqid'].str.split('.', expand=True)

    # Compute length difference
    df['len_diff'] = (df['length'] - df['qlen']).abs()

    # Sort by relevant criteria
    df_sorted = df.sort_values(
        by=['qseqid','genome','pident','len_diff','sseqid'],
        ascending=[True,True,False,True,True]
    )

    if mode == 'collapse_genes':
        # Collapse to gene level: keep best transcript per gene
        df_processed = df_sorted.drop_duplicates(subset=['qseqid','genome','sseqid_gene'], keep='first')

    elif mode == 'select_representatives':
        # Select representatives: one per species for each query
        df_processed = df_sorted.drop_duplicates(subset=['qseqid','genome'], keep='first')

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

        # Compute length difference for comparison
        df_processed['len_diff'] = df_processed['slen'] - df_processed['qlen']

        # Reorder columns for representative output
        meta_cols = ['gene_name', 'genome', 'species', 'class', 'transcript_id', 'len_diff']
        blast_cols = blast_fields[2:] # Skip qseqid and sseqid which were renamed
        df_processed = df_processed[meta_cols + blast_cols]

    else:
        raise ValueError(f"Unknown processing mode: {mode}")

    # Write to output file
    df_processed.to_csv(output_file, sep='\t', index=False)
    print(f"Processed {len(df)} BLAST hits to {len(df_processed)} {mode} results")

# When run as a script from Snakemake
if __name__ == "__main__":
    snakemake = globals()["snakemake"]

    process_blast_hits(
        input_file=snakemake.input[0],
        output_file=snakemake.output[0],
        species_meta_file=snakemake.config["sample_table"],
        blast_fields=snakemake.config["blast_fields"].split(),
        mode=snakemake.params.mode
    )
