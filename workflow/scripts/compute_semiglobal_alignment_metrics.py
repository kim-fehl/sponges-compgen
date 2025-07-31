#!/usr/bin/env python3

import pandas as pd
import sys
import argparse
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices

# Load BLOSUM62 and configure a semi-global aligner
matrix = substitution_matrices.load("BLOSUM62")
aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.substitution_matrix = matrix
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5
# Free end gaps at both sequence termini
aligner.query_end_gap_score = 0
aligner.target_end_gap_score = 0

def semiglobal_identity_similarity(seq1: str, seq2: str):
    """
    Perform end-gap-free (semi-global) alignment of seq1 vs seq2, then
    compute % identity and % similarity over the shorter sequence.
    """
    s1 = seq1.upper()
    s2 = seq2.upper()
    # Identify any characters not in the BLOSUM62 alphabet
    invalid = set(s1).union(set(s2)) - set(matrix.alphabet)
    if invalid:
        raise ValueError(f"Invalid residues {invalid}")

    alignment = aligner.align(s1, s2)[0]
    aln1, aln2 = alignment[0], alignment[1]
    shorter_len = min(len(s1), len(s2))

    # Count exact matches
    matches = sum(1 for a, b in zip(aln1, aln2) if a == b and a != "-")
    # Count similar pairs (positive BLOSUM62 score)
    sim_count = sum(
        1
        for a, b in zip(aln1, aln2)
        if a != "-" and b != "-" and matrix[a, b] > 0
    )

    identity = round(matches / shorter_len * 100, 2)
    similarity = round(sim_count / shorter_len * 100, 2)
    return identity, similarity




def compute_semiglobal_metrics(subject_file, output_file, ref_species, rep_table_file=None):
    """Calculate semi-global alignment metrics relative to reference species

    Parameters:
    -----------
    subject_file : str
        Path to representative sequences FASTA file
    output_file : str
        Path to output TSV file
    ref_species : str
        Reference species to compare against
    rep_table_file : str, optional
        Path to representative BLAST hits table
    """
    # Convert spaces in ref species to underscores if needed
    ref_species = ref_species.replace("_", " ")
    print(f"Computing alignment metrics relative to reference species: {ref_species}")

    # Check required parameters
    if not rep_table_file:
        print("Error: rep_table_file is required", file=sys.stderr)
        sys.exit(1)

    # Load the representative table
    rep_table = pd.read_csv(rep_table_file, sep='\t')

    # Load representative sequences
    seq_dict = {record.id: str(record.seq) for record in SeqIO.parse(subject_file, "fasta")}
    print(f"Loaded {len(seq_dict)} representative sequences")

    results = []

    # Filter representative table to get entries for the reference species
    ref_entries = rep_table[rep_table['species'] == ref_species]

    if ref_entries.empty:
        print(f"Error: No entries found for reference species '{ref_species}'", file=sys.stderr)
        sys.exit(1)

    # Get list of genes to process
    genes = ref_entries['gene_name'].unique()
    print(f"Found {len(genes)} genes for reference species '{ref_species}'")

    # Create dictionaries to store reference sequences and IDs by gene
    ref_sequences = {}  # Will store sequences by gene name
    ref_ids = {}       # Will store sequence IDs by gene name

    for _, row in ref_entries.iterrows():
        gene = row['gene_name']
        sseqid = row['transcript_id']
        if sseqid in seq_dict:
            ref_sequences[gene] = seq_dict[sseqid]
            ref_ids[gene] = sseqid
        else:
            print(f"Warning: Reference sequence {sseqid} for gene {gene} not found", file=sys.stderr)

    # Group by gene to process each gene separately
    species_groups = rep_table.groupby('gene_name')

    # Process comparisons for each gene
    for gene, group in species_groups:
        # Skip if we don't have this gene for the reference species
        if gene not in ref_sequences:
            print(f"Warning: No reference sequence for gene {gene}", file=sys.stderr)
            continue

        ref_seq = ref_sequences[gene]
        ref_id = ref_ids[gene]

        # Process each species entry for this gene
        for idx in group.index:
            row = group.loc[idx]
            species_name = row['species']

            # Skip if this is the reference species itself
            if species_name == ref_species:
                continue

            sseqid = row['transcript_id']
            if sseqid in seq_dict:
                try:
                    # Calculate identity and similarity
                    identity, similarity = semiglobal_identity_similarity(ref_seq, seq_dict[sseqid])

                    # Calculate length ratio (target length / reference length)
                    target_length = len(seq_dict[sseqid])
                    ref_length = len(ref_seq)
                    length_ratio = round(target_length / ref_length, 3) if ref_length > 0 else float('nan')

                    # Create result dictionary with all information
                    result = {
                        'gene_name': gene,
                        'ref_species': ref_species,
                        'ref_transcript_id': ref_id,
                        'species': species_name,
                        'class': row['class'],
                        'transcript_id': sseqid,
                        'semiglobal_identity': identity,
                        'semiglobal_similarity': similarity,
                        'length_ratio': length_ratio
                    }

                    # Add to results list
                    results.append(result)
                except ValueError as e:
                    print(f"Error processing {gene} {sseqid}: {e}", file=sys.stderr)
            else:
                print(f"Warning: Sequence {sseqid} not found", file=sys.stderr)

    # Create DataFrame from results and save to TSV
    if results:
        result_df = pd.DataFrame(results)
        result_df.to_csv(output_file, sep='\t', index=False)
        print(f"Saved results to {output_file}")
        print(f"Generated metrics for {len(result_df)} comparisons across {len(result_df['gene_name'].unique())} genes")
    else:
        print("No results were generated", file=sys.stderr)
        # Create empty file to satisfy Snakemake
        with open(output_file, 'w') as f:
            f.write("gene_name\tref_species\tref_transcript_id\tspecies\tclass\ttranscript_id\tsemiglobal_identity\tsemiglobal_similarity\tlength_ratio\n")


if __name__ == "__main__":
    # Check if running under Snakemake
    if 'snakemake' in globals():
        compute_semiglobal_metrics(
            subject_file=snakemake.input.rep_fasta,
            output_file=snakemake.output[0],
            ref_species=snakemake.wildcards.ref_species.replace("_", " "),
            rep_table_file=snakemake.input.rep_table
        )
    else:
        # Called from the command line
        parser = argparse.ArgumentParser(description="Calculate semi-global alignment metrics relative to reference species")
        parser.add_argument("--subject", required=True, help="Path to representative sequences FASTA file")
        parser.add_argument("--output", required=True, help="Path to output TSV file")
        parser.add_argument("--ref-species", required=True, help="Reference species to compare against")
        parser.add_argument("--rep-table", required=True, help="Path to representative BLAST hits table")
        args = parser.parse_args()

        compute_semiglobal_metrics(
            subject_file=args.subject,
            output_file=args.output,
            ref_species=args.ref_species,
            rep_table_file=args.rep_table
        )

