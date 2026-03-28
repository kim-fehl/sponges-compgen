#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices


MATRIX = substitution_matrices.load("BLOSUM62")
ALIGNER = Align.PairwiseAligner()
ALIGNER.mode = "global"
ALIGNER.substitution_matrix = MATRIX
ALIGNER.open_gap_score = -10
ALIGNER.extend_gap_score = -0.5
ALIGNER.query_end_gap_score = 0
ALIGNER.target_end_gap_score = 0


def semiglobal_identity_similarity(seq1: str, seq2: str) -> tuple[float, float]:
    invalid = set(seq1.upper()).union(set(seq2.upper())) - set(MATRIX.alphabet)
    if invalid:
        raise ValueError(f"Invalid residues {sorted(invalid)}")
    alignment = ALIGNER.align(seq1.upper(), seq2.upper())[0]
    aln1, aln2 = alignment[0], alignment[1]
    shorter = min(len(seq1), len(seq2))
    matches = sum(1 for a, b in zip(aln1, aln2) if a == b and a != "-")
    similar = sum(1 for a, b in zip(aln1, aln2) if a != "-" and b != "-" and MATRIX[a, b] > 0)
    return round(matches / shorter * 100, 2), round(similar / shorter * 100, 2)


def main() -> None:
    parser = argparse.ArgumentParser(description="Compute semi-global identity and similarity against a reference species.")
    parser.add_argument("--subject-fasta", required=True, type=Path)
    parser.add_argument("--representatives", required=True, type=Path)
    parser.add_argument("--reference-species", required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    reps = pd.read_csv(args.representatives, sep="\t")
    sequences = {record.id: str(record.seq) for record in SeqIO.parse(args.subject_fasta, "fasta")}
    ref_entries = reps[reps["species"] == args.reference_species]
    if ref_entries.empty:
        raise SystemExit(f"No representative entries found for reference species '{args.reference_species}'")

    ref_sequences = {}
    ref_ids = {}
    for _, row in ref_entries.iterrows():
        transcript_id = row["transcript_id"]
        if transcript_id in sequences:
            ref_sequences[row["gene_name"]] = sequences[transcript_id]
            ref_ids[row["gene_name"]] = transcript_id

    rows = []
    for gene_name, group in reps.groupby("gene_name"):
        if gene_name not in ref_sequences:
            continue
        ref_seq = ref_sequences[gene_name]
        ref_id = ref_ids[gene_name]
        for _, row in group.iterrows():
            if row["species"] == args.reference_species:
                continue
            transcript_id = row["transcript_id"]
            if transcript_id not in sequences:
                continue
            identity, similarity = semiglobal_identity_similarity(ref_seq, sequences[transcript_id])
            rows.append(
                {
                    "gene_name": gene_name,
                    "ref_species": args.reference_species,
                    "ref_transcript_id": ref_id,
                    "species": row["species"],
                    "class": row["class"],
                    "transcript_id": transcript_id,
                    "semiglobal_identity": identity,
                    "semiglobal_similarity": similarity,
                    "length_ratio": round(len(sequences[transcript_id]) / len(ref_seq), 3),
                }
            )

    pd.DataFrame(rows).to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
