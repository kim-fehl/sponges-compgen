#!/usr/bin/env python3

from __future__ import annotations

import argparse
import collections
from pathlib import Path

import pandas as pd
from Bio import SeqIO


def main() -> None:
    parser = argparse.ArgumentParser(description="Convert GenePainter alignment FASTA into an intron-position table.")
    parser.add_argument("--alignment-fasta", required=True, type=Path)
    parser.add_argument("--header-metadata", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    metadata = pd.read_csv(args.header_metadata, sep="\t")
    metadata_map = metadata.set_index("new_header")[["species", "class"]].to_dict("index")

    suffix = "_structure"
    sequences = {}
    structures = {}
    for record in SeqIO.parse(args.alignment_fasta, "fasta"):
        if record.id.endswith(suffix):
            structures[record.id[: -len(suffix)]] = str(record.seq)
        else:
            sequences[record.id] = str(record.seq)

    rows = []
    for seq_id, sequence in sequences.items():
        if seq_id not in structures or seq_id not in metadata_map:
            continue
        structure = structures[seq_id]
        counts = collections.Counter(structure)
        rows.append(
            {
                "seq_id": seq_id,
                "species": metadata_map[seq_id]["species"],
                "class": metadata_map[seq_id]["class"],
                "intron_positions_phase_0": ",".join(str(index + 1) for index, char in enumerate(structure) if char == "0"),
                "intron_positions_phase_1": ",".join(str(index + 1) for index, char in enumerate(structure) if char == "1"),
                "intron_positions_phase_2": ",".join(str(index + 1) for index, char in enumerate(structure) if char == "2"),
                "structure_length": len(structure),
                "sequence_length": len(sequence),
                "phase0_count": counts["0"],
                "phase1_count": counts["1"],
                "phase2_count": counts["2"],
            }
        )

    pd.DataFrame(rows).to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
