#!/usr/bin/env python3

from snakemake.script import Snakemake  # noqa: F401
import pandas as pd
import os


def main():
    """
    Simplified builder:
    Input: results/blast_results_representative_with_query.tsv (with header)
      columns (at least): gene_name, genome, species, class, transcript_id
      where transcript_id looks like: sample.annotation_source.gene_id.transcript_id
    Outputs:
      1) results/genepainter/transcripts_to_species.txt
         Lines of: NewHeader:"Species Name"
         where NewHeader = Species_with_underscores.gene_id.transcript_id
         (Species is taken from the 'species' column and spaces replaced by underscores;
          gene_id and transcript_id are parsed from the 4-part transcript_id).
      2) results/genepainter/transcripts_renamed.tsv
         Two-column TSV: original_full_transcript_id \t NewHeader
         where NewHeader is the same as above.
    """
    snakemake = globals()["snakemake"]  # type: ignore[name-defined]
    reps_path = snakemake.input.reps
    out_species_map = snakemake.output.species_map
    out_tx_renamed = snakemake.output.transcripts_renamed

    os.makedirs(os.path.dirname(out_species_map), exist_ok=True)

    reps = pd.read_csv(reps_path, sep="\t")

    # Ensure required columns exist
    req = ["species", "transcript_id"]
    missing = [c for c in req if c not in reps.columns]
    if missing:
        raise ValueError(f"Missing required columns in reps file: {missing}")

    # Parse gene_id and isoform (transcript tail) from transcript_id which is expected to be 4 parts
    # Format: genome.annotation_source.gene_id.transcript_id
    parts = reps["transcript_id"].str.split(".", expand=True)
    if parts.shape[1] != 4:
        raise ValueError("transcript_id must have 4 dot-separated parts: genome.annotation.gene.transcript")

    reps = reps.assign(
        gene_id=parts.iloc[:, 2],
        isoform=parts.iloc[:, 3],
        species_underscored=reps["species"].str.replace(" ", "_", regex=False)
    )

    # New header to use in both outputs
    reps["new_header"] = reps["species_underscored"] + "." + reps["gene_id"] + "." + reps["isoform"]

    # 1) transcripts_to_species.txt
    # We want unique NewHeader -> "Species Name"
    sp_map_df = reps[["new_header", "species"]].drop_duplicates()
    with open(out_species_map, "w", encoding="utf-8") as f:
        for _, row in sp_map_df.iterrows():
            f.write(f'{row["new_header"]}:"{row["species"]}"\n')

    # 2) transcripts_renamed.tsv
    # original_full_transcript_id -> NewHeader
    tx_map_df = reps[["transcript_id", "new_header"]].drop_duplicates()
    tx_map_df.to_csv(out_tx_renamed, sep="\t", header=False, index=False)


if __name__ == "__main__":
    main()