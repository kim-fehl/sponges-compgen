import csv
from pathlib import Path

from process_blast_hits import process_blast_hits


BLAST_FIELDS = [
    "qseqid",
    "sseqid",
    "qcovhsp",
    "pident",
    "ppos",
    "length",
    "qlen",
    "slen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "mismatch",
    "gapopen",
    "evalue",
    "bitscore",
]


def test_process_blast_hits_uses_explicit_protein_metadata(tmp_path: Path) -> None:
    blast_tsv = tmp_path / "blast.tsv"
    blast_tsv.write_text(
        "\n".join(
            [
                "Ferritin\tprotA\t100\t80\t90\t180\t180\t180\t1\t180\t1\t180\t0\t0\t1e-50\t400",
                "Ferritin\tprotB\t100\t75\t85\t180\t180\t180\t1\t180\t1\t180\t0\t0\t1e-40\t350",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    proteins = tmp_path / "proteins.csv"
    with open(proteins, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["protein_id", "sample_id", "species", "tax_class", "gene_id"],
        )
        writer.writeheader()
        writer.writerows(
            [
                {"protein_id": "protA", "sample_id": "S1", "species": "Species one", "tax_class": "Demospongiae", "gene_id": "geneA"},
                {"protein_id": "protB", "sample_id": "S1", "species": "Species one", "tax_class": "Demospongiae", "gene_id": "geneB"},
            ]
        )

    output = tmp_path / "selected.tsv"
    process_blast_hits(
        input_file=blast_tsv,
        output_file=output,
        protein_table=proteins,
        blast_fields=BLAST_FIELDS,
        mode="select_representatives",
        max_gene_results=1,
    )

    with open(output, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    assert len(rows) == 1
    assert rows[0]["gene_name"] == "Ferritin"
    assert rows[0]["genome"] == "S1"
    assert rows[0]["species"] == "Species one"
    assert rows[0]["class"] == "Demospongiae"
    assert rows[0]["transcript_id"] == "protA"
    assert rows[0]["gene_id"] == "geneA"
