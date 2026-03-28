import csv
from pathlib import Path

import pytest

from validate_inputs import validate_query_sheet, validate_sample_sheet


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def test_validate_sample_sheet_accepts_local_rows(tmp_path: Path) -> None:
    genome = tmp_path / "sample.fa"
    gff = tmp_path / "sample.gff"
    faa = tmp_path / "sample.faa"
    for path in (genome, gff, faa):
        path.write_text("", encoding="utf-8")

    samplesheet = tmp_path / "samplesheet.csv"
    write_csv(
        samplesheet,
        ["sample_id", "species", "tax_class", "source", "genome_fasta", "gff", "protein_fasta"],
        [
            {
                "sample_id": "S1",
                "species": "Example sponge",
                "tax_class": "Demospongiae",
                "source": "local",
                "genome_fasta": str(genome),
                "gff": str(gff),
                "protein_fasta": str(faa),
            }
        ],
    )

    validate_sample_sheet(samplesheet)


def test_validate_sample_sheet_rejects_missing_local_file(tmp_path: Path) -> None:
    samplesheet = tmp_path / "samplesheet.csv"
    write_csv(
        samplesheet,
        ["sample_id", "species", "tax_class", "source", "genome_fasta", "gff", "protein_fasta"],
        [
            {
                "sample_id": "S1",
                "species": "Example sponge",
                "tax_class": "Demospongiae",
                "source": "local",
                "genome_fasta": str(tmp_path / "missing.fa"),
                "gff": str(tmp_path / "missing.gff"),
                "protein_fasta": str(tmp_path / "missing.faa"),
            }
        ],
    )

    with pytest.raises(SystemExit, match="references missing file"):
        validate_sample_sheet(samplesheet)


def test_validate_query_sheet_rejects_duplicate_query_ids(tmp_path: Path) -> None:
    fasta = tmp_path / "queries.faa"
    fasta.write_text(">q1\nM\n", encoding="utf-8")
    queriesheet = tmp_path / "queries.csv"
    write_csv(
        queriesheet,
        ["query_id", "fasta", "record_id", "query_species", "query_class"],
        [
            {"query_id": "q1", "fasta": str(fasta), "record_id": "q1", "query_species": "Homo sapiens", "query_class": "Mammalia"},
            {"query_id": "q1", "fasta": str(fasta), "record_id": "q1", "query_species": "Homo sapiens", "query_class": "Mammalia"},
        ],
    )

    with pytest.raises(SystemExit, match="duplicate query_id"):
        validate_query_sheet(queriesheet)
