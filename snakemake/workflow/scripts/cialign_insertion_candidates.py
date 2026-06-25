#!/usr/bin/env python3

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Map CIAlign remove_insertions columns back to the sequences "
            "carrying residues in those regions."
        )
    )
    parser.add_argument("--alignment", required=True)
    parser.add_argument("--removed-report", required=True)
    parser.add_argument("--outfile", required=True)
    parser.add_argument("--removal-list", required=True)
    parser.add_argument("--min-total-residues", type=int, default=50)
    parser.add_argument("--retain-list")
    return parser.parse_args()


def read_alignment(path):
    sequences = {}
    name = None
    with open(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split(None, 1)[0]
                if name in sequences:
                    raise ValueError(f"Duplicate FASTA sequence ID: {name}")
                sequences[name] = []
            elif name is None:
                raise ValueError("Sequence data found before the first FASTA header")
            else:
                sequences[name].append(line)

    joined = {name: "".join(parts) for name, parts in sequences.items()}
    lengths = {len(sequence) for sequence in joined.values()}
    if len(lengths) != 1:
        raise ValueError("Input FASTA is not a rectangular alignment")
    return joined


def read_insertion_positions(path):
    with open(path) as handle:
        for line in handle:
            operation, separator, values = line.rstrip("\n").partition("\t")
            if operation == "remove_insertions":
                if not separator or not values:
                    return []
                return sorted({int(value) for value in values.split(",") if value})
    return []


def consecutive_regions(positions):
    regions = []
    for position in positions:
        if not regions or position != regions[-1][-1] + 1:
            regions.append([position])
        else:
            regions[-1].append(position)
    return regions


def main():
    args = parse_args()
    sequences = read_alignment(args.alignment)
    regions = consecutive_regions(read_insertion_positions(args.removed_report))
    candidates = defaultdict(list)
    retained_ids = set()
    if args.retain_list:
        with open(args.retain_list) as handle:
            retained_ids = {
                line.strip()
                for line in handle
                if line.strip() and not line.startswith("#")
            }

    for region in regions:
        carriers = []
        for name, sequence in sequences.items():
            fragment = "".join(
                sequence[position]
                for position in region
                if sequence[position] != "-"
            )
            if fragment:
                carriers.append((name, fragment))

        support = len(carriers)
        coordinate = f"{region[0]}-{region[-1]}"
        for name, fragment in carriers:
            candidates[name].append(
                {
                    "coordinate": coordinate,
                    "region_columns": len(region),
                    "residues": len(fragment),
                    "support": support,
                    "fragment": fragment,
                }
            )

    output = Path(args.outfile)
    removal_list = Path(args.removal_list)
    output.parent.mkdir(parents=True, exist_ok=True)
    removal_list.parent.mkdir(parents=True, exist_ok=True)
    temporary_output = output.with_suffix(output.suffix + ".tmp")
    auto_remove_ids = []
    with temporary_output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "sequence_id",
                "flagged_region_count",
                "total_flagged_residues",
                "longest_flagged_region_residues",
                "maximum_region_support",
                "protected_by_retain_list",
                "auto_remove",
                "alignment_regions_0based",
                "fragments",
            ]
        )
        for name, records in sorted(
            candidates.items(),
            key=lambda item: (
                -sum(record["residues"] for record in item[1]),
                item[0],
            ),
        ):
            total_residues = sum(record["residues"] for record in records)
            protected = name in retained_ids
            auto_remove = total_residues >= args.min_total_residues and not protected
            if auto_remove:
                auto_remove_ids.append(name)
            writer.writerow(
                [
                    name,
                    len(records),
                    total_residues,
                    max(record["residues"] for record in records),
                    max(record["support"] for record in records),
                    "yes" if protected else "no",
                    "yes" if auto_remove else "no",
                    ",".join(record["coordinate"] for record in records),
                    ",".join(record["fragment"] for record in records),
                ]
            )
    temporary_output.replace(output)

    temporary_removal_list = removal_list.with_suffix(removal_list.suffix + ".tmp")
    temporary_removal_list.write_text(
        "".join(f"{name}\n" for name in sorted(auto_remove_ids))
    )
    temporary_removal_list.replace(removal_list)


if __name__ == "__main__":
    main()
