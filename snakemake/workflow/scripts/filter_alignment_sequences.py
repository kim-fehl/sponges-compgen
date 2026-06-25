#!/usr/bin/env python3

import argparse
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description="Remove named alignment rows and resulting all-gap columns."
    )
    parser.add_argument("--alignment", required=True)
    parser.add_argument("--remove-list", required=True)
    parser.add_argument("--outfile", required=True)
    parser.add_argument(
        "--unalign",
        action="store_true",
        help="Remove gap characters instead of retaining alignment columns.",
    )
    return parser.parse_args()


def read_alignment(path):
    records = []
    name = None
    description = None
    parts = []
    with open(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, description, "".join(parts)))
                description = line[1:]
                name = description.split(None, 1)[0]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        records.append((name, description, "".join(parts)))
    return records


def main():
    args = parse_args()
    with open(args.remove_list) as handle:
        remove_ids = {line.strip() for line in handle if line.strip()}

    records = [
        record for record in read_alignment(args.alignment)
        if record[0] not in remove_ids
    ]
    if not records:
        raise ValueError("Sequence filtering would remove every alignment row")

    widths = {len(sequence) for _, _, sequence in records}
    if len(widths) != 1:
        raise ValueError("Input FASTA is not a rectangular alignment")

    width = widths.pop()
    keep_columns = (
        None
        if args.unalign
        else [
            index
            for index in range(width)
            if any(sequence[index] != "-" for _, _, sequence in records)
        ]
    )

    output = Path(args.outfile)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary_output = output.with_suffix(output.suffix + ".tmp")
    with temporary_output.open("w") as handle:
        for _, description, sequence in records:
            filtered = (
                sequence.replace("-", "")
                if args.unalign
                else "".join(sequence[index] for index in keep_columns)
            )
            handle.write(f">{description}\n")
            for start in range(0, len(filtered), 80):
                handle.write(f"{filtered[start:start + 80]}\n")
    temporary_output.replace(output)


if __name__ == "__main__":
    main()
