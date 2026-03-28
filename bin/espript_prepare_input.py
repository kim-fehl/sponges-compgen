#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from Bio import SeqIO


def fail(message: str) -> None:
    raise SystemExit(message)


def read_colors_table(path: Path):
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    required = {"color_char", "r", "g", "b", "color_char_type"}
    missing = sorted(required - set(df.columns))
    if missing:
        fail(f"{path}: missing columns {missing}")
    df = df[(df["color_char"] != "") & (df["r"] != "") & (df["g"] != "") & (df["b"] != "")]
    col_lines = [f"@col {row['color_char']} {row['r']} {row['g']} {row['b']}" for _, row in df.iterrows()]
    custom_chars = [row["color_char"] for _, row in df.iterrows() if row["color_char_type"].strip().lower() == "custom"]
    return col_lines, custom_chars


def read_alignment(path: Path):
    records = list(SeqIO.parse(path, "fasta"))
    sequence_by_id = {record.id: str(record.seq) for record in records}
    meta = pd.DataFrame({"seq_id": [record.id for record in records], "orig_idx": range(1, len(records) + 1)})
    return sequence_by_id, meta


def write_grouped_alignment(path: Path, sequence_by_id: dict[str, str], ordered_ids: list[str], wrap: int):
    with open(path, "w", encoding="utf-8") as handle:
        for seq_id in ordered_ids:
            sequence = sequence_by_id[seq_id]
            handle.write(f">{seq_id}\n")
            for offset in range(0, len(sequence), wrap):
                handle.write(sequence[offset : offset + wrap] + "\n")


def parse_positions(csv_text: str) -> list[str]:
    text = (csv_text or "").strip()
    if not text or text.lower() == "nan":
        return []
    return [token.strip() for token in text.split(",") if token.strip()]


def split_coord_tokens(coords: str) -> list[str]:
    tokens = []
    for raw in coords.replace("..", "-").replace("–", "-").split(","):
        for token in raw.split(";"):
            token = token.strip()
            if not token:
                continue
            left = 0
            right = len(token) - 1
            while left <= right and not token[left].isdigit():
                left += 1
            while right >= left and not token[right].isdigit():
                right -= 1
            if left > right:
                continue
            core = token[left : right + 1]
            if "-" in core:
                start, end = core.split("-", 1)
                start_digits = "".join(ch for ch in start if ch.isdigit())
                end_digits = "".join(ch for ch in end if ch.isdigit())
                if not start_digits or not end_digits:
                    continue
                tokens.append(f"{min(int(start_digits), int(end_digits))}-{max(int(start_digits), int(end_digits))}")
            else:
                tokens.append(str(int(core)))
    return tokens


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare grouped alignment and ESPript input from GenePainter and CDD outputs.")
    parser.add_argument("--alignment", required=True, type=Path)
    parser.add_argument("--introns", required=True, type=Path)
    parser.add_argument("--cdd", required=True, type=Path)
    parser.add_argument("--queries", required=True, type=Path)
    parser.add_argument("--query-id", required=True)
    parser.add_argument("--colors", required=True, type=Path)
    parser.add_argument("--wrap", type=int, default=500)
    parser.add_argument("--output-aln", required=True, type=Path)
    parser.add_argument("--output-inp", required=True, type=Path)
    parser.add_argument("--output-legend", required=True, type=Path)
    args = parser.parse_args()

    col_lines, custom_chars = read_colors_table(args.colors)
    sequence_by_id, meta = read_alignment(args.alignment)
    queries = pd.read_csv(args.queries, sep="\t", dtype=str, keep_default_na=False)
    query_rows = queries.loc[queries["query_id"] == args.query_id]
    if query_rows.empty:
        fail(f"{args.queries}: missing query metadata for query_id '{args.query_id}'")
    query_class = query_rows.iloc[0]["query_class"]
    introns = pd.read_csv(args.introns, sep="\t", dtype=str, keep_default_na=False)
    introns = introns.merge(meta, on="seq_id", how="inner")
    preferred = [query_class, "Demospongiae", "Hexactinellida", "Homoscleromorpha", "Calcarea"]
    preferred = [item for index, item in enumerate(preferred) if item and item not in preferred[:index]]
    rest = [klass for klass in introns["class"].unique() if klass not in preferred]
    category = pd.CategoricalDtype(preferred + rest, ordered=True)
    introns = introns.astype({"class": "string"}).assign(class_cat=lambda frame: frame["class"].astype(category))
    introns = introns.sort_values(["class_cat", "orig_idx"]).reset_index(drop=True)
    introns["new_idx"] = introns.index + 1
    write_grouped_alignment(args.output_aln, sequence_by_id, list(introns["seq_id"]), args.wrap)

    q_lines = []
    phase_to_color = {"0": "V", "1": "X", "2": "Z"}
    legend_rows = [
        {"symbol": "0", "color_char": "V", "label": "Intron phase 0"},
        {"symbol": "1", "color_char": "X", "label": "Intron phase 1"},
        {"symbol": "2", "color_char": "Z", "label": "Intron phase 2"},
    ]
    for _, row in introns.iterrows():
        for phase, color_char in phase_to_color.items():
            positions = parse_positions(row.get(f"intron_positions_phase_{phase}", ""))
            if not positions:
                continue
            cols = " ".join(positions)
            q_lines.append(f"Q {color_char} {row['new_idx']} {cols}")
            q_lines.append(f"V W {row['new_idx']} {cols}")

    cdd = pd.read_csv(args.cdd, sep="\t", dtype=str, comment="#", skip_blank_lines=True).fillna("")
    domain_rows = cdd.loc[cdd["Query"] == args.query_id, ["domain_annot", "coordinates"]]
    domain_groups = domain_rows.groupby("domain_annot", sort=True)["coordinates"].apply(lambda values: ";".join(v for v in values if v)).items()

    annotations = []
    for index, (label, coords) in enumerate(domain_groups):
        if index >= len(custom_chars):
            break
        tokens = split_coord_tokens(coords)
        if not tokens:
            continue
        if len(tokens) == 1 and "-" in tokens[0]:
            start, end = map(int, tokens[0].split("-", 1))
            annotations.append(("K", custom_chars[index], [(start, end)], label))
        else:
            intervals = []
            for token in tokens:
                if "-" in token:
                    start, end = map(int, token.split("-", 1))
                    intervals.append((start, end))
                else:
                    point = int(token)
                    intervals.append((point, point))
            annotations.append(("U", custom_chars[index], intervals, label))
        legend_rows.append({"symbol": "domain", "color_char": custom_chars[index], "label": label})

    layers: list[list[tuple[str, str, list[tuple[int, int]], str]]] = []
    for annotation in annotations:
        _, _, intervals, _ = annotation
        hull = (min(start for start, _ in intervals), max(end for _, end in intervals))
        placed = False
        for layer in layers:
            overlap = False
            for _, _, other_intervals, _ in layer:
                other_hull = (min(start for start, _ in other_intervals), max(end for _, end in other_intervals))
                if not (hull[1] < other_hull[0] or other_hull[1] < hull[0]):
                    overlap = True
                    break
            if not overlap:
                layer.append(annotation)
                placed = True
                break
        if not placed:
            layers.append([annotation])

    group_lines = []
    for klass in preferred + rest:
        idxs = introns.loc[introns["class"] == klass, "new_idx"].tolist()
        if idxs:
            group_lines.append(" ".join(str(idx) for idx in idxs))

    header = [
        "1 1 1 +",
        "2 1 70 0",
        "3 1 1 0",
        "4 1 1 0",
        "5 1 1 0",
        "@ruler",
        *col_lines,
        *q_lines,
    ]
    if layers:
        for symbol, color_char, intervals, _ in layers[0]:
            if symbol == "K":
                start, end = intervals[0]
                header.append(f"K {color_char} {start} {end}")
            else:
                header.append("U " + color_char + " " + " ".join(str(start) if start == end else f"{start}-{end}" for start, end in intervals))
    header.extend(group_lines)

    extra_blocks = []
    for layer_index, layer in enumerate(layers[1:], start=2):
        lines = [
            "1 1 1 +",
            "2 1 70 0",
            "3 1 1 0",
            "4 1 1 0",
            f"5 1 1 -{layer_index}",
            "@skip",
        ]
        for symbol, color_char, intervals, _ in layer:
            if symbol == "K":
                start, end = intervals[0]
                lines.append(f"K {color_char} {start} {end}")
            else:
                lines.append("U " + color_char + " " + " ".join(str(start) if start == end else f"{start}-{end}" for start, end in intervals))
        extra_blocks.append("\n".join(lines))

    args.output_inp.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output_inp, "w", encoding="utf-8") as handle:
        handle.write("\n".join(header))
        if extra_blocks:
            handle.write("\n" + "\n".join(extra_blocks))
        handle.write("\n")

    pd.DataFrame(legend_rows).drop_duplicates().to_csv(args.output_legend, sep="\t", index=False)


if __name__ == "__main__":
    main()
