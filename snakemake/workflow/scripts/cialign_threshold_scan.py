#!/usr/bin/env python3

import argparse
import csv
import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description="Run CIAlign remove_divergent over a threshold grid."
    )
    parser.add_argument("--infile", required=True)
    parser.add_argument("--outfile", required=True)
    parser.add_argument("--minimum", type=Decimal, default=Decimal("0"))
    parser.add_argument("--maximum", type=Decimal, default=Decimal("0.65"))
    parser.add_argument("--step", type=Decimal, default=Decimal("0.01"))
    parser.add_argument("--min-removed-fraction", type=float, default=0.05)
    parser.add_argument("--max-removed-fraction", type=float, default=0.20)
    parser.add_argument("--selected-outfile", required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--retain-list")
    return parser.parse_args()


def threshold_grid(minimum, maximum, step):
    if step <= 0:
        raise ValueError("--step must be greater than zero")
    value = minimum
    while value <= maximum:
        yield value
        value += step


def count_sequences(fasta):
    with open(fasta) as handle:
        return sum(line.startswith(">") for line in handle)


def parse_removed(report):
    with open(report) as handle:
        for line in handle:
            operation, _, values = line.rstrip("\n").partition("\t")
            if operation == "remove_divergent":
                return sorted(value for value in values.split(",") if value)
    return []


def run_threshold(infile, threshold, retain_list, tmpdir):
    label = format(threshold, "f")
    stem = Path(tmpdir) / f"threshold-{label}"
    command = [
        "CIAlign",
        "--infile",
        infile,
        "--outfile_stem",
        str(stem),
        "--remove_divergent",
        "--remove_divergent_minperc",
        label,
        "--keep_gaponly",
        "--silent",
    ]
    if retain_list:
        command.extend(["--retain_list", retain_list])

    environment = os.environ.copy()
    environment["MPLCONFIGDIR"] = str(Path(tmpdir) / "matplotlib")
    subprocess.run(
        command,
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=environment,
    )

    cleaned = f"{stem}_cleaned.fasta"
    report = f"{stem}_removed.txt"
    return threshold, count_sequences(cleaned), parse_removed(report)


def line_sse(xs, ys):
    count = len(xs)
    mean_x = sum(xs) / count
    mean_y = sum(ys) / count
    denominator = sum((value - mean_x) ** 2 for value in xs)
    slope = (
        sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
        / denominator
        if denominator
        else 0
    )
    intercept = mean_y - slope * mean_x
    return sum(
        (y - (slope * x + intercept)) ** 2
        for x, y in zip(xs, ys)
    )


def select_knee(rows, min_removed_fraction):
    """Select the breakpoint minimizing two-segment linear-regression error."""
    if len(rows) < 5:
        return rows[-1]["threshold"]

    xs = [float(row["threshold"]) for row in rows]
    ys = [row["removed_fraction"] for row in rows]
    candidates = []
    for index in range(2, len(rows) - 2):
        if rows[index]["removed_fraction"] < min_removed_fraction:
            continue
        error = (
            line_sse(xs[: index + 1], ys[: index + 1])
            + line_sse(xs[index:], ys[index:])
        )
        candidates.append((error, -xs[index], index))
    if not candidates:
        eligible = [
            row for row in rows
            if row["removed_fraction"] >= min_removed_fraction
        ]
        return (eligible[0] if eligible else rows[-1])["threshold"]
    _, _, selected_index = min(candidates)
    return rows[selected_index]["threshold"]


def main():
    args = parse_args()
    thresholds = list(threshold_grid(args.minimum, args.maximum, args.step))
    input_count = count_sequences(args.infile)
    if input_count == 0:
        raise ValueError("Input FASTA contains no sequences")
    rows = []

    if input_count < 3:
        rows.append(
            {
                "threshold": args.minimum,
                "retained": input_count,
                "removed_ids": [],
                "removed_fraction": 0,
            }
        )
    else:
        with tempfile.TemporaryDirectory(prefix="cialign-threshold-scan-") as tmpdir:
            Path(tmpdir, "matplotlib").mkdir()
            batch_size = max(1, args.threads)
            for start in range(0, len(thresholds), batch_size):
                batch = thresholds[start : start + batch_size]
                with ThreadPoolExecutor(max_workers=batch_size) as executor:
                    batch_results = list(executor.map(
                        lambda threshold: run_threshold(
                            args.infile,
                            threshold,
                            args.retain_list,
                            tmpdir,
                        ),
                        batch,
                    ))
                for threshold, retained, removed_ids in batch_results:
                    removed_fraction = (input_count - retained) / input_count
                    rows.append(
                        {
                            "threshold": threshold,
                            "retained": retained,
                            "removed_ids": removed_ids,
                            "removed_fraction": removed_fraction,
                        }
                    )
                    if removed_fraction > args.max_removed_fraction:
                        break
                if rows[-1]["removed_fraction"] > args.max_removed_fraction:
                    break

    selected_threshold = select_knee(rows, args.min_removed_fraction)
    for row in rows:
        row["selected"] = row["threshold"] == selected_threshold

    output = Path(args.outfile)
    selected_output = Path(args.selected_outfile)
    output.parent.mkdir(parents=True, exist_ok=True)
    selected_output.parent.mkdir(parents=True, exist_ok=True)
    temporary_output = output.with_suffix(output.suffix + ".tmp")
    previous_retained = None
    with temporary_output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "threshold",
                "input_sequences",
                "retained_sequences",
                "removed_sequences",
                "removed_fraction",
                "drop_from_previous_threshold",
                "selected",
                "removed_ids",
            ]
        )
        for row in rows:
            retained = row["retained"]
            drop = 0 if previous_retained is None else previous_retained - retained
            writer.writerow(
                [
                    format(row["threshold"], "f"),
                    input_count,
                    retained,
                    input_count - retained,
                    f"{row['removed_fraction']:.6f}",
                    drop,
                    "yes" if row["selected"] else "no",
                    ",".join(row["removed_ids"]),
                ]
            )
            previous_retained = retained
    temporary_output.replace(output)

    temporary_selected = selected_output.with_suffix(selected_output.suffix + ".tmp")
    temporary_selected.write_text(f"{format(selected_threshold, 'f')}\n")
    temporary_selected.replace(selected_output)


if __name__ == "__main__":
    main()
