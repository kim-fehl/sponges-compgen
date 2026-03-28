#!/usr/bin/env python3

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description="Inject a legend block into an ESPript PostScript alignment.")
    parser.add_argument("--ps-in", required=True, type=Path)
    parser.add_argument("--ps-out", required=True, type=Path)
    parser.add_argument("--legend", required=True, type=Path)
    parser.add_argument("--colors", required=True, type=Path)
    parser.add_argument("--x-left", type=int, default=248)
    parser.add_argument("--y-gap", type=int, default=24)
    args = parser.parse_args()

    source = args.ps_in.read_text(errors="ignore", encoding="utf-8")
    lines = source.splitlines()
    name_y = []
    for index, line in enumerate(lines):
        if "BoldFont setfont" not in line:
            continue
        for probe in range(index + 1, min(index + 8, len(lines))):
            match = re.search(r"\s+(\d+)\s+(\d+)\s+moveto\s+\((.+?)\)\s+show", lines[probe])
            if match and re.search(r"[A-Za-z_]", match.group(3)):
                name_y.append(int(match.group(2)))
                break

    legend_xy = (40, 40) if not name_y else (args.x_left, max(20, min(name_y) - args.y_gap))

    legend_df = pd.read_csv(args.legend, sep="\t")
    colors_df = pd.read_csv(args.colors, sep="\t")
    color_map = dict(zip(colors_df["color_char"], zip(colors_df["r"], colors_df["g"], colors_df["b"])))

    legend = [
        "% --- Auto legend ---",
        "gsave",
        "/Helvetica findfont 9 scalefont setfont",
        f"{legend_xy[0]} {legend_xy[1]} translate",
        "/box { newpath 0 0 moveto 8 0 rlineto 0 8 rlineto -8 0 rlineto closepath } def",
        "/label { 14 1 moveto show } def",
    ]
    for _, row in legend_df.iterrows():
        red, green, blue = color_map.get(row["color_char"], (0, 0, 0))
        legend.append(f"{red} {green} {blue} setrgbcolor box fill  0 setgray ({row['label']}) label")
        legend.append("0 -12 translate")
    legend.extend(["grestore", "% --- end legend ---"])
    legend_block = "\n".join(legend) + "\n"

    marker = source.rfind("showpage")
    if marker == -1:
        output = source + "\n" + legend_block + "\nshowpage\n"
    else:
        output = source[:marker] + legend_block + "\nshowpage\n" + source[marker + 8 :]
    args.ps_out.write_text(output, encoding="utf-8")
    print(f"[legend] placed at {legend_xy}", file=sys.stderr)


if __name__ == "__main__":
    main()
