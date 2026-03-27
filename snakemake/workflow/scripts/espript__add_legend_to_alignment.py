#!/usr/bin/env python3
# scripts/ps_add_legend_after_alignment.py
from pathlib import Path
import re, sys
import pandas as pd

ps_in  = Path(snakemake.input.ps)
ps_out = Path(snakemake.output.ps)
XLEFT  = int(snakemake.params.x_left)   # typically 208 in ESPript 3.x
YGAP   = int(snakemake.params.y_gap)

s = ps_in.read_text(errors="ignore")
lines = s.splitlines()

# 1) find y of sequence name lines (those shown right after "BoldFont setfont")
name_y = []
for i, ln in enumerate(lines):
    if "BoldFont setfont" in ln:
        # look ahead a few lines for "... moveto  (Name) show"
        for j in range(i+1, min(i+8, len(lines))):
            m = re.search(r"\s+(\d+)\s+(\d+)\s+moveto\s+\((.+?)\)\s+show", lines[j])
            if not m:
                continue
            x, y, text = int(m.group(1)), int(m.group(2)), m.group(3)
            # heuristics: names have letters/underscores; the index lines are just digits/spaces
            if re.search(r"[A-Za-z_]", text):
                name_y.append(y)
                break

if not name_y:
    print("[legend] WARN: could not detect alignment Y; falling back to bottom-left", file=sys.stderr)
    legend_xy = (40, 40)
else:
    y_bottom = min(name_y)    # smallest Y is the last row on page
    legend_xy = (XLEFT, max(20, y_bottom - YGAP))

# 2) simple legend (phase colors as in INP: 0=G,1=O,2=P)
legend_df = pd.read_csv(snakemake.input.legend, sep="\t")
colors_df = pd.read_csv(snakemake.params.colors, sep="\t")

color_map = dict(zip(colors_df["color_char"], zip(colors_df["r"], colors_df["g"], colors_df["b"])))

legend = f"""
% --- Auto legend ---
gsave
/Helvetica findfont 9 scalefont setfont
{legend_xy[0]} {legend_xy[1]} translate
/box {{ newpath 0 0 moveto 8 0 rlineto 0 8 rlineto -8 0 rlineto closepath }} def
/label {{ 14 1 moveto show }} def
"""

for _, row in legend_df.iterrows():
    r, g, b = color_map.get(row["color_char"], (0, 0, 0))
    legend += f"{r} {g} {b} setrgbcolor box fill  0 setgray ({row['label']}) label\n"
    legend += "0  -12 translate\n"

legend += "grestore\n% --- end legend ---\n"

# 3) inject legend right before showpage
i = s.rfind("showpage")
out = s + "\n" + legend + ("\nshowpage\n" if i == -1 else "")
if i != -1:
    out = s[:i] + legend + "\nshowpage\n" + s[i+8:]
ps_out.write_text(out)

print(f"[legend] placed at {legend_xy} (XLEFT={XLEFT}, YGAP={YGAP}) → {ps_out}", file=sys.stderr)
