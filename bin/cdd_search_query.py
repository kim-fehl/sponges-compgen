#!/usr/bin/env python3

from __future__ import annotations

import argparse
import time
from pathlib import Path

import requests


BASE_URL = "https://www.ncbi.nlm.nih.gov/Structure/bwrpsb/bwrpsb.cgi"


def main() -> None:
    parser = argparse.ArgumentParser(description="Submit a FASTA file to NCBI Batch CD-Search and poll for completion.")
    parser.add_argument("--input-fasta", required=True, type=Path)
    parser.add_argument("--mode", required=True, choices=["hits", "feats"])
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    with open(args.input_fasta, "rb") as handle:
        response = requests.post(BASE_URL, data={"tdata": args.mode, "db": "cdd"}, files={"queries": ("query.fasta", handle)})
    response.raise_for_status()

    cdsid = None
    for line in response.text.splitlines():
        if line.startswith("#cdsid"):
            cdsid = line.split("\t")[1]
            break
    if cdsid is None:
        raise SystemExit("Initial CDD response did not contain a cdsid")

    while True:
        poll = requests.get(BASE_URL, params={"cdsid": cdsid, "tdata": args.mode})
        poll.raise_for_status()
        status_line = next((line for line in poll.text.splitlines() if line.startswith("#status")), None)
        if status_line is None:
            raise SystemExit("CDD response did not contain a #status line")
        status_code = status_line.split("\t")[1]
        if status_code == "0":
            args.output.write_text(poll.text, encoding="utf-8")
            return
        if status_code != "3":
            raise SystemExit(f"CDD job failed with status {status_code}: {status_line}")
        time.sleep(5)


if __name__ == "__main__":
    main()
