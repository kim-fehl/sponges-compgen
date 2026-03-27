#!/usr/bin/env python3
import time
import requests
from pathlib import Path

fasta_file = Path(snakemake.input[0])
out_file = Path(snakemake.output[0])
mode = snakemake.wildcards.cdd_output_mode

BASE_URL = "https://www.ncbi.nlm.nih.gov/Structure/bwrpsb/bwrpsb.cgi"

# Step 1: Submit job
with open(fasta_file, "rb") as f:
    resp = requests.post(
        BASE_URL,
        data={"tdata": mode, "db": "cdd"},
        files={"queries": ("query.fasta", f)},
    )
resp.raise_for_status()

# Extract cdsid from the initial TSV
lines = resp.text.splitlines()
cdsid = None
for line in lines:
    if line.startswith("#cdsid"):
        cdsid = line.split("\t")[1]
        break
if not cdsid:
    raise RuntimeError("No cdsid found in initial CDD response.")

print(f"Submitted CDD job, cdsid={cdsid}")

# Step 2: Poll for completion
while True:
    poll_resp = requests.get(BASE_URL, params={"cdsid": cdsid, "tdata": mode})
    poll_resp.raise_for_status()
    poll_text = poll_resp.text
    status_line = next((l for l in poll_text.splitlines() if l.startswith("#status")), None)
    if not status_line:
        raise RuntimeError("No #status line found in CDD response.")
    status_code = status_line.split("\t")[1]
    if status_code == "0":
        print("CDD job completed.")
        out_file.write_text(poll_text)
        break
    elif status_code == "3":
        print("Job still running... waiting 5s")
        time.sleep(5)
    else:
        raise RuntimeError(f"CDD job failed with status {status_code}: {status_line}")
