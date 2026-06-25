# Snakemake workflow

Review `config/config.yaml` before running. In particular, set the query,
geneset name, filtering parameters, and working directory.

CIAlign removes whole divergent sequences from each protein MSA. The workflow
scans thresholds from 0.20 in 0.005 increments, stops after more than 20% of
sequences would be removed, and automatically selects the knee using a
two-segment linear-regression breakpoint. A selected threshold must remove at
least 5% of input sequences:

```yaml
cialign_retain_list:
cialign_threshold_scan_min: 0.20
cialign_threshold_scan_max: 0.65
cialign_threshold_scan_step: 0.005
cialign_threshold_scan_min_removed_fraction: 0.05
cialign_threshold_scan_max_removed_fraction: 0.20
```

A retained sequence must match the most common alignment residue above the
automatically selected threshold. Set `cialign_retain_list` to a file containing
one exact FASTA sequence ID per line to protect trusted sequences. CIAlign writes
its decisions to
`results/GENESET/msa/GENE_NAME.cialign_removed.txt`. Alignments with fewer than
three sequences are passed through unchanged because CIAlign cannot apply its
divergence filter to them.

The selected threshold is written to
`results/GENESET/msa/GENE_NAME.cialign_selected_threshold.txt`.

Generate a complete threshold-scan table for one gene with:

```bash
snakemake \
  --snakefile workflow/Snakefile \
  --configfile config/config.yaml \
  --profile ../profile/default \
  --cores 8 \
  results/GENESET/msa/GENE_NAME.cialign_threshold_scan.tsv
```

The scan range and resolution are controlled by
`cialign_threshold_scan_min`, `cialign_threshold_scan_max`, and
`cialign_threshold_scan_step`. The output includes retained and removed sequence
counts, the incremental drop at each threshold, the selected knee, and removed
IDs.

CIAlign is also run in insertion-detection mode without using its trimmed
alignment. Reported insertion columns are mapped back to the sequences carrying
them. By default, only regions supported by one sequence are considered, and a
sequence is removed when it carries at least 50 total flagged residues:

```yaml
cialign_insertion_min_size: 5
cialign_insertion_max_size: 1000
cialign_insertion_min_flank: 5
cialign_insertion_max_support_sequences: 2
cialign_insertion_auto_remove_min_total_residues: 10
```

All candidates remain available in
`results/GENESET/msa/GENE_NAME.cialign_insertion_candidates.tsv`; shorter
insertions are reported but retained.

After both row filters, gaps are removed from the retained proteins and they
are aligned again with the configured `aligner`. The resulting
`GENE_NAME.filtered.faa` is used by GenePainter and the downstream ESPript
steps.

CIAlign also generates alignment-only QC overviews under
`results/GENESET/msa/qc/` for both the original and filtered/realigned MSA:
mini alignments, consensus-identity maps, coverage, information content,
Shannon entropy, residue frequencies, and per-column statistics.

Set the working directory with:

```yaml
workdir: ".."
```

The default makes `resources/`, `results/`, `logs/`, and `.snakemake/` live
at the repository root. Relative `workdir` values are resolved from the
`snakemake/` directory; absolute paths can also be used.

Check the planned jobs without executing them:

```bash
snakemake \
  --snakefile workflow/Snakefile \
  --configfile config/config.yaml \
  --profile ../profile/default \
  --dry-run
```

Run the workflow:

```bash
snakemake \
  --snakefile workflow/Snakefile \
  --configfile config/config.yaml \
  --profile ../profile/default \
  --cores 8
```

To build a specific output, add its path relative to the configured workdir:

```bash
snakemake \
  --snakefile workflow/Snakefile \
  --configfile config/config.yaml \
  --profile ../profile/default \
  --cores 8 \
  results/GENESET/msa/GENE_NAME.filtered.faa
```

Use `--rerun-triggers mtime` when reusing outputs created before the workflow
was reorganized and only modification times should determine whether jobs run:

```bash
snakemake ... --rerun-triggers mtime
```
