# Snakemake workflow

Review `config/config.yaml` before running. In particular, set the query,
geneset name, filtering parameters, and working directory.

CIAlign removes whole divergent sequences from each protein MSA. The default
workflow threshold is deliberately more permissive than CIAlign's default:

```yaml
cialign_remove_divergent_minperc: 0.30
cialign_retain_list:
```

A retained sequence must match the most common alignment residue at more than
the configured fraction of positions. Set `cialign_retain_list` to a file
containing one exact FASTA sequence ID per line to protect trusted sequences.
CIAlign writes its decisions to
`results/GENESET/msa/GENE_NAME.cialign_removed.txt`. Alignments with fewer than
three sequences are passed through unchanged because CIAlign cannot apply its
divergence filter to them.

On the current 229-sequence VCP alignment, thresholds of 0.30, 0.40, 0.45, and
0.55 retained 223, 146, 85, and 65 sequences respectively. This sharp drop is
why the workflow starts at 0.30.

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
