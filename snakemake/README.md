# Snakemake workflow

Review `config/config.yaml` before running. In particular, set the query,
geneset name, filtering parameters, and working directory:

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
  results/GENESET/msa/GENE_NAME.trimmed.faa
```

Use `--rerun-triggers mtime` when reusing outputs created before the workflow
was reorganized and only modification times should determine whether jobs run:

```bash
snakemake ... --rerun-triggers mtime
```
