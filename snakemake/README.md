# Snakemake workflow

Review `config/config.yaml` before running. In particular, set the query,
geneset name, filtering parameters, and storage directories:

```yaml
resources_dir: "../resources"
results_dir: "../results"
logs_dir: "../logs"
```

Relative paths are resolved from the `snakemake/` directory. Absolute paths
can also be used.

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

To build a specific output, add its absolute configured path as the target.
The workflow normalizes configured storage directories to absolute paths:

```bash
snakemake \
  --snakefile workflow/Snakefile \
  --configfile config/config.yaml \
  --profile ../profile/default \
  --cores 8 \
  "$PWD/../results/GENESET/msa/GENE_NAME.trimmed.faa"
```

Use `--rerun-triggers mtime` when reusing outputs created before the workflow
was reorganized and only modification times should determine whether jobs run:

```bash
snakemake ... --rerun-triggers mtime
```
