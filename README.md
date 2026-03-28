# asg_compgen

nf-core-style Nextflow migration for sponge comparative genomics, with a reusable harmonisation layer and a current-analysis workflow built on top of it.

## Entry points

- `main.nf`
  Runs the current analysis workflow on harmonised inputs.
- `workflows/harmonise.nf`
  Runs harmonisation only and emits canonical manifests.

## Input model

Two strict CSV interfaces are used.

- `--input`
  Sample sheet with explicit source-specific columns.
- `--queries`
  Query sheet with explicit `query_id`, `record_id`, `query_species`, and `query_class`.

Metadata is not inferred from FASTA headers, filenames, or dot-delimited IDs.

## Key structure

- `subworkflows/local/harmonise_sponge_data.nf`
  Reusable sponge data harmonisation subworkflow.
- `subworkflows/local/current_analysis.nf`
  Current search and comparative analysis workflow.
- `modules/nf-core/`
  Reused nf-core modules.
- `modules/local/`
  Sponge-specific modules.
- `bin/`
  Bundled helper scripts used by local modules.
- `tests/`
  `nf-test` pipeline/subworkflow tests and `pytest` unit tests.

## Example commands

Stub current-analysis run:

```bash
NXF_SYNTAX_PARSER=v2 nextflow run . \
  -profile test \
  -stub-run \
  --input tests/data/samplesheet.csv \
  --queries tests/data/queries.csv
```

Stub harmonisation-only run:

```bash
NXF_SYNTAX_PARSER=v2 nextflow run workflows/harmonise.nf \
  -profile test \
  -stub-run \
  --input tests/data/samplesheet.csv
```

## Validation

```bash
NXF_SYNTAX_PARSER=v2 nextflow lint .
nf-test test
pytest tests/python -q
```

Use `nf-test 0.9.4` or newer. Earlier versions can trip over strict-syntax workflow invocation in generated wrappers.

## Notes

- Strict syntax is expected via `NXF_SYNTAX_PARSER=v2`.
- Workflow outputs are used instead of `publishDir`.
- `nf-core pipelines lint` is wired in CI, but the local `nf-core/tools 3.5.1` invocation currently errors before reporting lint results and may need an additional nf-core bootstrap pass.
