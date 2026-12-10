# Configuration and execution

This guide describes the current implementation. For the analysis architecture
and result overview, see the [project README](../README.md).

## Configuration files

| File | Purpose |
| --- | --- |
| [config.yaml](../snakemake/config/config.yaml) | Analysis inputs, search and filtering settings, tool paths, and working directory |
| [pep_config.yaml](../snakemake/config/pep_config.yaml) | PEP project metadata and the sample table used for source selection |
| [species.csv](../snakemake/config/species.csv) | Sample identifiers, taxonomy, data sources, and source-specific inputs |
| [query.faa](../snakemake/config/query.faa) | Protein queries, with one unique FASTA ID per analysis group |
| [espript_colors.tsv](../snakemake/config/espript_colors.tsv) | ESPript color definitions and legend colors |
| [execution profile](../profile/default/config.yaml) | Enables Conda environments and rerunning incomplete jobs |

The checked-in settings describe an example analysis. Replace the local input
paths and ESPript path before using them on another machine.

## Paths and working directory

The current implementation resolves `workdir`, `pepfile`, `sample_table`,
`query`, `query_gff`, `gene_painter_path`, `espript_colors`, and
`cialign_retain_list` relative to `snakemake/`, unless they are absolute.
The default `workdir: ".."` places generated `resources/`, `results/`, and
`logs/` at the repository root.

The PEP `sample_table` is resolved relative to `pep_config.yaml`. Local input
paths inside the species CSV are passed to the workflow directly: use absolute
paths, or paths relative to the configured working directory. Set `espript_path`
to an absolute executable path or an executable available on `PATH`; it is not
resolved through the same input-path helper.

The main configuration's `sample_table` and the PEP project's `sample_table`
should identify the same CSV. PEP controls which samples are loaded, while the
main setting supplies metadata to downstream processing.

Resources are shared across gene sets within one working directory. Use a
separate working directory when changing the source dataset collection for an
independent analysis. The ASG annotation checkout is workflow-managed; its
current acquisition code replaces an existing checkout when it needs to clone
again, so keep independent edits elsewhere.

## Input formats

### Species table

The source labels are case-sensitive: `ASG`, `RefSeq`, and `local`.

| Column | Requirement |
| --- | --- |
| `sample_name` | Unique sample identifier used in resource paths and normalized sequence IDs |
| `species` | Scientific name used for metadata, taxonomy lookup, and reference selection |
| `class` | Taxonomic class used for grouping and colors |
| `source` | One of the three supported source labels |
| `refseq_accession` | Assembly accession for a RefSeq sample; otherwise blank |
| `local_faa` | Protein FASTA path for a local sample; otherwise blank |
| `local_gff` | Corresponding GFF annotation path for a local sample; otherwise blank |

For example, using placeholder local files:

```csv
sample_name,species,class,source,refseq_accession,local_faa,local_gff
ocSycCili1,Sycon ciliatum,Calcarea,ASG,,,
Hsap,Homo sapiens,Mammalia,RefSeq,GCF_000001405.40,,
local_sample,Example species,Demospongiae,local,,/data/proteins.faa,/data/genes.gff3
```

ASG sample identifiers must match the annotation repository. Annotation software
is selected from the priority list only when both protein and gene annotation
files are present. RefSeq inputs are downloaded with genome, protein, and GFF3
files. Local proteins and annotations must describe the same gene models.

The local adapter builds transcript-to-gene mappings from `mRNA` or `transcript`
features with `ID` and `Parent` (or `gene_id`) attributes. FASTA IDs should match
those transcript IDs. A `gene=` FASTA header annotation allows a fallback when a
transcript is absent from the GFF, but does not provide its missing gene
structure.

Downstream hit processing requires normalized IDs with exactly four
dot-separated fields: `sample.annotation.gene.transcript`. Choose identifiers
compatible with this convention; extra dots in local gene or transcript IDs can
break downstream parsing.

### Query proteins

Use unique, filename-safe FASTA IDs without spaces. Each ID defines a query
group and becomes the corresponding output basename. To keep query metadata
consistent across branches, use a header such as:

```text
>VCP_CDC48 | accession and description
MASGADSKGDDLSTAILKQKNRPNRLIVDEAINEDNSVVSLSQPKMDELQLFRGDTVLLK
```

Keep the text before `|` equal to the FASTA ID. Set `query_species` and
`query_class` to describe the query source. The domain annotation branch selects
representative hits from `query_species`, so include that species in the sample
table with matching annotations if you need the final annotated alignments.
Original query proteins are added separately for pairwise comparisons; they are
not automatically added to the protein MSA used for intron analysis.

## Parameter reference

Values below are those in the checked-in configuration, rather than every
script's standalone fallback defaults.

### Inputs and data sources

| Key | Example value | Meaning |
| --- | --- | --- |
| `workdir` | `".."` | Root for downloaded and generated data |
| `geneset` | `vcp` | Analysis label under `results/` and `logs/` |
| `pepfile` | `config/pep_config.yaml` | PEP project file |
| `sample_table` | `config/species.csv` | Metadata CSV; keep synchronized with PEP |
| `query` | `config/query.faa` | Query protein FASTA |
| `query_species` | `Homo sapiens` | Query source species and representative subset for CDD |
| `query_class` | `Mammalia` | Class displayed first in annotated alignments |
| `query_gff` | `config/query.gff` | Currently unused; does not supply annotations to the active analysis |
| `asg_annot_repo_url` | URL in the example configuration | ASG annotation Git repository |
| `annot_software_priority` | `["braker", "galba"]` | Preferred ASG annotation software, in order |
| `id_sim_ref_species` | `["Halisarca dujardinii"]` | Intended reference species list for pairwise comparisons; currently not expanded into outputs by the default run |

The `query_gff` example path is not supplied in the repository and is not
required by the active analysis. Gene structure inputs come from the sample
annotations instead.

### Homology search and representative selection

| Key | Value | Meaning |
| --- | --- | --- |
| `evalue` | `1e-10` | DIAMOND E-value cutoff |
| `matrix` | `BLOSUM45` | DIAMOND substitution matrix |
| `min_qcov` | `50` | Minimum query coverage, percent |
| `min_scov` | `50` | Minimum subject coverage, percent |
| `min_id` | `20` | Minimum identity, percent |
| `max_gene_results` | `8` | Maximum distinct candidate genes per query and sample after choosing one transcript per gene |
| `max_threads` | `8` | Per-job thread limit for parallel steps; total available cores are set at execution |
| `blast_fields` | See below | Ordered DIAMOND output columns expected by hit processing |

Preserve the configured output schema unless also updating its consumers:

```yaml
blast_fields: "qseqid sseqid qcovhsp pident ppos length qlen slen qstart qend sstart send mismatch gapopen evalue bitscore"
```

DIAMOND runs in very-sensitive mode and reports all qualifying hits. The
representative limit is applied during later processing. Candidate gene counts
are based on hits collapsed to genes before that limit, so they can exceed
`max_gene_results`.

### Alignment

| Key | Value | Meaning |
| --- | --- | --- |
| `aligner` | `mafft` | `mafft` or `muscle`, for both initial and filtered alignments |
| `mafft_options` | `"--auto --quiet"` | Additional MAFFT arguments |
| `muscle_options` | `""` | Additional MUSCLE arguments; the workflow uses MUSCLE's `-align` interface |

### CIAlign sequence filtering

Divergence filtering scans a threshold grid and selects a breakpoint by fitting
two linear segments to the removed-sequence fraction. The minimum removal
fraction guides breakpoint selection; it is not a guarantee when no suitable
threshold is found. Scanning stops after the removed fraction exceeds the
configured maximum; that maximum is a stopping criterion, not a hard cap on
final removals. Alignments with fewer than three sequences bypass divergence
filtering and insertion detection.

| Key | Value | Meaning |
| --- | --- | --- |
| `cialign_retain_list` | empty | Optional text file with one exact alignment sequence ID per line, protected from both sequence filters |
| `cialign_threshold_scan_min` | `0.20` | First divergence threshold |
| `cialign_threshold_scan_max` | `0.65` | Upper end of the threshold grid |
| `cialign_threshold_scan_step` | `0.005` | Grid increment |
| `cialign_threshold_scan_min_removed_fraction` | `0.05` | Minimum removed fraction sought during breakpoint selection |
| `cialign_threshold_scan_max_removed_fraction` | `0.20` | Stop scanning after exceeding this removed fraction |
| `cialign_insertion_min_size` | `5` | Minimum insertion size, alignment columns |
| `cialign_insertion_max_size` | `1000` | Maximum insertion size, alignment columns |
| `cialign_insertion_min_flank` | `5` | Minimum flanking region size for insertion detection |
| `cialign_insertion_max_support_sequences` | `2` | Maximum sequence support for a flagged insertion |
| `cialign_insertion_auto_remove_min_total_residues` | `10` | Remove an unprotected sequence when its total flagged residues reach this value |

Despite the historical “singleton” terminology in parts of the code, the
checked-in settings allow support from up to two sequences and use a removal
threshold of ten total flagged residues. CIAlign's insertion-trimmed alignment
is not used downstream: flagged regions identify candidate sequences for whole
sequence removal. Retained proteins are ungapped and realigned.

Retain-list IDs must match the renamed alignment headers used during filtering
(`msa/<gene>.renamed.faa`), rather than the original input headers.

Filtering evidence is retained under `results/<geneset>/msa/`:

- `<gene>.cialign_threshold_scan.tsv`: tested thresholds, retained/removed
  counts, incremental changes, selected threshold, and removed IDs.
- `<gene>.cialign_selected_threshold.txt`: selected divergence threshold.
- `<gene>.cialign_removed.txt`: removal decisions.
- `<gene>.cialign_insertion_candidates.tsv`: insertion candidates and decisions,
  including candidates below the removal cutoff.
- `<gene>.filtered.faa`: retained and realigned proteins used for gene structure
  comparison.

### QC plot dimensions

All dimensions are in inches. QC outputs include mini alignments,
consensus-identity views, coverage, information content, Shannon entropy,
residue frequencies, and per-column statistics for original and filtered MSAs.

| Key | Value | Meaning |
| --- | --- | --- |
| `cialign_qc_plot_width` | `12` | Alignment overview width |
| `cialign_qc_plot_height` | `8` | Alignment overview height |
| `cialign_qc_stats_width` | `12` | Statistics plot width |
| `cialign_qc_stats_height` | `4` | Statistics plot height |

### Gene structure and rendering

| Key | Example value | Meaning |
| --- | --- | --- |
| `gene_painter_path` | `workflow/scripts/gene_painter` | Directory containing the bundled `gene_painter.rb` |
| `espript_path` | `/path/to/ESPript` | Installed ESPript executable; replace the machine-specific checked-in value |
| `espript_colors` | `config/espript_colors.tsv` | Tab-separated color definitions used for rendering and legends |

CDD hits and features are joined by query and source-domain/PSSM identifier.
ESPript annotations use the first displayed sequence as their coordinate
reference; coordinates are not remapped to an arbitrary alternative reference.
Check that the intended query-species representative is displayed first when
interpreting domain locations.

## Software and external services

The current orchestration requires Snakemake with Conda support, plus `peppy`
and `pandas` in its Python environment. Dependencies are split across:

| Environment definition | Main components |
| --- | --- |
| `snakemake/workflow/envs/environment.yaml` | DIAMOND, SeqKit, AGAT, MAFFT, MUSCLE, CIAlign, Ruby, compression utilities, and SVG conversion |
| `snakemake/workflow/envs/python.yaml` | Biopython, pandas, FlashText, and Matplotlib |
| `snakemake/workflow/envs/r_environment.yaml` | R, tidyverse, ComplexHeatmap, and plotting packages |

CIAlign is pinned to 1.1.4 with NumPy below 2 for compatibility. ESPript is an
external installation. PDF rendering also needs Ghostscript's `ps2pdf`.

Some processing steps have no per-job Conda environment, including source
acquisition and several Python scripts. Make the needed tools available in
the launch environment as well: Git, curl, wget, unzip, xz/unxz, pigz, NCBI
Datasets CLI, AGAT, and the Python packages imported by those scripts
(including `requests` for CD-Search). The shell implementation assumes a Unix
system with Bash and GNU command-line utilities.

Network access is needed for the ASG annotation repository, ASG genome
downloads when requested, RefSeq downloads, the NCBI taxonomy dump, and Batch
CD-Search. The latter submits query-species representative protein sequences
to the NCBI service.

## Execution

Run these commands from the repository's `snakemake/` directory after configuring
the inputs and launch environment:

```bash
cd snakemake

# Inspect planned work without executing it.
snakemake \
  --snakefile workflow/Snakefile \
  --configfile config/config.yaml \
  --profile ../profile/default \
  --dry-run

# Execute with up to eight cores in total.
snakemake \
  --snakefile workflow/Snakefile \
  --configfile config/config.yaml \
  --profile ../profile/default \
  --cores 8
```

The default run includes original and filtered protein alignments, QC previews,
and annotated alignment PDFs with their supporting data. Candidate gene counts,
identity heatmaps, and the rendered taxonomy cladogram are available as
additional products. Their execution selection is specific to the current
workflow engine and is not part of the architecture described in the README.

When deliberately reusing outputs from before the workflow reorganization,
`--rerun-triggers mtime` makes modification times determine reruns. Use it only
when this behavior is intended, since it bypasses other change triggers.
