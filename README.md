# ASG comparative genomics

ASG compgen is a query-driven workflow for comparing protein families and gene
structures across species, with a focus on sponge genomes from the Aquatic
Symbiosis Genomics (ASG) project. It combines ASG annotations, NCBI RefSeq
assemblies, and local protein and gene annotation files to find candidate
homologs, align representative proteins, and compare intron positions and
conserved domains.

The main inputs are a protein query FASTA and a species table describing the
datasets to compare. The main outputs are protein alignments, filtering reports,
alignment QC plots, and annotated alignment PDFs. Additional analyses provide
sequence identity heatmaps, candidate gene counts, and taxonomy diagrams.

## Example result: HSF1

The figure below shows an HSF1 protein alignment across human and sponge
sequences, with intron phases and domain annotations. The enlarged region
highlights the conserved N-terminal portion; the full alignment is shown below.
This example was adapted from workflow outputs and refined for a poster at the
World Sponge Conference 2025.

[![HSF1 alignment with colored intron phases, domain annotations, and an enlarged N-terminal region](asg_compgen_showcase_hsf1.png)](asg_compgen_showcase_hsf1.png)

Click the image to view it at full resolution.

## Architecture

The diagram summarizes the analysis from inputs to results. Query proteins
and their metadata enter together with the reference datasets. Preparation
combines sequence and annotation normalization with the creation of unified
resources. Blue nodes are inputs, gray nodes are processing stages, and green
nodes are outputs.

The current implementation uses Snakemake, with a move to Nextflow planned.
The diagram describes the conceptual flow rather than individual workflow jobs;
input file formats for the current implementation are documented in the
[configuration guide](docs/configuration.md).

```mermaid
flowchart TD
    Q[Query proteins and metadata] --> P[Prepare unified sequences, annotations and metadata]
    D[Reference datasets and species metadata<br/>ASG, RefSeq and local data] --> P
    T[NCBI taxonomy] --> P
    P --> H[Find candidate homologs and select representatives]
    H --> A[Align, filter and compare proteins and gene structures]
    H --> R[Candidate homolog tables and gene counts]
    A --> S[Protein alignments and QC reports]
    A --> F[Annotated alignments and similarity heatmaps]
    P --> C[Taxonomy diagrams]

    classDef input fill:#dbeafe,stroke:#2563eb,color:#172554
    classDef process fill:#f3f4f6,stroke:#6b7280,color:#111827
    classDef output fill:#dcfce7,stroke:#16a34a,color:#14532d
    class Q,D,T input
    class P,H,A process
    class R,S,F,C output
```

### Data preparation

Source adapters download or read proteins and gene annotations, normalize their
identifiers, and expose them through a common directory layout. ASG annotations
are selected according to a configured software preference; RefSeq data are
retrieved by assembly accession; local data use a supplied protein FASTA and
GFF. Source-specific files remain separate from the unified symbolic links.
The normalized proteomes are merged into a shared DIAMOND database.

### Homology search and representative selection

DIAMOND searches the combined proteomes using the query proteins and configured
identity, coverage, and E-value filters. Hits are ranked by percent identity,
then by the absolute difference between alignment length and query length, with sequence
ID breaking ties. The best transcript is retained for each candidate gene, and
up to a configured number of genes are selected per query and sample.

These are similarity-based candidates: selection does not establish orthology,
and a missing hit does not by itself establish gene loss.

### Protein alignments and quality control

Representative proteins are aligned separately for each query using MAFFT or
MUSCLE. CIAlign screens for divergent sequences and insertion-associated
outliers. The workflow removes whole sequences, strips gaps from the retained
proteins, and aligns them again. It records the selected divergence threshold,
removed IDs, and insertion candidates, and produces QC views before and after
filtering. Trusted sequences can be protected through a retain list.

### Gene structure and domain annotation

Representative transcript annotations and the filtered protein alignments feed
GenePainter, which compares intron positions and phases. NCBI taxonomy supplies
species lineages. A separate branch submits selected proteins from the query
species to NCBI Batch CD-Search and joins domain hits with feature annotations.

ESPript combines the alignment, intron phases, and domain annotations into PDFs
with legends. Sequences are grouped by taxonomic class, with the configured
query class first. This branch needs matching gene annotations and an available
query-species representative; the query FASTA alone is not a substitute for
those inputs.

### Additional comparisons

The pairwise comparison branch adds the original query proteins to the
representative set and computes semiglobal identity and similarity relative to
a reference species. It uses BLOSUM62 with free terminal gaps; percentages are
normalized by the shorter sequence length. R scripts render identity heatmaps.

Other branches summarize candidate gene counts and render a class-colored
cladogram from NCBI lineages. The cladogram represents taxonomy rather than a
phylogeny inferred from the protein alignments.

## Repository layout

| Path | Contents |
| --- | --- |
| `snakemake/config/` | Analysis settings, species table, query proteins, and ESPript colors |
| `snakemake/workflow/` | Current orchestration, processing scripts, bundled GenePainter, and Conda environment definitions |
| `profile/default/` | Current execution profile |
| `resources/` | Downloaded and normalized datasets, unified links, protein database, and taxonomy dump |
| `results/<geneset>/` | Analysis tables, alignments, gene structures, and figures |
| `logs/` | Processing and tool logs |
| [docs/configuration.md](docs/configuration.md) | Input formats, parameter reference, dependencies, and execution instructions |

Generated data directories are created as needed under the configured working
directory. Shared resources are outside the gene-set result directory, so runs
in the same working directory should use the same source dataset configuration.

## Getting started

1. Read the [configuration guide](docs/configuration.md) and prepare the required
   software, including an ESPript executable.
2. Edit the species table and query FASTA, then review the analysis settings.
   The checked-in configuration is an example with machine-specific paths.
3. Inspect a dry run before executing the workflow. Commands for the current
   implementation are in the [execution instructions](docs/configuration.md#execution).
4. Start with the alignment QC and filtering reports, then inspect the annotated
   alignment PDFs and representative-hit tables.

## Where to find results

Paths below are relative to `results/<geneset>/`; `<gene>` is the query FASTA ID.

| Location | What to inspect |
| --- | --- |
| `blast_results_raw.tsv`, `blast_results_representative.tsv` | Search evidence and selected candidate proteins with species metadata |
| `msa/` | Original and filtered alignments, threshold scans, removed IDs, and insertion reports |
| `msa/qc/` | Alignment previews, coverage, conservation, entropy, and residue statistics |
| `gff/`, `introns/` | Representative transcript annotations, mappings, and GenePainter outputs |
| `introns/<gene>/<gene>.alignment_intron_phases.pdf` | Alignment annotated with intron phases, domains, and a legend |
| `cdd_results_joined.tsv` | Joined conserved-domain and feature annotations |
| `semiglobal_id_sim_to_*.tsv`, `semiglobal_id_heatmap_*.pdf` | Pairwise identity/similarity tables and identity heatmaps |
| `blast_results_gene_counts.tsv` | Candidate gene counts after collapsing transcript isoforms |
| `taxonomy/` | Species lineages and, when requested, a taxonomy cladogram and color legend |

The current default run builds alignments, QC previews, and annotated alignment
PDFs together with their dependencies. Gene-count tables, identity heatmaps,
and the rendered taxonomy cladogram are additional outputs and are not all
included in that default run.
