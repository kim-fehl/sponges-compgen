
### taxonomy\_\_get\_lineages\_from\_taxdump.py

* Reads `names.dmp` and `nodes.dmp` directly from a `taxdump.tar.gz` (no extraction).
* Maps each species in `snakemake/config/species.csv` (`species` column) to its NCBI lineage.
* Outputs one `;`-separated lineage per species, preserving CSV order.
* Fails fast if CSV schema is wrong; warns for species not in dump.

### taxonomy\_\_render\_tree\_by\_class.py

* Inputs: Newick tree + `snakemake/config/species.csv` (needs `species,class`).
* Colors branches by taxonomic class (deterministic palette; mixed clades gray).
* Labels leaf text in class color; saves a compact legend TSV.
* Outputs: colored tree PDF + `legend.tsv`. Fails if class mapping ambiguous/missing.

### cdd\_\_search\_query.py

* Submits FASTA to NCBI Batch CD-Search (`bwrpsb.cgi`) with `tdata={hits|feats}`.
* Parses `#cdsid`, polls until `#status 0`, then writes the completed TSV.
* Handles “still running” state; raises on failure.

### cdd\_\_collect\_results.py

* Loads `cdd_results.hits.tsv` and `.feats.tsv` (skips headers/blank lines).
* Normalizes `Query` (strips `Q#… ->` and `>`), joins feats→hits on `(Query, source domain) = (Query, PSSM-ID)`.
* Ensures `(Query, PSSM-ID)` unique on the right; fails otherwise.
* Builds `domain_annot` as `Accession | Short_name | Title` (or just `Title` if accessions empty).
* Outputs a clean, stable TSV for downstream use.

### espript\_\_prepare\_input.py

* Reads multiple inputs: grouped alignment FASTA, intron table, **joined CDD** table.
* Sorts sequences by class (query class first), writes wrapped `.aln`.
* Builds Q-lines (intron phases 0/1/2) with fixed color letters.
* Parses CDD `coordinates`; generates per-domain annotations:

  * `U` triangles for sites/multi-ranges
  * `K` stroke for a single continuous range (e.g., `R601–F624`)
* Packs overlapping domain annotations into **layers** (interval graph coloring).
* Emits **multi-series** ESPript `.inp`:

  * Series 1: full header + `@ruler` + `@col` (from `snakemake/config/espript_colors.tsv`) + Q + layer1 commands.
  * Series ≥2: only lines 1–5; **line 5’s 4th number = negative layer index** (`-2`, `-3`, …), then `@skip` and that layer’s commands.
  * Uses `" +"` continuation on line 1 for all but last series.
* Writes `*.legend.tsv` (`symbol	color_char	label`) aggregating intron phases + domain labels.

### espript\_\_add\_legend\_to\_alignment.py

* Post-processes ESPript `.ps` to place a legend **just below** the alignment.
* Detects y-position from text drawing, falls back gracefully if not found.
* Reads `*.legend.tsv` and `snakemake/config/espript_colors.tsv`, draws colored boxes + labels.
* Injects legend block before `showpage` and writes updated PS.
