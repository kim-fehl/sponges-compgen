
# Snakemake workflow to:
#   1. Clone the sponge_annotations repo
#   2. Process annotation results under sponge_annotations/results
#   3. Detect available software outputs per sample (braker preferred over galba)
#   4. Decompress, rename, prefix headers/attributes
#   5. Separate GTF compression into its own rule
#   6. Merge all selected .faa into a single file

import os
from snakemake.io import expand
import pandas as pd

# Load configuration
configfile: "config.yaml"

# Helper: construct repository and annotation paths
def config_paths(data_root):
    repo_dir  = os.path.join(data_root, "sponge_annotations")
    annot_dir = os.path.join(repo_dir, "results")
    return repo_dir, annot_dir

# Discover sample folders under annotation directory
def list_samples(annot_dir):
    return sorted(
        d for d in os.listdir(annot_dir)
        if os.path.isdir(os.path.join(annot_dir, d))
    )

# Choose preferred annotation software for each sample, checking both pre- and post-renamed files
def select_annotation(samples, annot_dir, software_list):
    selected = {}
    for s in samples:
        for sw in software_list:
            # before rename: look for .aa.xz
            aa_xz = os.path.join(annot_dir, s, f"{sw}.aa.xz")
            # after rename: look for already-generated .faa
            faa   = os.path.join(annot_dir, s, f"{s}.{sw}.faa")
            if os.path.exists(aa_xz) or os.path.exists(faa):
                selected[s] = sw
                break
    return selected

REPO_DIR, ANNOT_DIR = config_paths(config["data"])
REPO_URL  = "https://github.com/Aquatic-Symbiosis-Genomics-Project/sponge_annotations"
SOFTWARE  = ["braker", "galba"]  # preference order
RESULTS_DIR = "results"

# Initialize sample list and selection map
SAMPLES           = list_samples(ANNOT_DIR)
SELECTED_ANNOTS   = select_annotation(SAMPLES, ANNOT_DIR, SOFTWARE)


# Aggregate final targets, including merged FASTA
rule all:
    input:
        os.path.join(REPO_DIR, ".git"),
        # expand(os.path.join(ANNOT_DIR, "{sample}/{sample}.{software}.faa"),
        #        zip, sample=SELECTED_SAMPLES, software=SELECTED_SW),
        # expand(os.path.join(ANNOT_DIR, "{sample}/{sample}.{software}.gtf.gz"),
        #        zip, sample=SELECTED_SAMPLES, software=SELECTED_SW),
        os.path.join(RESULTS_DIR, "blast_results_representative.tsv")

# Make results dir
rule mkdir_results:
    output: directory(RESULTS_DIR)
    shell: "mkdir -p {RESULTS_DIR}"

# Clone the repository
rule clone_repo:
    output: os.path.join(REPO_DIR, ".git")
    shell:
        """
        if [ ! -d "{REPO_DIR}/.git" ]; then
            git clone {REPO_URL} {REPO_DIR}
        fi
        """

# Process protein FASTA (.aa.xz → .faa)
rule process_aa:
    input:
        aa_xz = os.path.join(ANNOT_DIR, "{sample}/{software}.aa.xz")
    output:
        faa   = os.path.join(ANNOT_DIR, "{sample}/{sample}.{software}.faa")
    threads: 1
    shell:
        """
        unxz {input.aa_xz}
        mv {wildcards.software}.aa {output.faa}
        seqkit replace \
            -p '^>' \
            -r '>{wildcards.sample}.{wildcards.software}.' \
            --out-file {output.faa} {output.faa}
        """

# Process GTF (decompress and prefix)
rule process_gtf:
    input:
        gtf_xz = os.path.join(ANNOT_DIR, "{sample}/{software}.gtf.xz")
    output:
        gtf    = os.path.join(ANNOT_DIR, "{sample}/{sample}.{software}.gtf")
    threads: 1
    shell:
        """
        unxz {input.gtf_xz}
        mv {wildcards.software}.gtf {output.gtf}
        sed -E \
            "s/(gene_id|transcript_id) \"([^\"]+)\"/\1 \"{wildcards.sample}.{wildcards.software}.\2\"/g" \
            {output.gtf} \
        > {output.gtf}.tmp && mv {output.gtf}.tmp {output.gtf}
        """

# Compress GTF to .gtf.gz
rule compress_gtf:
    input:
        gtf = os.path.join(ANNOT_DIR, "{sample}/{sample}.{software}.gtf")
    output:
        gtf_gz = os.path.join(ANNOT_DIR, "{sample}/{sample}.{software}.gtf.gz")
    threads: 1
    shell:
        "pigz -p {threads} -c {input.gtf} > {output.gtf_gz}"  

# Merge all selected .faa into one FASTA and compress it
rule merge_faa:
    input:
        [os.path.join(ANNOT_DIR,s,f"{s}.{SELECTED_ANNOTS[s]}.faa")
         for s in SELECTED_ANNOTS.keys()] #+ [config["extra_faa"].split()]
    output:
        os.path.join(ANNOT_DIR, "all_samples.faa.gz")
    threads: config["max_threads"]
    shell:
        "cat {input} | pigz -p {threads}  > {output}"

# Build a DIAMOND database
rule diamond_db:
    input:
        os.path.join(ANNOT_DIR, "all_samples.faa.gz")
    output:
        os.path.join(ANNOT_DIR, "all_samples.dmnd")
    threads: 1
    shell:
        "gunzip -c {input} | diamond makedb --in - -d {output}"

# Run DIAMOND search with identity and coverage filters
rule diamond_search:
    input:
        db    = os.path.join(ANNOT_DIR, "all_samples.dmnd"),
        query = config["query"]
    output:
        raw      = os.path.join(RESULTS_DIR, "blast_results_raw.tsv")
    params:
        evalue    = config["evalue"],
        matrix    = config["matrix"],
        min_id    = config["min_id"],
        min_qcov  = config["min_qcov"],
        min_scov  = config["min_scov"],
        fmt6      = config["blast_fields"]
    threads: config["max_threads"]
    shell:
        "diamond blastp --very-sensitive --db {input.db} \
            --query {input.query} \
            --out {output.raw} \
            --outfmt 6 {params.fmt6} \
            --evalue {params.evalue} \
            --matrix {params.matrix} \
            --id {params.min_id} \
            --query-cover {params.min_qcov} \
            --subject-cover {params.min_scov} \
            -k0 -p {threads}"

# Select best hits per gene using pandas
rule select_best_hits:
    input:
        raw=os.path.join(RESULTS_DIR, "blast_results_raw.tsv")
    output:
        selected       = os.path.join(RESULTS_DIR, "blast_results_selected.tsv"),
        representative = os.path.join(RESULTS_DIR, "blast_results_representative.tsv")
    run:
        # Load results
        df = pd.read_csv(input.raw, sep='\t', header=None, names=config["blast_fields"].split())
        # Split sseqid into fields
        df[['species','software','gene','transcript']] = df['sseqid'].str.split('.', expand=True)
        # Compute length difference
        df['len_diff'] = (df['length'] - df['qlen']).abs()
        # Sort and select best per species+gene
        df_sorted = df.sort_values(
            by=['gene','species','pident','len_diff','sseqid'],
            ascending=[True,True,False,True,True]
        )
        # Selected results: reduced transcripts diversity
        df_best = df_sorted.drop_duplicates(subset=['gene','species'], keep='first')
        df_best.to_csv(output.selected, sep='\t', index=False)

        # Representative: one per species
        df_rep = df_sorted.drop_duplicates(subset=['species'],keep='first')
        df_rep.to_csv(output.representative,sep='\t',index=False)