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

# Load species data from TSV file
def load_species_data(species_list_file):
    try:
        # Load species data using pandas
        species_df = pd.read_csv(species_list_file, sep='\t')
        print(f"Loaded {len(species_df)} species from {species_list_file}")
        return species_df
    except Exception as e:
        print(f"Error loading species list: {e}")
        return pd.DataFrame()

# Choose preferred annotation software for each sample, checking both pre- and post-renamed files
def select_asg_annotation(asg_samples, annot_dir, software_list):
    selected = {}
    for s in asg_samples:
        for sw in software_list:
            # before rename: look for .aa.xz
            aa_xz = os.path.join(annot_dir, s, f"{sw}.aa.xz")
            # after rename: look for already-generated .faa
            faa   = os.path.join(annot_dir, s, f"{s}.{sw}.faa")
            if os.path.exists(aa_xz) or os.path.exists(faa):
                selected[s] = sw
                break
    return selected

DATA_DIR = config["data"]
REFSEQ_DIR = os.path.join(DATA_DIR, "refseq_data")
ASG_DIR = os.path.join(DATA_DIR,"asg_data")
ANNOT_DIR = os.path.join(ASG_DIR,"sponge_annotations", "results")
REPO_URL  = "https://github.com/Aquatic-Symbiosis-Genomics-Project/sponge_annotations"
SOFTWARE  = ["braker", "galba"]  # preference order
RESULTS_DIR = config["results_dir"]

# Load species data from TSV file
SPECIES_DF = load_species_data(config["species_list"])


# Aggregate final targets, including merged FASTA
rule all:
    input:
        os.path.join(ASG_DIR, "sponge_annotations", ".git"),
        # expand(os.path.join(ANNOT_DIR, "{sample}/{sample}.{software}.faa"),
        #        zip, sample=SELECTED_SAMPLES, software=SELECTED_SW),
        # expand(os.path.join(ANNOT_DIR, "{sample}/{sample}.{software}.gtf.gz"),
        #        zip, sample=SELECTED_SAMPLES, software=SELECTED_SW),
        # expand(os.path.join(REFSEQ_DIR, "{abbr}.{asm}.refseq.faa"),
        #        zip, abbr=[entry[0] for entry in REFSEQ], asm=[entry[4] for entry in REFSEQ]),
        # expand(os.path.join(REFSEQ_DIR, "{abbr}.local.faa"),
        #        abbr=[entry[0] for entry in LOCAL_FILES]),
        os.path.join(RESULTS_DIR, "blast_results_representative.tsv")

# Make results dir
rule make_directories:
    output: directory("logs"), directory(RESULTS_DIR), directory(REFSEQ_DIR), directory(ASG_DIR)
    shell: "mkdir -p logs {RESULTS_DIR} {REFSEQ_DIR} {ASG_DIR}"

# Clone the repository
rule clone_asg_repo:
    output: os.path.join(ASG_DIR, "sponge_annotations", ".git")
    shell:
        """
        if [ ! -d "{output}" ]; then
            git clone {REPO_URL} {ASG_DIR}
        fi
        """

# Process protein FASTA (.aa.xz → .faa)
rule process_asg_faa:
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
rule process_asg_gtf:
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
rule compress_asg_gtf:
    input:
        gtf = os.path.join(ANNOT_DIR, "{sample}/{sample}.{software}.gtf")
    output:
        gtf_gz = os.path.join(ANNOT_DIR, "{sample}/{sample}.{software}.gtf.gz")
    threads: 1
    shell:
        "pigz -p {threads} -c {input.gtf} > {output.gtf_gz}"  

# Merge all selected .faa into one FASTA and compress it

# Initialize sample list and selection map
SELECTED_ASG_ANNOTS   = select_asg_annotation(SPECIES_DF.query('source == "ASG"')['id'], ANNOT_DIR, SOFTWARE)

# Load the table of assemblies using the pandas dataframe
REFSEQ = []
LOCAL_FILES = []
if not SPECIES_DF.empty:
    # Filter for RefSeq sources
    refseq_df = SPECIES_DF.query('source == "RefSeq"')
    if not refseq_df.empty:
        # Convert to list of lists format that the rest of the code expects
        REFSEQ = refseq_df[['id', 'species', 'class', 'source', 'path']].values.tolist()
    # Filter for local files
    local_df = SPECIES_DF.query('source == "local"')
    if not local_df.empty:
        LOCAL_FILES = local_df[['id', 'species', 'class', 'source', 'path']].values.tolist()
# e.g. each entry: ["Aque1","Amphimedon queenslandica","Demospongiae","RefSeq","GCF_000090795.2"]
# or local: ["SkHd2","Halisarca dujardinii","Demospongiae","local","/path/to/file.faa"]

rule merge_faa:
    input:
        asg_faa = [os.path.join(ANNOT_DIR, s, f"{s}.{SELECTED_ASG_ANNOTS[s]}.faa")
                  for s in SELECTED_ASG_ANNOTS.keys()],
        refseq_faa = [os.path.join(REFSEQ_DIR, f"{entry[0]}__{entry[4]}.refseq.faa")
                     for entry in REFSEQ],
        local_faa = [entry[4] for entry in LOCAL_FILES]
    output:
        os.path.join(ANNOT_DIR, "all_samples.faa.gz")
    threads: config["max_threads"]
    shell:
        "cat {input.asg_faa} {input.refseq_faa} {input.local_faa} | pigz -p {threads} > {output}"

# Build a DIAMOND database
rule build_diamond_db:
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

        # Check if the sseqid follows our 4-part naming convention
        # We expect: species.software.gene.transcript
        parts_count = df['sseqid'].str.count('\.') + 1
        invalid_ids = df.loc[parts_count != 4, 'sseqid'].unique()

        if len(invalid_ids) > 0:
            error_msg = "ERROR: Found sequence IDs that don't follow the required 4-part naming convention:\n"
            error_msg += "Sequence IDs must be in format: species.annotation.gene.isoform\n"
            error_msg += f"Examples of problematic IDs: {list(invalid_ids[:3])}\n"
            error_msg += "Please ensure all input FASTA files follow this convention."
            raise Exception(error_msg)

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


rule download_refseq:
    """
    Download genome data using NCBI datasets command-line tool
    """
    output:
        fna = os.path.join(REFSEQ_DIR, "{abbr}__{asm}_genomic.fna"),
        gff = os.path.join(REFSEQ_DIR, "{abbr}__{asm}_genomic.gff")
    log:
        os.path.abspath("logs/{abbr}__{asm}.download.log")
    shell:
        """
        # Create a temporary directory
        TMPDIR=$(mktemp -d)
        cd $TMPDIR

        datasets download genome accession {wildcards.asm} \
            --include genome,gff3 \
            --no-progressbar \
            --filename {wildcards.asm}.zip 2> {log}

        unzip -q {wildcards.asm}.zip && rm {wildcards.asm}.zip
        mv $(find ncbi_dataset -name "*.fna" | head -1) {output.fna}
        mv $(find ncbi_dataset -name "*.gff" | head -1) {output.gff} 
        
        rm -rf $TMPDIR
        """

rule process_refseq_faa:
    """
    From downloaded .fna + .gff, extract proteins and
    rename headers to ABBR.refseq.GeneID.X# using AGAT + Perl.
    """
    input:
        fna=os.path.join(REFSEQ_DIR,"{abbr}__{asm}_genomic.fna"),
        gff=os.path.join(REFSEQ_DIR,"{abbr}__{asm}_genomic.gff")
    output:
        agat_faa=temp("{abbr}__{asm}_genomic.tmp.faa"),
        agat_log=temp("{abbr}__{asm}_genomic.agat.log"),
        faa=os.path.join(REFSEQ_DIR,"{abbr}__{asm}.refseq.faa")
    shell:
        """
        # Extract protein sequences to temporary file
        agat_sp_extract_sequences.pl \\
          -f {input.fna} \\
          -g {input.gff} \\
          --protein \\
          --keep_parent_attributes \\
          --output {output.agat_faa} \\
          &> {output.agat_log}

        # Process headers with Perl
        perl -pe '
          if(/^>/){{
            my ($gid) = $_ =~ /GeneID:(\\d+)/;
            my ($iso) = $_ =~ /isoform\\s+(X\\d+)/;
            $iso ||= "X0";
            $_ = ">{wildcards.abbr}.refseq.$gid.$iso\\n";
          }}' {output.agat_faa} > {output.faa}
        """

