process VALIDATE_SAMPLE_SHEET {
    tag "validate_samples"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path samplesheet

    output:
    path "validated_samples.ok", emit: ok

    script:
    """
    validate_inputs.py --samples ${samplesheet}
    touch validated_samples.ok
    """

    stub:
    """
    touch validated_samples.ok
    """
}

process VALIDATE_QUERY_SHEET {
    tag "validate_queries"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path samplesheet
    path queriesheet

    output:
    path "validated_queries.ok", emit: ok

    script:
    """
    validate_inputs.py --samples ${samplesheet} --queries ${queriesheet}
    touch validated_queries.ok
    """

    stub:
    """
    touch validated_queries.ok
    """
}

process FETCH_ASG_ANNOTATIONS {
    tag "asg_annotations"
    label 'process_low'

    conda "${projectDir}/envs/bio-tools.yml"

    input:
    val repo_url

    output:
    path "sponge_annotations", emit: repo

    script:
    """
    git clone --depth 1 ${repo_url} sponge_annotations
    """

    stub:
    """
    mkdir -p sponge_annotations/results
    """
}

process DOWNLOAD_ASG_GENOME {
    tag "${meta.sample_id}"
    label 'process_medium'

    conda "${projectDir}/envs/bio-tools.yml"

    input:
    tuple val(meta), val(asg_download_id)

    output:
    tuple val(meta), path("${meta.sample_id}.asg.fna.gz"), emit: genome

    script:
    """
    curl -fsSL https://asg_hubs.cog.sanger.ac.uk/${asg_download_id}/${asg_download_id}.fa.masked | pigz -c > ${meta.sample_id}.asg.fna.gz
    """

    stub:
    """
    touch ${meta.sample_id}.asg.fna.gz
    """
}

process PROCESS_ASG_SAMPLE {
    tag "${meta.sample_id}"
    label 'process_medium'

    conda "${projectDir}/envs/bio-tools.yml"

    input:
    tuple val(meta), path(genome)
    path annotations_repo
    val priority

    output:
    tuple val(meta), path("${meta.sample_id}.asg.fna.gz"), path("${meta.sample_id}.asg.gff"), path("${meta.sample_id}.asg.faa"), emit: sample

    script:
    """
    cp ${genome} ${meta.sample_id}.asg.fna.gz
    process_asg_files.sh \\
      --sample ${meta.sample_id} \\
      --annotations-dir ${annotations_repo}/results \\
      --priority ${priority} \\
      --faa-out ${meta.sample_id}.asg.faa \\
      --gff-out ${meta.sample_id}.asg.gff
    """

    stub:
    """
    touch ${meta.sample_id}.asg.fna.gz
    touch ${meta.sample_id}.asg.gff
    touch ${meta.sample_id}.asg.faa
    """
}

process DOWNLOAD_REFSEQ_SAMPLE {
    tag "${meta.sample_id}"
    label 'process_medium'

    conda "${projectDir}/envs/bio-tools.yml"

    input:
    tuple val(meta), val(accession)

    output:
    tuple val(meta), path("${meta.sample_id}.refseq_original.fna"), path("${meta.sample_id}.refseq_original.faa"), path("${meta.sample_id}.refseq_original.gff"), emit: raw

    script:
    """
    datasets download genome accession ${accession} \\
        --include genome,gff3,protein \\
        --no-progressbar \\
        --filename ${meta.sample_id}.zip
    unzip -q ${meta.sample_id}.zip -d download
    mv \$(find download/ncbi_dataset -name "*.fna" | head -1) ${meta.sample_id}.refseq_original.fna
    mv \$(find download/ncbi_dataset -name "*.faa" | head -1) ${meta.sample_id}.refseq_original.faa
    mv \$(find download/ncbi_dataset -name "*.gff" | head -1) ${meta.sample_id}.refseq_original.gff
    """

    stub:
    """
    touch ${meta.sample_id}.refseq_original.fna
    touch ${meta.sample_id}.refseq_original.faa
    touch ${meta.sample_id}.refseq_original.gff
    """
}

process NORMALISE_REFSEQ_SAMPLE {
    tag "${meta.sample_id}"
    label 'process_medium'

    conda "${projectDir}/envs/bio-tools.yml"

    input:
    tuple val(meta), path(genome), path(faa), path(gff)

    output:
    tuple val(meta), path("${meta.sample_id}.refseq_original.fna"), path("${meta.sample_id}.refseq.gff"), path("${meta.sample_id}.refseq.faa"), path("${meta.sample_id}.refseq.name_mapping.tsv"), emit: sample

    script:
    """
    process_refseq_data.py \\
      --faa-in ${faa} \\
      --gff-in ${gff} \\
      --map-tsv ${meta.sample_id}.refseq.name_mapping.tsv \\
      --gff-out ${meta.sample_id}.refseq.renamed.gff.gz \\
      --faa-out ${meta.sample_id}.refseq.faa \\
      --sample ${meta.sample_id}

    size=\$(stat -c%s "${meta.sample_id}.refseq.renamed.gff.gz")
    threshold=\$((50 * 1024 * 1024))
    if [ "\$size" -gt "\$threshold" ]; then
      gzip -cd "${meta.sample_id}.refseq.renamed.gff.gz" > "${meta.sample_id}.refseq.gff"
    else
      agat_convert_sp_gxf2gxf.pl --gff "${meta.sample_id}.refseq.renamed.gff.gz" --output "${meta.sample_id}.refseq.gff"
    fi
    cp ${genome} ${meta.sample_id}.refseq_original.fna
    """

    stub:
    """
    touch ${meta.sample_id}.refseq_original.fna
    touch ${meta.sample_id}.refseq.gff
    touch ${meta.sample_id}.refseq.faa
    touch ${meta.sample_id}.refseq.name_mapping.tsv
    """
}

process PREPARE_LOCAL_SAMPLE {
    tag "${meta.sample_id}"
    label 'process_low'

    conda "${projectDir}/envs/bio-tools.yml"

    input:
    tuple val(meta), path(genome), path(gff), path(faa)

    output:
    tuple val(meta), path("${meta.sample_id}.local.fna.gz"), path("${meta.sample_id}.local.gff"), path("${meta.sample_id}.local.faa"), emit: sample

    script:
    """
    if [[ "${genome}" == *.gz ]]; then
      cp ${genome} ${meta.sample_id}.local.fna.gz
    else
      gzip -c ${genome} > ${meta.sample_id}.local.fna.gz
    fi
    cp ${gff} ${meta.sample_id}.local.gff
    cp ${faa} ${meta.sample_id}.local.faa
    """

    stub:
    """
    touch ${meta.sample_id}.local.fna.gz
    touch ${meta.sample_id}.local.gff
    touch ${meta.sample_id}.local.faa
    """
}

process GFFREAD_EXTRACT {
    tag "${meta.sample_id}"
    label 'process_medium'

    conda "${projectDir}/envs/bio-tools.yml"

    input:
    tuple val(meta), path(genome), path(gff), path(faa)

    output:
    tuple val(meta), path(genome), path(gff), path(faa), path("${meta.sample_id}.transcripts.fa"), path("${meta.sample_id}.cds.fa"), emit: sample

    script:
    """
    if [[ "${genome}" == *.gz ]]; then
      gzip -cd ${genome} > genome.fa
      genome_ref=genome.fa
    else
      genome_ref=${genome}
    fi
    gffread ${gff} -g \${genome_ref} -w ${meta.sample_id}.transcripts.fa -x ${meta.sample_id}.cds.fa
    """

    stub:
    """
    touch ${meta.sample_id}.transcripts.fa
    touch ${meta.sample_id}.cds.fa
    """
}

process BUILD_SAMPLE_TABLES {
    tag "${meta.sample_id}"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    tuple val(meta), path(genome), path(gff), path(faa), path(transcripts), path(cds)

    output:
    tuple val(meta), path("${meta.sample_id}.sample.tsv"), path("${meta.sample_id}.genes.tsv"), path("${meta.sample_id}.transcripts.tsv"), path("${meta.sample_id}.proteins.tsv"), path("${meta.sample_id}.features.tsv"), path(genome), path(gff), path(faa), path(transcripts), path(cds), emit: sample

    script:
    """
    build_harmonisation_tables.py \\
      --sample-id ${meta.sample_id} \\
      --species "${meta.species}" \\
      --tax-class "${meta.tax_class}" \\
      --source ${meta.source} \\
      --genome ${genome} \\
      --gff ${gff} \\
      --protein-fasta ${faa} \\
      --transcript-fasta ${transcripts} \\
      --cds-fasta ${cds} \\
      --outdir sample_tables
    cp sample_tables/sample.tsv ${meta.sample_id}.sample.tsv
    cp sample_tables/genes.tsv ${meta.sample_id}.genes.tsv
    cp sample_tables/transcripts.tsv ${meta.sample_id}.transcripts.tsv
    cp sample_tables/proteins.tsv ${meta.sample_id}.proteins.tsv
    cp sample_tables/features.tsv ${meta.sample_id}.features.tsv
    """

    stub:
    """
    touch ${meta.sample_id}.sample.tsv
    touch ${meta.sample_id}.genes.tsv
    touch ${meta.sample_id}.transcripts.tsv
    touch ${meta.sample_id}.proteins.tsv
    touch ${meta.sample_id}.features.tsv
    """
}

process AGGREGATE_HARMONISATION_MANIFESTS {
    tag "aggregate_harmonised_manifests"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path sample_tables
    path gene_tables
    path transcript_tables
    path protein_tables
    path feature_tables

    output:
    path "manifests", emit: manifests

    script:
    def sampleArgs = sample_tables.collect { item -> item.toString() }.join(' ')
    def geneArgs = gene_tables.collect { item -> item.toString() }.join(' ')
    def transcriptArgs = transcript_tables.collect { item -> item.toString() }.join(' ')
    def proteinArgs = protein_tables.collect { item -> item.toString() }.join(' ')
    def featureArgs = feature_tables.collect { item -> item.toString() }.join(' ')
    """
    aggregate_manifests.py \\
      --samples ${sampleArgs} \\
      --genes ${geneArgs} \\
      --transcripts ${transcriptArgs} \\
      --proteins ${proteinArgs} \\
      --features ${featureArgs} \\
      --outdir manifests
    """

    stub:
    """
    mkdir -p manifests
    touch manifests/samples.csv
    touch manifests/genes.csv
    touch manifests/transcripts.csv
    touch manifests/proteins.csv
    touch manifests/features.csv
    """
}
