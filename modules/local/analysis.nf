process MATERIALISE_QUERIES {
    tag "queries"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path queriesheet

    output:
    path "queries.faa", emit: fasta
    path "queries.tsv", emit: table

    script:
    """
    materialize_queries.py --queries ${queriesheet} --output-fasta queries.faa --output-table queries.tsv
    """

    stub:
    """
    touch queries.faa
    touch queries.tsv
    """
}

process MERGE_FASTAS {
    tag "merge_fastas"
    label 'process_low'

    conda "${projectDir}/envs/bio-tools.yml"

    input:
    path fastas

    output:
    path "all_samples.faa.gz", emit: fasta

    script:
    def args = fastas.collect { item -> item.toString() }.join(' ')
    """
    for fasta in ${args}; do
      cat "\$fasta"
      printf '\\n'
    done | pigz -p ${task.cpus} > all_samples.faa.gz
    """

    stub:
    """
    touch all_samples.faa.gz
    """
}

process PROCESS_BLAST_HITS {
    tag "${mode}"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path blast_tsv
    path protein_table
    val mode
    val blast_fields
    val max_gene_results

    output:
    path "${mode}.tsv", emit: table

    script:
    def blastArgs = blast_fields.join(' ')
    """
    process_blast_hits.py \\
      --input ${blast_tsv} \\
      --output ${mode}.tsv \\
      --protein-table ${protein_table} \\
      --blast-fields ${blastArgs} \\
      --mode ${mode} \\
      --max-gene-results ${max_gene_results}
    """

    stub:
    """
    touch ${mode}.tsv
    """
}

process EXTRACT_TABLE_IDS {
    tag "${meta.id}"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    tuple val(meta), path(table)
    val column
    val filter_column
    val filter_value

    output:
    tuple val(meta), path("${meta.id}.ids"), emit: ids

    script:
    def filterArg = filter_column && filter_value ? "--filter-column ${filter_column} --filter-value ${filter_value}" : ""
    """
    extract_table_ids.py --table ${table} --column ${column} ${filterArg} --output ${meta.id}.ids
    """

    stub:
    """
    touch ${meta.id}.ids
    """
}

process ADD_QUERY_TO_REPRESENTATIVES {
    tag "add_query"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path rep_fasta
    path rep_table
    path query_fasta
    path query_table

    output:
    path "representatives_with_query.faa", emit: fasta
    path "representatives_with_query.tsv", emit: table

    script:
    """
    add_query_to_representatives.py \\
      --rep-fasta ${rep_fasta} \\
      --rep-table ${rep_table} \\
      --query-fasta ${query_fasta} \\
      --query-table ${query_table} \\
      --output-fasta representatives_with_query.faa \\
      --output-table representatives_with_query.tsv
    """

    stub:
    """
    touch representatives_with_query.faa
    touch representatives_with_query.tsv
    """
}

process COMPUTE_SEMIGLOBAL {
    tag "${reference_species}"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path fasta
    path representatives
    val reference_species

    output:
    path "${reference_species}.semiglobal.tsv", emit: table

    script:
    """
    compute_semiglobal_alignment_metrics.py \\
      --subject-fasta ${fasta} \\
      --representatives ${representatives} \\
      --reference-species "${reference_species}" \\
      --output "${reference_species}.semiglobal.tsv"
    """

    stub:
    """
    touch "${reference_species}.semiglobal.tsv"
    """
}

process SPLIT_FASTA_BY_QUERY {
    tag "split_queries"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path fasta
    path representatives

    output:
    path "split", emit: outdir
    path "split/manifest.tsv", emit: manifest

    script:
    """
    mkdir -p split
    split_fasta_by_query.py --fasta ${fasta} --representatives ${representatives} --outdir split
    """

    stub:
    """
    mkdir -p split
    printf 'gene_name\\tfasta\\n' > split/manifest.tsv
    """
}

process ADD_SPECIES_TO_FASTA_HEADERS {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(fasta)
    path rename_map

    output:
    tuple val(meta), path("${meta.id}.renamed.faa"), emit: fasta

    script:
    """
    add_species_to_fasta_headers.sh \\
      --rename-map ${rename_map} \\
      --input-fasta ${fasta} \\
      --output-fasta ${meta.id}.renamed.faa
    """

    stub:
    """
    touch ${meta.id}.renamed.faa
    """
}

process FILTER_QUERY_SPECIES_FASTA {
    tag "filter_query_species"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path fasta
    val query_species

    output:
    path "query_species.faa", emit: fasta

    script:
    """
    filter_query_species_fasta.py --input-fasta ${fasta} --species "${query_species}" --output query_species.faa
    """

    stub:
    """
    touch query_species.faa
    """
}
