process EXTRACT_REPRESENTATIVE_GFF {
    tag "${meta.sample_id}"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    tuple val(meta), path(gff)
    path representatives

    output:
    tuple val(meta), path("${meta.sample_id}.representative.gff"), emit: gff

    script:
    """
    extract_representative_gff.py --representatives ${representatives} --sample-id ${meta.sample_id} --gff ${gff} --output ${meta.sample_id}.representative.gff
    """

    stub:
    """
    touch ${meta.sample_id}.representative.gff
    """
}

process BUILD_GENEPAINTER_MAPPINGS {
    tag "genepainter_maps"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path representatives

    output:
    path "transcripts_to_species.txt", emit: species_map
    path "transcripts_renamed.tsv", emit: rename_map
    path "transcript_metadata.tsv", emit: metadata_map

    script:
    """
    build_genepainter_mappings.py \\
      --representatives ${representatives} \\
      --species-map transcripts_to_species.txt \\
      --rename-map transcripts_renamed.tsv \\
      --metadata-map transcript_metadata.tsv
    """

    stub:
    """
    touch transcripts_to_species.txt
    touch transcripts_renamed.tsv
    touch transcript_metadata.tsv
    """
}

process SPLIT_AND_RENAME_GFF {
    tag "${meta.sample_id}"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    tuple val(meta), path(gff)
    path rename_map

    output:
    tuple val(meta), path("${meta.sample_id}_gffs"), emit: outdir

    script:
    """
    mkdir -p ${meta.sample_id}_gffs
    split_and_rename_gff.py --gff ${gff} --rename-map ${rename_map} --outdir ${meta.sample_id}_gffs
    """

    stub:
    """
    mkdir -p ${meta.sample_id}_gffs
    """
}

process COLLECT_TRANSCRIPT_GFFS {
    tag "collect_transcript_gffs"
    label 'process_low'

    input:
    path gff_dirs

    output:
    path "transcript_level_gff", emit: outdir

    script:
    def args = gff_dirs.collect { item -> item.toString() }.join(' ')
    """
    mkdir -p transcript_level_gff
    for dir in ${args}; do
      sample=\$(basename "\$dir")
      for gff in "\$dir"/*.gff; do
        [ -e "\$gff" ] || continue
        ln -sf "\$gff" transcript_level_gff/\$(basename "\$gff")
      done
    done
    """

    stub:
    """
    mkdir -p transcript_level_gff
    """
}

process TRIMAL_ALIGN {
    tag "${meta.id}"
    label 'process_medium'

    conda "${projectDir}/envs/bio-tools.yml"

    input:
    tuple val(meta), path(fasta)
    val resoverlap
    val seqoverlap

    output:
    tuple val(meta), path("${meta.id}.trimmed.faa"), emit: fasta

    script:
    """
    trimal -in ${fasta} -out ${meta.id}.trimmed.faa -resoverlap ${resoverlap} -seqoverlap ${seqoverlap}
    """

    stub:
    """
    touch ${meta.id}.trimmed.faa
    """
}

process GENEPAINTER_RUN {
    tag "${meta.id}"
    label 'process_medium'

    conda "${projectDir}/envs/bio-tools.yml"

    input:
    tuple val(meta), path(msa)
    path taxonomy_lineages
    path tx_to_species
    path transcript_gff_dir
    val gene_painter_dir

    output:
    tuple val(meta), path("${meta.id}-normal.svg"), path("${meta.id}-reduced.svg"), path("${meta.id}.introns.pdf"), path("${meta.id}-alignment.fas"), path("${meta.id}-std.txt"), emit: out

    script:
    """
    ruby ${gene_painter_dir}/gene_painter.rb \\
      -i ${msa} \\
      -p ${transcript_gff_dir} \\
      --path-to-output ./ \\
      --outfile ${meta.id} \\
      --svg --svg-format both --alignment \\
      --taxonomy ${taxonomy_lineages} \\
      --taxonomy-to-fasta ${tx_to_species}

    rsvg-convert -f pdf --page-width=11.7in --page-height=8.3in --width=9.7in --keep-aspect-ratio --top=1in --left=1in \\
      -o ${meta.id}.introns.pdf ${meta.id}-normal.svg ${meta.id}-reduced.svg
    """

    stub:
    """
    touch ${meta.id}-normal.svg
    touch ${meta.id}-reduced.svg
    touch ${meta.id}.introns.pdf
    touch ${meta.id}-alignment.fas
    touch ${meta.id}-std.txt
    """
}

process GENEPAINTER_TO_TSV {
    tag "${meta.id}"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    tuple val(meta), path(alignment_fasta)
    path metadata_map

    output:
    tuple val(meta), path("${meta.id}.introns.tsv"), emit: tsv

    script:
    """
    genepainter_get_intron_positions_table.py --alignment-fasta ${alignment_fasta} --header-metadata ${metadata_map} --output ${meta.id}.introns.tsv
    """

    stub:
    """
    touch ${meta.id}.introns.tsv
    """
}

process CDD_SEARCH {
    tag "${mode}"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path fasta
    val mode

    output:
    path "cdd_results.${mode}.tsv", emit: tsv

    script:
    """
    cdd_search_query.py --input-fasta ${fasta} --mode ${mode} --output cdd_results.${mode}.tsv
    """

    stub:
    """
    touch cdd_results.${mode}.tsv
    """
}

process CDD_COLLECT {
    tag "cdd_collect"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path feats
    path hits

    output:
    path "cdd_results_joined.tsv", emit: tsv

    script:
    """
    cdd_collect_results.py --feats ${feats} --hits ${hits} --output cdd_results_joined.tsv
    """

    stub:
    """
    touch cdd_results_joined.tsv
    """
}

process ESPRIPT_PREPARE {
    tag "${meta.id}"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    tuple val(meta), path(alignment)
    path introns
    path cdd
    path queries
    path colors

    output:
    tuple val(meta), path("${meta.id}.grouped.aln"), path("${meta.id}.grouped.inp"), path("${meta.id}.grouped.legend.tsv"), emit: out

    script:
    """
    espript_prepare_input.py \\
      --alignment ${alignment} \\
      --introns ${introns} \\
      --cdd ${cdd} \\
      --queries ${queries} \\
      --query-id ${meta.id} \\
      --colors ${colors} \\
      --output-aln ${meta.id}.grouped.aln \\
      --output-inp ${meta.id}.grouped.inp \\
      --output-legend ${meta.id}.grouped.legend.tsv
    """

    stub:
    """
    touch ${meta.id}.grouped.aln
    touch ${meta.id}.grouped.inp
    touch ${meta.id}.grouped.legend.tsv
    """
}

process ESPRIPT_RUN {
    tag "${meta.id}"
    label 'process_medium'

    conda "${projectDir}/envs/bio-tools.yml"

    input:
    tuple val(meta), path(aln), path(inp)
    val espript_path

    output:
    tuple val(meta), path("${meta.id}.grouped.ps"), emit: ps

    script:
    """
    cd \$(dirname ${inp})
    ${espript_path} < \$(basename ${inp}) > ${meta.id}.espript.log 2>&1
    mv \$(basename ${inp} .inp).ps ${meta.id}.grouped.ps
    """

    stub:
    """
    touch ${meta.id}.grouped.ps
    """
}

process ESPRIPT_ADD_LEGEND {
    tag "${meta.id}"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    tuple val(meta), path(ps)
    path legend
    path colors

    output:
    tuple val(meta), path("${meta.id}.grouped.legend.ps"), emit: ps

    script:
    """
    espript_add_legend_to_alignment.py --ps-in ${ps} --ps-out ${meta.id}.grouped.legend.ps --legend ${legend} --colors ${colors}
    """

    stub:
    """
    touch ${meta.id}.grouped.legend.ps
    """
}

process PS_TO_PDF {
    tag "${meta.id}"
    label 'process_low'

    conda "${projectDir}/envs/bio-tools.yml"

    input:
    tuple val(meta), path(ps)

    output:
    tuple val(meta), path("${meta.id}.alignment_intron_phases.pdf"), emit: pdf

    script:
    """
    ps2pdf ${ps} ${meta.id}.alignment_intron_phases.pdf
    """

    stub:
    """
    touch ${meta.id}.alignment_intron_phases.pdf
    """
}
