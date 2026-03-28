process DOWNLOAD_TAXDUMP {
    tag "taxdump"
    label 'process_low'

    conda "${projectDir}/envs/bio-tools.yml"

    output:
    path "taxdump.tar.gz", emit: taxdump

    script:
    """
    wget -O taxdump.tar.gz ftp://ftp.ncbi.nih.gov/pub/taxonomy/taxdump.tar.gz
    """

    stub:
    """
    touch taxdump.tar.gz
    """
}

process TAXONOMY_GET_LINEAGES {
    tag "taxonomy_lineages"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path taxdump
    path samples_csv

    output:
    path "taxonomy_lineages.txt", emit: lineages

    script:
    """
    taxonomy_get_lineages_from_taxdump.py --taxdump ${taxdump} --species-csv ${samples_csv} --output taxonomy_lineages.txt
    """

    stub:
    """
    touch taxonomy_lineages.txt
    """
}

process TAXONOMY_BUILD_CLADOGRAM {
    tag "taxonomy_cladogram"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path lineages

    output:
    path "cladogram.nwk", emit: newick
    path "nodes.tsv", emit: nodes

    script:
    """
    taxonomy_build_cladogram.py --lineages ${lineages} --newick cladogram.nwk --nodes nodes.tsv
    """

    stub:
    """
    touch cladogram.nwk
    touch nodes.tsv
    """
}

process TAXONOMY_RENDER_BY_CLASS {
    tag "taxonomy_render"
    label 'process_low'

    conda "${projectDir}/envs/python-tools.yml"

    input:
    path newick
    path samples_csv

    output:
    path "cladogram.pdf", emit: pdf
    path "class_colors.tsv", emit: legend

    script:
    """
    taxonomy_render_tree_by_class.py --newick ${newick} --samples ${samples_csv} --pdf cladogram.pdf --legend class_colors.tsv
    """

    stub:
    """
    touch cladogram.pdf
    touch class_colors.tsv
    """
}
