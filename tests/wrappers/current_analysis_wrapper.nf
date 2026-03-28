nextflow.enable.dsl = 2

include { CURRENT_ANALYSIS } from '../../subworkflows/local/current_analysis'

params {
    input: String
    queries: String
    colors: String
}

workflow {
    main:
    sample_rows = channel.fromPath(params.input).splitCsv(header: true)
    CURRENT_ANALYSIS(
        file(params.input),
        sample_rows,
        file(params.queries),
        'https://github.com/Aquatic-Symbiosis-Genomics-Project/sponge_annotations',
        'braker,galba',
        'qseqid sseqid qcovhsp pident ppos length qlen slen qstart qend sstart send mismatch gapopen evalue bitscore'.tokenize(' '),
        2,
        'Homo sapiens',
        0.9f,
        80,
        '',
        file(params.colors),
        "${projectDir}/../../snakemake/workflow/scripts/gene_painter",
        '/home/kim/bin/ESPript',
        false,
        false,
        false,
        false
    )
}
