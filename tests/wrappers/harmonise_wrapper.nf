nextflow.enable.dsl = 2

include { HARMONISE_SPONGE_DATA } from '../../subworkflows/local/harmonise_sponge_data'

params {
    input: String
}

workflow {
    main:
    sample_rows = channel.fromPath(params.input).splitCsv(header: true)
    HARMONISE_SPONGE_DATA(
        file(params.input),
        sample_rows,
        'https://github.com/Aquatic-Symbiosis-Genomics-Project/sponge_annotations',
        'braker,galba'
    )
}
