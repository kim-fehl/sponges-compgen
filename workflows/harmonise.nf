nextflow.enable.dsl = 2

include { HARMONISE_SPONGE_DATA } from '../subworkflows/local/harmonise_sponge_data'

params {
    input: String
    outdir: String = 'nextflow_results'
    asg_repo_url: String = 'https://github.com/Aquatic-Symbiosis-Genomics-Project/sponge_annotations'
    annotation_priority: String = 'braker,galba'
}

workflow {
    main:
    sample_rows = channel.fromPath(params.input).splitCsv(header: true)
    harmonised = HARMONISE_SPONGE_DATA(
        file(params.input),
        sample_rows,
        params.asg_repo_url,
        params.annotation_priority
    )

    publish:
    manifests = harmonised.manifests

    onComplete:
    log.info "harmonise completed"

    onError:
    log.error "harmonise failed: ${workflow.errorMessage}"
}

output {
    manifests {
        path { "${params.outdir}/harmonised" }
    }
}
