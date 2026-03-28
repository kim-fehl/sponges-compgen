nextflow.enable.dsl = 2

include { CURRENT_ANALYSIS } from './subworkflows/local/current_analysis'

params {
    input: String
    queries: String
    outdir: String = 'nextflow_results'
    asg_repo_url: String = 'https://github.com/Aquatic-Symbiosis-Genomics-Project/sponge_annotations'
    annotation_priority: String = 'braker,galba'
    blast_fields: String = 'qseqid sseqid qcovhsp pident ppos length qlen slen qstart qend sstart send mismatch gapopen evalue bitscore'
    max_gene_results: Integer = 8
    reference_species: String = ''
    trimal_resoverlap: Float = 0.9f
    trimal_seqoverlap: Integer = 80
    gene_painter_dir: String = "${projectDir}/snakemake/workflow/scripts/gene_painter"
    espript_path: String = '/home/kim/bin/ESPript'
    taxdump: String = ''
    colors: String = "${projectDir}/snakemake/config/espript_colors.tsv"
    enable_taxonomy: Boolean = true
    enable_genepainter: Boolean = true
    enable_cdd: Boolean = true
    enable_espript: Boolean = true
}

workflow {
    main:
    sample_rows = channel.fromPath(params.input).splitCsv(header: true)
    analysis = CURRENT_ANALYSIS(
        file(params.input),
        sample_rows,
        file(params.queries),
        params.asg_repo_url,
        params.annotation_priority,
        params.blast_fields.tokenize(' '),
        params.max_gene_results,
        params.reference_species,
        params.trimal_resoverlap,
        params.trimal_seqoverlap,
        params.taxdump,
        file(params.colors),
        params.gene_painter_dir,
        params.espript_path,
        params.enable_taxonomy,
        params.enable_genepainter,
        params.enable_cdd,
        params.enable_espript
    )

    publish:
    harmonised_manifests = analysis.harmonised
    representative_hits = analysis.representatives
    representative_hits_with_query = analysis.representatives_with_query
    semiglobal = analysis.semiglobal
    taxonomy_pdf = analysis.taxonomy_pdf
    intron_pdfs = analysis.intron_pdfs
    espript_pdfs = analysis.espript_pdfs

    onComplete:
    log.info "current_analysis completed"

    onError:
    log.error "current_analysis failed: ${workflow.errorMessage}"
}

output {
    harmonised_manifests {
        path { "${params.outdir}/harmonised" }
    }

    representative_hits {
        path { "${params.outdir}/analysis/representatives" }
    }

    representative_hits_with_query {
        path { "${params.outdir}/analysis/representatives_with_query" }
    }

    semiglobal {
        path { "${params.outdir}/analysis/semiglobal" }
    }

    taxonomy_pdf {
        path { "${params.outdir}/analysis/taxonomy" }
    }

    intron_pdfs {
        path { "${params.outdir}/analysis/introns" }
    }

    espript_pdfs {
        path { "${params.outdir}/analysis/espript" }
    }
}
