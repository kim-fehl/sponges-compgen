include { HARMONISE_SPONGE_DATA } from './harmonise_sponge_data'
include { DIAMOND_MAKEDB } from '../../modules/nf-core/diamond/makedb/main'
include { DIAMOND_BLASTP } from '../../modules/nf-core/diamond/blastp/main'
include { MUSCLE } from '../../modules/nf-core/muscle/main'
include { SEQKIT_GREP } from '../../modules/nf-core/seqkit/grep/main'
include {
    VALIDATE_QUERY_SHEET
} from '../../modules/local/harmonisation'
include {
    MATERIALISE_QUERIES
    MERGE_FASTAS
    PROCESS_BLAST_HITS
    EXTRACT_TABLE_IDS
    ADD_QUERY_TO_REPRESENTATIVES
    COMPUTE_SEMIGLOBAL
    SPLIT_FASTA_BY_QUERY
    ADD_SPECIES_TO_FASTA_HEADERS
} from '../../modules/local/analysis'
include {
    DOWNLOAD_TAXDUMP
    TAXONOMY_GET_LINEAGES
    TAXONOMY_BUILD_CLADOGRAM
    TAXONOMY_RENDER_BY_CLASS
} from '../../modules/local/taxonomy'
include {
    EXTRACT_REPRESENTATIVE_GFF
    BUILD_GENEPAINTER_MAPPINGS
    SPLIT_AND_RENAME_GFF
    COLLECT_TRANSCRIPT_GFFS
    TRIMAL_ALIGN
    GENEPAINTER_RUN
    GENEPAINTER_TO_TSV
    CDD_SEARCH
    CDD_COLLECT
    ESPRIPT_PREPARE
    ESPRIPT_RUN
    ESPRIPT_ADD_LEGEND
    PS_TO_PDF
} from '../../modules/local/introns_cdd_espript'


workflow CURRENT_ANALYSIS {
    take:
    samplesheet_path
    sample_rows
    queriesheet_path
    asg_repo_url
    annotation_priority
    blast_fields
    max_gene_results
    reference_species
    trimal_resoverlap
    trimal_seqoverlap
    taxdump_path
    colors_path
    gene_painter_dir
    espript_path
    enable_taxonomy
    enable_genepainter
    enable_cdd
    enable_espript

    main:
    assert !enable_genepainter || enable_taxonomy : 'enable_genepainter requires enable_taxonomy'
    assert !enable_espript || enable_genepainter : 'enable_espript requires enable_genepainter'

    VALIDATE_QUERY_SHEET(samplesheet_path, queriesheet_path)
    MATERIALISE_QUERIES(queriesheet_path)
    harmonised = HARMONISE_SPONGE_DATA(samplesheet_path, sample_rows, asg_repo_url, annotation_priority)
    semiglobal = null
    rendered_taxonomy = null
    lineages = null
    genepainter = null
    intron_tables = null
    cdd_joined = null
    espript_pdf = null

    protein_fastas = harmonised.sample_assets.map { meta, genome, gff, faa, txfa, cds, sample_tsv, genes_tsv, transcripts_tsv, proteins_tsv, features_tsv ->
        faa
    }.collect()
    MERGE_FASTAS(protein_fastas)

    DIAMOND_MAKEDB(
        MERGE_FASTAS.out.fasta.map { fasta -> [[id: 'all_samples'], fasta] }
    )

    DIAMOND_BLASTP(
        MATERIALISE_QUERIES.out.fasta.map { fasta -> [[id: 'queries'], fasta] },
        DIAMOND_MAKEDB.out.db,
        6,
        blast_fields
    )

    protein_manifest = harmonised.manifests.map { manifest_dir -> manifest_dir.resolve('proteins.csv') }
    representatives = PROCESS_BLAST_HITS(
        DIAMOND_BLASTP.out.txt.map { meta, blast_report -> blast_report },
        protein_manifest,
        'select_representatives',
        blast_fields,
        max_gene_results
    )

    representative_ids = EXTRACT_TABLE_IDS(
        representatives.table.map { table -> [[id: 'representatives'], table] },
        'transcript_id',
        '',
        ''
    )

    SEQKIT_GREP(
        MERGE_FASTAS.out.fasta.map { fasta -> [[id: 'representatives'], fasta] },
        representative_ids.ids.map { meta, ids -> ids }
    )

    representative_fasta = SEQKIT_GREP.out.filter.map { meta, fasta -> fasta }
    representatives_with_query = ADD_QUERY_TO_REPRESENTATIVES(
        representative_fasta,
        representatives.table,
        MATERIALISE_QUERIES.out.fasta,
        MATERIALISE_QUERIES.out.table
    )

    if (reference_species && reference_species.trim()) {
        species_channel = channel
            .from(reference_species.split(','))
            .map { species -> species.trim() }
            .filter { species -> species }
        semiglobal = COMPUTE_SEMIGLOBAL(
            representatives_with_query.fasta,
            representatives_with_query.table,
            species_channel
        )
    }

    BUILD_GENEPAINTER_MAPPINGS(representatives.table)
    SPLIT_FASTA_BY_QUERY(representative_fasta, representatives.table)

    msa_inputs = SPLIT_FASTA_BY_QUERY.out.manifest
        .splitCsv(header: true, sep: '\t')
        .map { row -> [[id: row.gene_name], file(row.fasta)] }
    MUSCLE(msa_inputs)
    renamed_alignments = ADD_SPECIES_TO_FASTA_HEADERS(MUSCLE.out.aligned_fasta, BUILD_GENEPAINTER_MAPPINGS.out.rename_map)
    trimmed_alignments = TRIMAL_ALIGN(renamed_alignments.fasta, trimal_resoverlap, trimal_seqoverlap)

    if (enable_taxonomy) {
        taxonomy_dump = taxdump_path ? channel.value(file(taxdump_path)) : DOWNLOAD_TAXDUMP().out.taxdump
        lineages = TAXONOMY_GET_LINEAGES(taxonomy_dump, samplesheet_path)
        cladogram = TAXONOMY_BUILD_CLADOGRAM(lineages.lineages)
        rendered_taxonomy = TAXONOMY_RENDER_BY_CLASS(cladogram.newick, samplesheet_path)
    }

    if (enable_genepainter) {
        representative_gffs = EXTRACT_REPRESENTATIVE_GFF(
            harmonised.sample_assets.map { meta, genome, gff, faa, txfa, cds, sample_tsv, genes_tsv, transcripts_tsv, proteins_tsv, features_tsv ->
                [meta, gff]
            },
            representatives.table
        )
        split_gffs = SPLIT_AND_RENAME_GFF(representative_gffs.gff, BUILD_GENEPAINTER_MAPPINGS.out.rename_map)
        collected_gffs = COLLECT_TRANSCRIPT_GFFS(split_gffs.outdir.collect())
        genepainter = GENEPAINTER_RUN(
            trimmed_alignments.fasta,
            lineages.lineages,
            BUILD_GENEPAINTER_MAPPINGS.out.species_map,
            collected_gffs.outdir,
            gene_painter_dir
        )
        intron_tables = GENEPAINTER_TO_TSV(
            genepainter.out.map { meta, svg_a, svg_b, pdf, alignment, stdtxt -> [meta, alignment] },
            BUILD_GENEPAINTER_MAPPINGS.out.metadata_map
        )
    }

    if (enable_cdd || enable_espript) {
        cdd_hits = CDD_SEARCH(MATERIALISE_QUERIES.out.fasta, 'hits')
        cdd_feats = CDD_SEARCH(MATERIALISE_QUERIES.out.fasta, 'feats')
        cdd_joined = CDD_COLLECT(cdd_feats.tsv, cdd_hits.tsv)
    }

    if (enable_espript) {
        espript_prepared = ESPRIPT_PREPARE(
            genepainter.out.map { meta, svg_a, svg_b, pdf, alignment, stdtxt -> [meta, alignment] },
            intron_tables.tsv.map { meta, table -> table },
            cdd_joined.tsv,
            MATERIALISE_QUERIES.out.table,
            colors_path
        )
        espript_ps = ESPRIPT_RUN(espript_prepared.out.map { meta, aln, inp, legend -> [meta, aln, inp] }, espript_path)
        espript_legend = ESPRIPT_ADD_LEGEND(
            espript_ps.ps,
            espript_prepared.out.map { meta, aln, inp, legend -> legend },
            colors_path
        )
        espript_pdf = PS_TO_PDF(espript_legend.ps)
    }

    emit:
    harmonised = harmonised.manifests
    representatives = representatives.table
    representatives_with_query = representatives_with_query.table
    semiglobal = semiglobal ? semiglobal.table : channel.empty()
    taxonomy_pdf = rendered_taxonomy ? rendered_taxonomy.pdf : channel.empty()
    intron_pdfs = genepainter ? genepainter.out.map { meta, svg_a, svg_b, pdf, alignment, stdtxt -> pdf } : channel.empty()
    espript_pdfs = espript_pdf ? espript_pdf.pdf : channel.empty()
}
