include {
    VALIDATE_SAMPLE_SHEET
    FETCH_ASG_ANNOTATIONS
    DOWNLOAD_ASG_GENOME
    PROCESS_ASG_SAMPLE
    DOWNLOAD_REFSEQ_SAMPLE
    NORMALISE_REFSEQ_SAMPLE
    PREPARE_LOCAL_SAMPLE
    GFFREAD_EXTRACT
    BUILD_SAMPLE_TABLES
    AGGREGATE_HARMONISATION_MANIFESTS
} from '../../modules/local/harmonisation'


def sampleMeta(row) {
    return [
        id        : row.sample_id,
        sample_id : row.sample_id,
        species   : row.species,
        tax_class : row.tax_class,
        source    : row.source
    ]
}


workflow HARMONISE_SPONGE_DATA {
    take:
    samplesheet_path
    sample_rows
    asg_repo_url
    annotation_priority

    main:
    VALIDATE_SAMPLE_SHEET(samplesheet_path)

    asg_rows = sample_rows.filter { it.source == 'ASG' }
    refseq_rows = sample_rows.filter { it.source == 'RefSeq' }
    local_rows = sample_rows.filter { it.source == 'local' }

    asg_repo = FETCH_ASG_ANNOTATIONS(asg_repo_url)
    asg_genomes = DOWNLOAD_ASG_GENOME(
        asg_rows.map { row ->
            [sampleMeta(row), row.asg_download_id ?: row.asg_sample_id]
        }
    )
    asg_samples = PROCESS_ASG_SAMPLE(asg_genomes.genome, asg_repo.repo, annotation_priority)

    refseq_raw = DOWNLOAD_REFSEQ_SAMPLE(
        refseq_rows.map { row ->
            [sampleMeta(row), row.refseq_accession]
        }
    )
    refseq_samples = NORMALISE_REFSEQ_SAMPLE(refseq_raw.raw)

    local_samples = PREPARE_LOCAL_SAMPLE(
        local_rows.map { row ->
            [sampleMeta(row), file(row.genome_fasta), file(row.gff), file(row.protein_fasta)]
        }
    )

    normalized_samples = asg_samples.sample
        .mix(refseq_samples.sample)
        .mix(local_samples.sample)

    extracted_sequences = GFFREAD_EXTRACT(normalized_samples)
    harmonised_samples = BUILD_SAMPLE_TABLES(extracted_sequences.sample)

    sample_table_paths = harmonised_samples.sample.map { meta, sample_tsv, genes_tsv, transcripts_tsv, proteins_tsv, features_tsv, genome, gff, faa, txfa, cds ->
        sample_tsv
    }.collect()
    gene_table_paths = harmonised_samples.sample.map { meta, sample_tsv, genes_tsv, transcripts_tsv, proteins_tsv, features_tsv, genome, gff, faa, txfa, cds ->
        genes_tsv
    }.collect()
    transcript_table_paths = harmonised_samples.sample.map { meta, sample_tsv, genes_tsv, transcripts_tsv, proteins_tsv, features_tsv, genome, gff, faa, txfa, cds ->
        transcripts_tsv
    }.collect()
    protein_table_paths = harmonised_samples.sample.map { meta, sample_tsv, genes_tsv, transcripts_tsv, proteins_tsv, features_tsv, genome, gff, faa, txfa, cds ->
        proteins_tsv
    }.collect()
    feature_table_paths = harmonised_samples.sample.map { meta, sample_tsv, genes_tsv, transcripts_tsv, proteins_tsv, features_tsv, genome, gff, faa, txfa, cds ->
        features_tsv
    }.collect()

    manifests = AGGREGATE_HARMONISATION_MANIFESTS(
        sample_table_paths,
        gene_table_paths,
        transcript_table_paths,
        protein_table_paths,
        feature_table_paths
    )

    sample_assets = harmonised_samples.sample.map { meta, sample_tsv, genes_tsv, transcripts_tsv, proteins_tsv, features_tsv, genome, gff, faa, txfa, cds ->
        [meta, genome, gff, faa, txfa, cds, sample_tsv, genes_tsv, transcripts_tsv, proteins_tsv, features_tsv]
    }

    emit:
    sample_assets = sample_assets
    manifests = manifests.manifests
}
