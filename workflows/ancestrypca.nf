/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { NORMALIZE_VCF_SOURCE as NORMALIZE_VCF_SOURCE_A } from '../subworkflows/local/normalize_vcf_source/main'
include { NORMALIZE_VCF_SOURCE as NORMALIZE_VCF_SOURCE_B } from '../subworkflows/local/normalize_vcf_source/main'
include { CLEAN_SINGLE_SOURCE_VCF as CLEAN_SINGLE_SOURCE_VCF_A } from '../subworkflows/local/clean_single_source_vcf/main'
include { CLEAN_SINGLE_SOURCE_VCF as CLEAN_SINGLE_SOURCE_VCF_B } from '../subworkflows/local/clean_single_source_vcf/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow ANCESTRYPCA {

    take:
    ch_source_manifest_rows // channel: manifest rows read in from --input
    requested_contigs_file  // path: requested contigs file applied to all sources
    main:

    ch_versions = channel.empty()

    //
    // STAGE: Prepare a single-source normalization request from manifest rows.
    // The manifest contract is one row per explicit VCF/index pair with:
    //   - source
    //   - vcf
    //   - tbi
    // The requested contig file is a separate pipeline-level input.
    //
    ch_normalization_manifest_rows = ch_source_manifest_rows
        .map { row -> validateSourceManifestRow(row) }
        .collect()
        .map { rows -> validateTwoSourceManifest(rows) }
    ch_requested_contigs_file = Channel.value(file(requested_contigs_file))
    ch_reference_fasta = Channel.value([[id: 'reference'], file(params.fasta)])

    ch_source_a_pairs = ch_normalization_manifest_rows
        .flatMap { manifest ->
            manifest.rows.findAll { row -> row.source == manifest.source_order[0] }
        }
        .map { row ->
            [
                [id: row.source, source: row.source],
                file(row.vcf),
                file(row.tbi)
            ]
        }
    ch_source_b_pairs = ch_normalization_manifest_rows
        .flatMap { manifest ->
            manifest.rows.findAll { row -> row.source == manifest.source_order[1] }
        }
        .map { row ->
            [
                [id: row.source, source: row.source],
                file(row.vcf),
                file(row.tbi)
            ]
        }

    NORMALIZE_VCF_SOURCE_A(
        ch_source_a_pairs,
        ch_requested_contigs_file
    )
    NORMALIZE_VCF_SOURCE_B(
        ch_source_b_pairs,
        ch_requested_contigs_file
    )

    CLEAN_SINGLE_SOURCE_VCF_A(
        NORMALIZE_VCF_SOURCE_A.out.normalized_tuples,
        ch_reference_fasta
    )
    CLEAN_SINGLE_SOURCE_VCF_B(
        NORMALIZE_VCF_SOURCE_B.out.normalized_tuples,
        ch_reference_fasta
    )

    ch_cleaned_source_tuples = CLEAN_SINGLE_SOURCE_VCF_A.out.cleaned_tuples
        .mix(CLEAN_SINGLE_SOURCE_VCF_B.out.cleaned_tuples)
    ch_versions = ch_versions
        .mix(NORMALIZE_VCF_SOURCE_A.out.versions)
        .mix(NORMALIZE_VCF_SOURCE_B.out.versions)
        .mix(CLEAN_SINGLE_SOURCE_VCF_A.out.versions)
        .mix(CLEAN_SINGLE_SOURCE_VCF_B.out.versions)

    //
    // Collate and save software versions
    //
    def topic_versions = Channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name:  'ancestrypca_software_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }


    emit:
    cleaned_tuples    = ch_cleaned_source_tuples // channel: [ val(meta), path(bcf), path(csi) ]
    versions          = ch_collated_versions      // channel: [ path(ancestrypca_software_versions.yml) ]

}

def validateSourceManifestRow(row) {
    if (!(row instanceof Map)) {
        error("ANCESTRYPCA expects manifest rows with keys source, vcf, and tbi.")
    }

    def missingKeys = ['source', 'vcf', 'tbi'].findAll { key ->
        !row[key]
    }

    if (missingKeys) {
        error("Manifest row for source '${row.source ?: 'unknown'}' is missing required keys: ${missingKeys.join(', ')}")
    }

    row
}

def validateTwoSourceManifest(rows) {
    if (!rows) {
        error('ANCESTRYPCA received an empty source manifest after parsing.')
    }

    def sourceOrder = rows.collect { row -> row.source }.unique().sort()
    if (sourceOrder.size() != 2) {
        error("ANCESTRYPCA expects exactly two sources, observed ${sourceOrder.size()} (${sourceOrder.join(', ')})")
    }

    [rows: rows, source_order: sourceOrder]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
