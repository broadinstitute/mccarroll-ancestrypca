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
include { MERGE_COMMON_VARIANTS_PER_CONTIG } from '../subworkflows/local/merge_common_variants_per_contig/main'
include { CONCAT_COMMON_VARIANTS } from '../subworkflows/local/concat_common_variants/main'
include { CONVERT_COMMON_VCF_TO_PLINK } from '../subworkflows/local/convert_common_vcf_to_plink/main'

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

    // Input: none.
    // Emits: empty versions channel that is progressively mixed with per-step version tuples/files.
    ch_versions = channel.empty()

    //
    // STAGE: Prepare a single-source normalization request from manifest rows.
    // The manifest contract is one row per explicit VCF/index pair with:
    //   - source
    //   - vcf
    //   - tbi
    // The requested contig file is a separate pipeline-level input.
    //
    // Input: manifest row channel, one item per source/file pair as [source, vcf, tbi]-like map fields.
    // Emits: one manifest summary map [rows: List<Map>, source_order: List<String>] for exactly two sources.
    ch_normalization_manifest_rows = ch_source_manifest_rows
        .map { row -> validateSourceManifestRow(row) }
        .collect()
        .map { rows -> validateTwoSourceManifest(rows) }

    // Input: workflow path argument to the requested contigs file.
    // Emits: value channel containing one path(requested_contigs_file).
    ch_requested_contigs_file = channel.value(file(requested_contigs_file))

    // Input: params.ignore_requested_contig_order_validation boolean.
    // Emits: value channel containing one boolean controlling concat contig-order validation strictness.
    ch_ignore_requested_contig_order_validation = channel.value(params.ignore_requested_contig_order_validation)

    // Input: optional pipeline params split_x_start and split_x_end.
    // Emits: value channels containing resolved PLINK split-X coordinates after applying workflow-local defaults.
    ch_split_x_start = channel.value(resolveSplitXCoordinate(params.split_x_start, 2781479, 'split_x_start'))
    ch_split_x_end = channel.value(resolveSplitXCoordinate(params.split_x_end, 155701383, 'split_x_end'))

    // Input: params.fasta path.
    // Emits: value channel containing one tuple [meta, fasta] shaped as [[id: 'reference'], path(fasta)].
    ch_reference_fasta = channel.value([[id: 'reference'], file(params.fasta)])

    // Input: manifest summary map with all rows and sorted source order.
    // Emits: one tuple per source A manifest row shaped as [meta, path(vcf), path(tbi)] where meta.id == meta.source.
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

    // Input: manifest summary map with all rows and sorted source order.
    // Emits: one tuple per source B manifest row shaped as [meta, path(vcf), path(tbi)] where meta.id == meta.source.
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

    // Input: cleaned tuple channels from source A and source B subworkflows.
    // Emits: mixed per-contig cleaned tuples shaped as [meta, path(cleaned_variants), path(index)].
    ch_cleaned_source_tuples = CLEAN_SINGLE_SOURCE_VCF_A.out.cleaned_tuples
        .mix(CLEAN_SINGLE_SOURCE_VCF_B.out.cleaned_tuples)

    MERGE_COMMON_VARIANTS_PER_CONTIG(
        CLEAN_SINGLE_SOURCE_VCF_A.out.cleaned_tuples,
        CLEAN_SINGLE_SOURCE_VCF_B.out.cleaned_tuples
    )

    CONCAT_COMMON_VARIANTS(
        MERGE_COMMON_VARIANTS_PER_CONTIG.out.common_indexed_tuples,
        ch_requested_contigs_file,
        ch_ignore_requested_contig_order_validation
    )

    // Input: one concatenated cohort VCF tuple [meta, path(common_all_contigs.vcf.gz)].
    // Input: workflow-provided split-X coordinates plus one concatenated cohort VCF tuple [meta, path(common_all_contigs.vcf.gz)].
    // Emits: one PLINK dataset tuple [meta, path(bed), path(bim), path(fam)] for downstream QC and PCA leaves.
    CONVERT_COMMON_VCF_TO_PLINK(
        CONCAT_COMMON_VARIANTS.out.vcf,
        ch_split_x_start,
        ch_split_x_end
    )

    // Input: version channels emitted by normalization and cleanup subworkflows.
    // Emits: one mixed versions channel containing version tuples/files from all executed leaves.
    ch_versions = ch_versions
        .mix(NORMALIZE_VCF_SOURCE_A.out.versions)
        .mix(NORMALIZE_VCF_SOURCE_B.out.versions)
        .mix(CLEAN_SINGLE_SOURCE_VCF_A.out.versions)
        .mix(CLEAN_SINGLE_SOURCE_VCF_B.out.versions)
        .mix(MERGE_COMMON_VARIANTS_PER_CONTIG.out.versions)
        .mix(CONCAT_COMMON_VARIANTS.out.versions)
        .mix(CONVERT_COMMON_VCF_TO_PLINK.out.versions)

    //
    // Collate and save software versions
    //
    // Input: topic-based versions stream containing either path(version_file) or [process, tool, version] tuples.
    // Emits: branched channels topic_versions.versions_file => path(version_file), topic_versions.versions_tuple => [process, tool, version].
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    // Input: topic_versions.versions_tuple channel with [process, tool, version] items.
    // Emits: one formatted string per process block shaped as "PROCESS:\n  tool: version".
    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    // Input: mixed version files plus formatted per-process version strings.
    // Emits: one collated path(ancestrypca_software_versions.yml) in params.outdir/pipeline_info.
    softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name:  'ancestrypca_software_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }


    emit:
    cleaned_tuples          = ch_cleaned_source_tuples              // channel: [ val(meta), path(bcf), path(csi) ]
    common_tuples           = MERGE_COMMON_VARIANTS_PER_CONTIG.out.common_tuples // channel: [ val(meta), path(common_vcf.gz) ]
    concatenated_common_vcf = CONCAT_COMMON_VARIANTS.out.vcf        // channel: [ val(meta), path(common_all_contigs.vcf.gz) ]
    plink_tuples            = CONVERT_COMMON_VCF_TO_PLINK.out.plink_tuples // channel: [ val(meta), path(bed), path(bim), path(fam) ]
    versions                = ch_collated_versions                  // channel: [ path(ancestrypca_software_versions.yml) ]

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

def resolveSplitXCoordinate(rawValue, defaultValue, paramName) {
    def value = rawValue == null ? defaultValue : rawValue

    if (!(value instanceof Number) && !(value instanceof String)) {
        error("ANCESTRYPCA expects --${paramName} to be an integer coordinate. Observed ${value}")
    }

    def parsedValue = value as Integer
    if (parsedValue < 1) {
        error("ANCESTRYPCA expects --${paramName} to be a positive integer coordinate. Observed ${parsedValue}")
    }

    parsedValue
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
