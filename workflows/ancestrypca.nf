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
include { PLINK_MARKER_QC } from '../subworkflows/local/plink_marker_qc/main'
include { PLINK_SEX_IMPUTATION } from '../subworkflows/local/plink_sex_imputation/main'
include { PLINK_PCA_ANCESTRY } from '../subworkflows/local/plink_pca/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow ANCESTRYPCA {

    take:
    ch_source_manifest_rows // channel: manifest rows read in from --input
    requested_contigs_file  // path: requested contigs file applied to all sources
    workflow_output_dir     // string: resolved Nextflow output directory for workflow-owned artifacts
    main:

    // Input: none.
    // Emits: empty versions channel that is progressively mixed with per-step version tuples/files.
    ch_versions = channel.empty()

    //
    // STAGE: Prepare a single-source normalization request from manifest rows.
    // The manifest contract is one row per explicit variant/index pair with:
    //   - source
    //   - vcf (historical column name; accepts VCF or BCF)
    //   - tbi (historical column name; accepts TBI or CSI when supported by the variant file)
    // The requested contig file is a separate pipeline-level input.
    //
    // Input: manifest row channel, one item per source/file pair as [source, vcf, tbi]-like map fields.
    // Emits: one manifest summary map [rows: List<Map>, source_order: List<String>] for exactly two sources.
    ch_normalization_manifest_rows = ch_source_manifest_rows
        .map { row -> validateSourceManifestRow(row) }
        .collect()
        .map { rows -> validateTwoSourceManifest(rows) }

    // Input: workflow path argument to the requested contigs file.
    // Emits: one resolved path(requested_contigs_file) for subworkflows that parse the file directly.
    resolved_requested_contigs_file = resolveRequiredWorkflowFile(requested_contigs_file, 'requested_contigs_file')

    // Input: resolved requested contigs path.
    // Emits: value channel containing one path(requested_contigs_file) for workflows that expect a channel input.
    ch_requested_contigs_file = channel.value(resolved_requested_contigs_file)

    // Input: params.ignore_requested_contig_order_validation boolean.
    // Emits: value channel containing one boolean controlling concat contig-order validation strictness.
    ch_ignore_requested_contig_order_validation = channel.value(params.ignore_requested_contig_order_validation)

    // Input: params.ld_bed path.
    // Emits: value channel containing one path(long_range_ld_regions.bed) for marker QC.
    ch_ld_bed = channel.value(resolveRequiredWorkflowFile(params.ld_bed, 'ld_bed'))

    // Input: optional pipeline params lmiss and hwe_pval.
    // Emits: value channels containing resolved numeric PLINK marker-QC thresholds.
    ch_lmiss = channel.value(resolvePositiveNumericParam(params.lmiss, 0.02d, 'lmiss'))
    ch_hwe_pval = channel.value(resolvePositiveNumericParam(params.hwe_pval, 1e-6d, 'hwe_pval'))

    // Input: optional pipeline params split_x_start and split_x_end.
    // Emits: value channels containing resolved PLINK split-X coordinates after applying workflow-local defaults.
    ch_split_x_start = channel.value(resolveSplitXCoordinate(params.split_x_start, 2781479, 'split_x_start'))
    ch_split_x_end = channel.value(resolveSplitXCoordinate(params.split_x_end, 155701383, 'split_x_end'))

    // Input: workflow-level sex-imputation thresholds and association cutoff.
    // Emits: value channels containing scalar parameters for downstream sex filtering.
    ch_sex_impute_female_max = channel.value(params.sex_impute_female_max)
    ch_sex_impute_male_min = channel.value(params.sex_impute_male_min)
    ch_sex_assoc_p = channel.value(params.sex_assoc_p)

    // Input: optional workflow parameter controlling the number of ancestry PCs to compute.
    // Emits: value channel containing the resolved positive integer PC count.
    ch_pca_components = channel.value(resolvePositiveIntegerParam(params.pca_components, 20, 'pca_components'))

    // Input: params.fasta path.
    // Emits: value channel containing one tuple [meta, fasta] shaped as [[id: 'reference'], path(fasta)].
    ch_reference_fasta = channel.value([[id: 'reference'], file(params.fasta)])

    // Input: manifest summary map with all rows and sorted source order.
    // Emits: one tuple per source A manifest row shaped as [meta, path(variant_file), path(index_file)] where meta.id == meta.source.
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
    // Emits: one tuple per source B manifest row shaped as [meta, path(variant_file), path(index_file)] where meta.id == meta.source.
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
        resolved_requested_contigs_file
    )
    NORMALIZE_VCF_SOURCE_B(
        ch_source_b_pairs,
        resolved_requested_contigs_file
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

    // Input: one PLINK trio [meta, path(bed), path(bim), path(fam)], one long-range LD BED path, and workflow-level QC thresholds.
    // Emits: one qc-pruned PLINK trio plus per-filter exclusion artifacts for downstream sex-imputation and PCA leaves.
    PLINK_MARKER_QC(
        CONVERT_COMMON_VCF_TO_PLINK.out.plink_tuples,
        ch_ld_bed,
        ch_lmiss,
        ch_hwe_pval
    )

    // Input: marker-QC-pruned PLINK tuples plus workflow-level sex thresholds and association cutoff.
    // Emits: sex-imputed PLINK tuples, confident/ambiguous donor artifacts, association output, and sex-marker exclusions.
    PLINK_SEX_IMPUTATION(
        PLINK_MARKER_QC.out.qc_pruned_tuples,
        ch_sex_impute_female_max,
        ch_sex_impute_male_min,
        ch_sex_assoc_p
    )

    // Input: sex-imputed PLINK tuples, final sex-associated marker exclusions, and workflow-level PCA component count.
    // Emits: PCA eigenvectors, eigenvalues, logs, and joined result tuples for downstream ancestry plotting.
    PLINK_PCA_ANCESTRY(
        PLINK_SEX_IMPUTATION.out.sex_imputed_tuples,
        PLINK_SEX_IMPUTATION.out.sex_ex,
        ch_pca_components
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
        .mix(PLINK_MARKER_QC.out.versions)
        .mix(PLINK_SEX_IMPUTATION.out.versions)
        .mix(PLINK_PCA_ANCESTRY.out.versions)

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
    // Emits: one collated path(ancestrypca_software_versions.yml) in the resolved pipeline output directory.
    softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${workflow_output_dir}/pipeline_info",
            name:  'ancestrypca_software_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }


    emit:
    cleaned_tuples          = ch_cleaned_source_tuples              // channel: [ val(meta), path(bcf), path(csi) ]
    common_tuples           = MERGE_COMMON_VARIANTS_PER_CONTIG.out.common_tuples // channel: [ val(meta), path(common_vcf.gz) ]
    concatenated_common_vcf = CONCAT_COMMON_VARIANTS.out.vcf        // channel: [ val(meta), path(common_all_contigs.vcf.gz) ]
    plink_tuples            = CONVERT_COMMON_VCF_TO_PLINK.out.plink_tuples // channel: [ val(meta), path(bed), path(bim), path(fam) ]
    qc_pruned_tuples        = PLINK_MARKER_QC.out.qc_pruned_tuples  // channel: [ val(meta), path(bed), path(bim), path(fam) ]
    plink_qc_exclusions     = PLINK_MARKER_QC.out.ex                // channel: [ val(meta), path(ex) ]
    sex_imputed_tuples      = PLINK_SEX_IMPUTATION.out.sex_imputed_tuples // channel: [ val(meta), path(bed), path(bim), path(fam) ]
    sexcheck               = PLINK_SEX_IMPUTATION.out.sexcheck     // channel: [ val(meta), path(sexcheck) ]
    sex_confident_keep      = PLINK_SEX_IMPUTATION.out.sex_confident_keep // channel: [ val(meta), path(keep) ]
    sex_ambiguous_samples   = PLINK_SEX_IMPUTATION.out.sex_ambiguous_samples // channel: [ val(meta), path(samples) ]
    sex_assoc_fisher        = PLINK_SEX_IMPUTATION.out.assoc_fisher // channel: [ val(meta), path(assoc.fisher) ]
    sex_ex                  = PLINK_SEX_IMPUTATION.out.sex_ex       // channel: [ val(meta), path(sex.ex) ]
    pca_eigenvec            = PLINK_PCA_ANCESTRY.out.eigenvec       // channel: [ val(meta), path(eigenvec) ]
    pca_eigenval            = PLINK_PCA_ANCESTRY.out.eigenval       // channel: [ val(meta), path(eigenval) ]
    pca_log                 = PLINK_PCA_ANCESTRY.out.logfile        // channel: [ val(meta), path(log) ]
    pca_tuples              = PLINK_PCA_ANCESTRY.out.pca_tuples     // channel: [ val(meta), path(eigenvec), path(eigenval), path(log) ]
    versions                = ch_collated_versions                  // channel: [ path(ancestrypca_software_versions.yml) ]

}

def validateSourceManifestRow(row) {
    if (!(row instanceof Map)) {
        error("""ANCESTRYPCA expects each manifest row to be a map with keys source, vcf, and tbi.
Observed row type: ${row?.getClass()?.simpleName ?: 'null'}
Observed row value: ${row}
Hint: ensure --input points to a valid CSV manifest with columns source,vcf,tbi.""".stripIndent())
    }

    def missingKeys = ['source', 'vcf', 'tbi'].findAll { key ->
        !row[key]
    }

    if (missingKeys) {
        def presentKeys = row.keySet().toList().sort().join(', ')
        error("""ANCESTRYPCA manifest row validation failed.
Source: ${row.source ?: 'unknown'}
Missing required values: ${missingKeys.join(', ')}
Present keys: ${presentKeys ?: '<none>'}
Observed row: ${row}
Hint: each manifest row must include non-empty values for source, vcf, and tbi.""".stripIndent())
    }

    row
}

def validateTwoSourceManifest(rows) {
    if (!rows) {
        error("""ANCESTRYPCA received an empty source manifest after parsing.
Hint: verify that --input points to a readable CSV file with at least one data row and columns source,vcf,tbi.""".stripIndent())
    }

    def sourceCounts = rows.countBy { row -> row.source ?: '<missing>' }
    def sourceOrder = sourceCounts.keySet().findAll { source -> source != '<missing>' }.toList().sort()
    if (sourceOrder.size() != 2) {
        def sourceSummary = sourceCounts.keySet().toList().sort().collect { source ->
            "${source}: ${sourceCounts[source]} row(s)"
        }.join(', ')
        error("""ANCESTRYPCA expects exactly two sources in the input manifest.
Observed sources: ${sourceSummary}
Observed unique source count: ${sourceOrder.size()}
Hint: this workflow compares two cohorts only. Ensure --input contains exactly two source values, with one or more rows for each source.""".stripIndent())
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

def resolveRequiredWorkflowFile(rawValue, paramName) {
    if (!rawValue) {
        error("ANCESTRYPCA requires --${paramName} to be provided.")
    }

    def resolvedFile = file(rawValue)
    if (!resolvedFile.exists()) {
        error("""ANCESTRYPCA could not find the file provided for --${paramName}.
Provided value: ${rawValue}
Resolved path: ${resolvedFile}
Hint: verify the path exists and is readable from the machine running Nextflow.""".stripIndent())
    }

    resolvedFile
}

def resolvePositiveIntegerParam(rawValue, defaultValue, paramName) {
    def value = rawValue == null ? defaultValue : rawValue

    if (!(value instanceof Number) && !(value instanceof String)) {
        error("ANCESTRYPCA expects --${paramName} to be a positive integer. Observed ${value}")
    }

    def parsedValue = value as Integer
    if (parsedValue < 1) {
        error("ANCESTRYPCA expects --${paramName} to be a positive integer. Observed ${parsedValue}")
    }

    parsedValue
}

def resolvePositiveNumericParam(rawValue, defaultValue, paramName) {
    def value = rawValue == null ? defaultValue : rawValue

    if (!(value instanceof Number) && !(value instanceof String)) {
        error("ANCESTRYPCA expects --${paramName} to be numeric. Observed ${value}")
    }

    def parsedValue = value as Double
    if (parsedValue <= 0d) {
        error("ANCESTRYPCA expects --${paramName} to be positive. Observed ${parsedValue}")
    }

    parsedValue
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
