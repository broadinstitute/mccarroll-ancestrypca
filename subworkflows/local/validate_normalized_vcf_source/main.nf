include { INSPECT_VCF_INDEX_PAIR } from '../../../modules/local/inspect_vcf_index_pair/main'

workflow VALIDATE_NORMALIZED_VCF_SOURCE {
    take:
    normalized_tuples
    requested_list

    main:
    INSPECT_VCF_INDEX_PAIR(normalized_tuples)

    // Input: normalized tuples [meta, path(vcf), path(tbi)] joined with inspection outputs.
    // Emits: maps [meta, vcf, tbi, inspection] for validation-friendly access to normalized artifacts.
    ch_inspected_normalized = normalized_tuples
        .join(INSPECT_VCF_INDEX_PAIR.out.inspection)
        .map { meta, vcf, tbi, inspectionFile ->
            [meta: meta, vcf: vcf, tbi: tbi, inspection: inspectionFile]
        }

    // Input: all inspected normalized tuples plus the requested contig list.
    // Emits: one keyed validation tuple ['validation', List<inspectedTupleMap>, List<String>] for whole-workflow checks.
    ch_validation_input = ch_inspected_normalized
        .collect()
        .map { inspectedTuples -> ['validation', inspectedTuples ?: []] }
        .join(requested_list.map { requestedContigs -> ['validation', requestedContigs ?: []] })

    // Input: one keyed validation tuple containing inspected normalized outputs and requested contigs.
    // Emits: validated normalized tuples [meta, path(vcf), path(tbi)] in requested contig order.
    ch_validated_normalized = ch_validation_input
        .flatMap { _key, inspectedTuples, requestedContigs ->
            validateNormalizedTuples(inspectedTuples ?: [], requestedContigs ?: [])
        }

    emit:
    normalized_tuples = ch_validated_normalized
    inspection        = INSPECT_VCF_INDEX_PAIR.out.inspection
    versions          = INSPECT_VCF_INDEX_PAIR.out.versions
}

def validateNormalizedTuples(inspectedTuples, requestedContigs) {
    def requestedContigSet = requestedContigs as Set
    def problems = []
    def candidateNormalizedTuples = []
    def observedContigs = [] as Set

    inspectedTuples.each { tuple ->
        def meta = tuple.meta
        def vcf = tuple.vcf
        def tbi = tuple.tbi
        def inspectionFile = tuple.inspection
        def inspectionRows = parseInspectionRows(inspectionFile)
        def errorRows = inspectionRows.findAll { row -> row.status != 'OK' }
        def okContigRows = inspectionRows.findAll { row -> row.status == 'OK' && row.contig }

        if (errorRows) {
            def errorMessages = errorRows.collect { row -> row.message ?: 'unknown bcftools index failure' }
            problems << "Inspection failed for '${vcf.name}': ${errorMessages.join('; ')}"
            return
        }

        if (okContigRows.size() != 1) {
            def rowObservedContigs = okContigRows.collect { row -> row.contig }
            problems << "Expected normalized VCF '${vcf.name}' to contain exactly one contig, observed ${okContigRows.size()} (${rowObservedContigs})"
            return
        }

        def detectedContig = okContigRows[0].contig
        observedContigs << detectedContig

        if (meta.contig != detectedContig) {
            problems << "Expected normalized VCF '${vcf.name}' to contain contig '${meta.contig}', observed '${detectedContig}'"
            return
        }

        if (requestedContigSet.contains(detectedContig)) {
            candidateNormalizedTuples << [meta, vcf, tbi]
        }
    }

    requestedContigs.each { requestedContig ->
        def matchingTuples = candidateNormalizedTuples.findAll { tuple -> tuple[0].contig == requestedContig }

        if (!matchingTuples) {
            problems << "Missing normalized VCF for requested contig '${requestedContig}'"
        }

        if (matchingTuples.size() > 1) {
            def duplicateFiles = matchingTuples.collect { tuple -> tuple[1].name }
            problems << "Duplicate normalized VCFs for requested contig '${requestedContig}': ${duplicateFiles}"
        }
    }

    if (problems) {
        def requestedSummary = requestedContigs ? requestedContigs.join(', ') : '<none>'
        def observedSummary = observedContigs ? observedContigs.toList().sort().join(', ') : '<none>'
        def diagnosticMessage = """Normalized VCF validation failed.
Requested contigs: ${requestedSummary}
Observed normalized contigs: ${observedSummary}
Problems:
- ${problems.join('\n- ')}
Hint: ensure --requested_contigs_file only lists contigs present in every source manifest/input pair.""".stripIndent()

        log.error(diagnosticMessage)
        error(diagnosticMessage)
    }

    requestedContigs.collectMany { requestedContig ->
        candidateNormalizedTuples.findAll { tuple -> tuple[0].contig == requestedContig }
    }
}

def parseInspectionRows(inspectionFile) {
    inspectionFile.text
        .readLines()
        .drop(1)
        .collect { row -> row.split('\t', -1) }
        .collect { columns ->
            [
                source_id   : columns[0],
                source      : columns[1],
                vcf         : columns[2],
                index       : columns[3],
                status      : columns[4],
                message     : columns[5],
                contig      : columns[6],
                start       : columns[7],
                end         : columns[8],
                record_count: columns[9]
            ]
        }
}