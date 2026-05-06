include { BCFTOOLS_CONCAT_ORDERED as BCFTOOLS_CONCAT_COMMON_VARIANTS } from '../../../modules/local/bcftools_concat_ordered/main'

workflow CONCAT_COMMON_VARIANTS {
    take:
    common_indexed_tuples
    requested_contigs_file
    ignore_requested_contig_order_validation

    main:
    // Input: requested contigs file path.
    // Emits: one parsed order request [requested_list: List<String>, requested_keys: List<String>, requested_by_key: Map<String, String>].
    ch_requested_contig_order = requested_contigs_file
        .map { filePath -> parseRequestedContigOrder(filePath) }

    // Input: per-contig common tuples [meta, path(common_vcf.gz), path(index)], parsed requested contig order, and strictness flag.
    // Emits: one concat request tuple [concat_meta, List<path(vcf.gz)>, List<path(tbi)>] sorted using the user-supplied requested contig order.
    ch_concat_request = common_indexed_tuples
        .collect(flat: false)
        .map { tuples -> ['concat', tuples ?: []] }
        .join(ch_requested_contig_order.map { requestedOrder -> ['concat', requestedOrder] })
        .join(ignore_requested_contig_order_validation.map { ignoreValidation -> ['concat', ignoreValidation] })
        .map { _key, tuples, requestedOrder, ignoreValidation ->
            buildConcatRequest(tuples ?: [], requestedOrder, ignoreValidation)
        }

    BCFTOOLS_CONCAT_COMMON_VARIANTS(ch_concat_request)

    // Input: version channel from the ordered bcftools concat module.
    // Emits: one mixed versions channel for the whole-contig concat slice.
    ch_versions = BCFTOOLS_CONCAT_COMMON_VARIANTS.out.versions_bcftools

    emit:
    vcf      = BCFTOOLS_CONCAT_COMMON_VARIANTS.out.vcf
    versions = ch_versions
}

def buildConcatRequest(commonIndexedTuples, requestedOrder, ignoreRequestedContigOrderValidation) {
    if (!commonIndexedTuples) {
        error("""CONCAT_COMMON_VARIANTS requires at least one common indexed tuple.
Hint: verify that upstream source comparison produced at least one shared contig and that the requested contig file matches the available data.""".stripIndent())
    }

    def tuplesByContigKey = [:]
    commonIndexedTuples.each { tuple ->
        if (!(tuple instanceof List) || tuple.size() < 3) {
            error('CONCAT_COMMON_VARIANTS expects tuples shaped as [meta, common_vcf, index].')
        }

        def meta = tuple[0]
        if (!(meta instanceof Map)) {
            error('CONCAT_COMMON_VARIANTS expects tuple metadata to be a map.')
        }

        if (!meta.contig) {
            def metaSummary = meta.keySet().toList().sort().join(', ')
            error("""CONCAT_COMMON_VARIANTS expects metadata with a non-empty contig field.
Observed metadata keys: ${metaSummary ?: '<none>'}
Observed metadata: ${meta}
Hint: this usually indicates an upstream tuple-shape or metadata propagation problem before concat.""".stripIndent())
        }

        def contigKey = normalizeContigKey(meta.contig)

        if (tuplesByContigKey.containsKey(contigKey)) {
            error("CONCAT_COMMON_VARIANTS received multiple common tuples for contig '${meta.contig}'.")
        }

        tuplesByContigKey[contigKey] = [tuple: tuple, original_contig: meta.contig]
    }

    def requestedKeys = requestedOrder.requested_keys
    def observedKeys = tuplesByContigKey.keySet() as Set
    def missingRequestedKeys = observedKeys - (requestedKeys as Set)

    if (missingRequestedKeys && !ignoreRequestedContigOrderValidation) {
        def missingObservedLabels = missingRequestedKeys.collect { key -> tuplesByContigKey[key].original_contig }.sort()
        def requestedLabels = requestedOrder.requested_list.join(', ')
        def observedLabels = tuplesByContigKey.values().collect { value -> value.original_contig }.sort().join(', ')
        error("""CONCAT_COMMON_VARIANTS could not match all observed contigs to the requested contigs file.
Requested contigs: ${requestedLabels}
Observed contigs: ${observedLabels}
Unmatched observed contigs: ${missingObservedLabels.join(', ')}
Hint: update --requested_contigs_file so contig names match the input data, or set --ignore_requested_contig_order_validation to append unmatched contigs using fallback genomic sorting.""".stripIndent())
    }

    def orderedKeys = requestedKeys.findAll { key -> tuplesByContigKey.containsKey(key) }
    if (missingRequestedKeys) {
        orderedKeys += missingRequestedKeys.toList().sort(false) { key -> contigSortKey(tuplesByContigKey[key].original_contig) }
    }

    def orderedContigs = orderedKeys.collect { key -> tuplesByContigKey[key].original_contig }
    def firstMeta = tuplesByContigKey[orderedKeys[0]].tuple[0]
    def concatMeta = buildConcatMeta(firstMeta, orderedContigs, requestedOrder.requested_list)

    [concatMeta, orderedKeys.collect { key -> tuplesByContigKey[key].tuple[1] }, orderedKeys.collect { key -> tuplesByContigKey[key].tuple[2] }]
}

def contigSortKey(contig) {
    def contigKey = normalizeContigKey(contig)

    if (contigKey ==~ /^\d+$/) {
        return String.format('000_%03d', contigKey as Integer)
    }

    if (contigKey == 'X') {
        return '001_023'
    }

    if (contigKey == 'Y') {
        return '001_024'
    }

    if (contigKey == 'MT') {
        return '001_025'
    }

    "999_${contigKey}"
}

def normalizeContigKey(contig) {
    def value = contig?.toString()?.trim()
    if (!value) {
        return value
    }

    if (value.toLowerCase().startsWith('chr')) {
        value = value.substring(3)
    }

    value = value.toUpperCase()
    if (value == 'M') {
        return 'MT'
    }

    if (value ==~ /^0+\d+$/) {
        return String.valueOf(value as Integer)
    }

    value
}

def parseRequestedContigOrder(requestedContigsFile) {
    def requestedList = requestedContigsFile.text
        .readLines()
        .collect { line -> line.trim() }
        .findAll { line -> line }

    if (!requestedList) {
        error("""Requested contig file '${requestedContigsFile.name}' is empty after trimming blank lines.
Resolved path: ${requestedContigsFile}
Hint: provide one contig per line, for example chr1, chr2, chrX.""".stripIndent())
    }

    def requestedKeyPairs = requestedList.collect { contig -> [contig, normalizeContigKey(contig)] }
    def duplicateNormalizedContigs = requestedKeyPairs
        .countBy { pair -> pair[1] }
        .findAll { _key, count -> count > 1 }

    if (duplicateNormalizedContigs) {
        def duplicateLabels = duplicateNormalizedContigs.keySet().collect { duplicateKey ->
            requestedKeyPairs.findAll { pair -> pair[1] == duplicateKey }.collect { pair -> pair[0] }.join('/')
        }.sort()
        error("""Requested contig file '${requestedContigsFile.name}' contains duplicate normalized contigs.
Resolved path: ${requestedContigsFile}
Duplicate normalized entries: ${duplicateLabels.join(', ')}
Hint: remove duplicate contigs or synonymous contig labels such as chr1/1 so each normalized contig appears only once.""".stripIndent())
    }

    [
        requested_list  : requestedList,
        requested_keys  : requestedKeyPairs.collect { pair -> pair[1] },
        requested_by_key: requestedKeyPairs.collectEntries { pair -> [(pair[1]): pair[0]] }
    ]
}

def buildConcatMeta(firstMeta, orderedContigs, requestedContigs) {
    def sourceA = firstMeta.source_a ?: firstMeta.source ?: 'source_a'
    def sourceB = firstMeta.source_b ?: 'source_b'

    [
        id         : "${sourceA}__${sourceB}__all_contigs",
        source_a   : firstMeta.source_a,
        source_b   : firstMeta.source_b,
        contigs    : orderedContigs,
        contigs_csv: orderedContigs.join(','),
        requested_contigs: requestedContigs
    ]
}