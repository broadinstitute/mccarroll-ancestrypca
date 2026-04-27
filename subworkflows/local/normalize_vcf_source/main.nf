include { INSPECT_VCF_INDEX_PAIR } from '../../../modules/local/inspect_vcf_index_pair/main'

workflow NORMALIZE_VCF_SOURCE {
    take:
    source_pairs
    requested_contigs_file

    main:
    def requested = parseRequestedContigs(requested_contigs_file)
    ch_requested_list = Channel.value(requested.requested_list)
    ch_requested_set  = Channel.value(requested.requested_set)

    INSPECT_VCF_INDEX_PAIR(source_pairs)

    ch_inspected_sources = source_pairs.join(INSPECT_VCF_INDEX_PAIR.out.inspection)
    ch_contig_source_pairs = ch_inspected_sources.flatMap { meta, vcf, tbi, inspectionFile ->
        createContigSourcePairs(meta, vcf, tbi, inspectionFile, requested.requested_set)
    }

    emit:
    requested_list      = ch_requested_list
    requested_set       = ch_requested_set
    contig_source_pairs = ch_contig_source_pairs
    inspection          = INSPECT_VCF_INDEX_PAIR.out.inspection
    versions            = INSPECT_VCF_INDEX_PAIR.out.versions
}

def parseRequestedContigs(requestedContigsFile) {
    def requestedList = requestedContigsFile.text
        .readLines()
        .collect { it.trim() }
        .findAll { it }

    if (!requestedList) {
        error("Requested contig file '${requestedContigsFile.name}' is empty after trimming blank lines")
    }

    def duplicateCounts = requestedList.countBy { it }.findAll { _contig, count -> count > 1 }
    if (duplicateCounts) {
        def duplicateNames = duplicateCounts.keySet().sort().join(', ')
        error("Requested contig file '${requestedContigsFile.name}' contains duplicate contigs: ${duplicateNames}")
    }

    [
        requested_list: requestedList,
        requested_set : requestedList as Set
    ]
}

def createContigSourcePairs(meta, vcf, tbi, inspectionFile, requestedContigSet) {
    inspectionFile.text
        .readLines()
        .drop(1)
        .collect { row -> row.split('\t', -1) }
        .findAll { columns ->
            columns[4] == 'OK' &&
            columns[6] &&
            requestedContigSet.contains(columns[6])
        }
        .collect { columns ->
            def contig = columns[6]
            def regionStart = columns[7] as Integer
            def regionEnd = columns[8] as Integer
            def recordCount = columns[9] as Integer
            def contigMeta = meta + [
                input_vcf_name: vcf.name,
                contig      : contig,
                region_start: regionStart,
                region_end  : regionEnd,
                record_count: recordCount
            ]

            [contigMeta, vcf, tbi]
        }
}