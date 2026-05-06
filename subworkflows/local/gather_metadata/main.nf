include { INSPECT_VCF_INDEX_PAIR } from '../../../modules/local/inspect_vcf_index_pair/main'

workflow GATHER_METADATA {
    take:
    source_pairs
    requested_contigs_file

    main:
    def requested = parseRequestedContigs(requested_contigs_file)

    // Input: parsed requested contigs list from the requested_contigs_file path.
    // Emits: value channel containing one List<String> in requested file order.
    ch_requested_list = channel.value(requested.requested_list)

    // Input: parsed requested contigs list from the requested_contigs_file path.
    // Emits: value channel containing one Set<String> for membership checks during planning.
    ch_requested_set  = channel.value(requested.requested_set)

    INSPECT_VCF_INDEX_PAIR(source_pairs)

    // Input: source tuples [meta, path(vcf), path(tbi)] plus matching inspection outputs.
    // Emits: tuples [meta, path(vcf), path(tbi), path(inspection.tsv)] joined by source id and file names.
    ch_inspected_sources = source_pairs
        .map { meta, vcf, tbi ->
            [buildInspectionJoinKey(meta, vcf.name, tbi.name), meta, vcf, tbi]
        }
        .join(
            INSPECT_VCF_INDEX_PAIR.out.inspection.map { meta, inspectionFile ->
                [buildInspectionJoinKeyFromFile(meta, inspectionFile), meta, inspectionFile]
            }
        )
        .map { _joinKey, meta, vcf, tbi, _inspectionMeta, inspectionFile ->
            [meta, vcf, tbi, inspectionFile]
        }

    // Input: inspected source tuples plus the requested contig set.
    // Emits: planned tuples [meta_with_source_contig_count, path(vcf), path(tbi), List<contigPlanMap>] for requested contigs only.
    ch_contig_source_pairs = ch_inspected_sources.flatMap { meta, vcf, tbi, inspectionFile ->
        createContigSourcePairGroup(meta, vcf, tbi, inspectionFile, requested.requested_set)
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
        .collect { line -> line.trim() }
        .findAll { line -> line }

    if (!requestedList) {
        error("""Requested contig file '${requestedContigsFile.name}' is empty after trimming blank lines.
Resolved path: ${requestedContigsFile}
Hint: provide one contig per line, for example chr1, chr2, chrX.""".stripIndent())
    }

    def duplicateCounts = requestedList.countBy { contig -> contig }.findAll { _contig, count -> count > 1 }
    if (duplicateCounts) {
        def duplicateNames = duplicateCounts.keySet().toList().sort().collect { contig ->
            "${contig} (${duplicateCounts[contig]}x)"
        }.join(', ')
        error("""Requested contig file '${requestedContigsFile.name}' contains duplicate contigs.
Resolved path: ${requestedContigsFile}
Duplicate entries: ${duplicateNames}
Hint: remove duplicate contig names so each requested contig appears exactly once.""".stripIndent())
    }

    [
        requested_list: requestedList,
        requested_set : requestedList as Set
    ]
}

def createContigSourcePairGroup(meta, vcf, tbi, inspectionFile, requestedContigSet) {
    def inspectionRows = inspectionFile.text
        .readLines()
        .drop(1)
        .collect { row -> row.split('\t', -1) }
    def sourceContigCount = inspectionRows.count { columns ->
        columns[4] == 'OK' && columns[6]
    }
    def contigPlanList = inspectionRows
        .findAll { columns ->
            columns[4] == 'OK' &&
            columns[6] &&
            requestedContigSet.contains(columns[6])
        }
        .collect { columns ->
            [
                contig      : columns[6],
                region_start: columns[7] as Integer,
                region_end  : columns[8] as Integer,
                record_count: columns[9] as Integer
            ]
        }
    def sourceMeta = meta + [source_contig_count: sourceContigCount]

    contigPlanList ? [[sourceMeta, vcf, tbi, contigPlanList]] : []
}

def buildInspectionJoinKey(meta, vcfName, tbiName) {
    [meta.id, vcfName, tbiName]
}

def buildInspectionJoinKeyFromFile(meta, inspectionFile) {
    def firstDataRow = inspectionFile.text
        .readLines()
        .drop(1)
        .find { row -> row?.trim() }

    if (!firstDataRow) {
        error("""Inspection file '${inspectionFile.name}' does not contain any data rows.
Source: ${meta.id}
Resolved path: ${inspectionFile}
Hint: this usually means the upstream source VCF/index pair could not be inspected successfully.""".stripIndent())
    }

    def columns = firstDataRow.split('\t', -1)
    buildInspectionJoinKey(meta, columns[2], columns[3])
}