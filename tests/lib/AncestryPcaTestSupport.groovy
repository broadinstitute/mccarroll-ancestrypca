import java.io.BufferedReader
import java.io.File
import java.io.FileInputStream
import java.io.InputStreamReader
import java.util.zip.GZIPInputStream

class AncestryPcaTestSupport {

    static List<String> readCompressedTextLines(Object outputPath) {
        File inputFile = new File(outputPath.toString())

        if (!inputFile.exists()) {
            throw new RuntimeException("Expected compressed text file does not exist: ${outputPath}")
        }

        List<String> lines = []
        new GZIPInputStream(new FileInputStream(inputFile)).withCloseable { gzipStream ->
            new BufferedReader(new InputStreamReader(gzipStream)).withCloseable { reader ->
                reader.eachLine { line ->
                    lines << line
                }
            }
        }

        lines
    }

    static List<Map<String, Object>> parseVcfRecords(Object outputPath) {
        List<String> sampleNames = []

        readCompressedTextLines(outputPath).findResults { line ->
            if (line.startsWith('##')) {
                return null
            }

            if (line.startsWith('#CHROM')) {
                String[] headerColumns = line.split('\t')
                sampleNames = headerColumns.size() > 9 ? headerColumns[9..-1] : []
                return null
            }

            String[] columns = line.split('\t')
            Map<String, String> infoMap = parseInfoField(columns[7])
            String[] formatKeys = columns.size() > 8 ? columns[8].split(':', -1) : []
            Map<String, String> sampleGenotypes = sampleNames.collectEntries { sampleName ->
                int sampleIndex = sampleNames.indexOf(sampleName)
                String[] sampleFields = columns[9 + sampleIndex].split(':', -1)
                int genotypeIndex = formatKeys.findIndexOf { it == 'GT' }
                String genotype = genotypeIndex >= 0 && genotypeIndex < sampleFields.size() ? sampleFields[genotypeIndex] : sampleFields[0]
                [(sampleName): genotype]
            }

            [
                chrom          : columns[0],
                pos            : columns[1],
                ref            : columns[3],
                alt            : columns[4],
                qual           : columns[5],
                filter         : columns[6],
                info           : columns[7],
                infoMap        : infoMap,
                variantId      : columns[2],
                sampleNames    : sampleNames,
                sampleGenotypes: sampleGenotypes
            ]
        }
    }

    static Map<String, String> parseInfoField(String infoField) {
        if (!infoField || infoField == '.') {
            return [:]
        }

        infoField.split(';').collectEntries { entry ->
            if (!entry.contains('=')) {
                return [(entry): '']
            }

            String[] parts = entry.split('=', 2)
            [(parts[0]): parts[1]]
        }
    }

    static String formatVariantRecord(Map<String, Object> record) {
        String genotypes = record.sampleGenotypes.values().join('')
        "${record.chrom}\t${record.pos}\t${record.ref}\t${record.alt}\t${record.variantId}\t${genotypes}"
    }

    static List<String> queryVariantIds(Object outputPath) {
        parseVcfRecords(outputPath).collect { it.variantId }
    }

    static List<String> queryVariantRecords(Object outputPath) {
        parseVcfRecords(outputPath).collect { formatVariantRecord(it) }
    }

    static List<String> querySampleGenotypes(Object outputPath) {
        parseVcfRecords(outputPath).collect { record ->
            record.sampleGenotypes.collect { sampleName, genotype -> "${sampleName}=${genotype};" }.join('')
        }
    }

    static List<String> queryGenotypes(Object outputPath) {
        parseVcfRecords(outputPath).collect { record ->
            record.sampleGenotypes.values().join('')
        }
    }

    static boolean verboseEnabled() {
        System.getenv('NFT_VERBOSE_CHECKS') == '1'
    }

    static Object resolveVerboseValue(Object valueOrClosure) {
        valueOrClosure instanceof Closure ? valueOrClosure() : valueOrClosure
    }

    static void printVerboseTransform(String label, Object beforeRecord, Object afterRecords) {
        if (!verboseEnabled()) {
            return
        }

        Object resolvedBeforeRecord = resolveVerboseValue(beforeRecord)
        Object resolvedAfterRecords = resolveVerboseValue(afterRecords)
        Object formattedAfterRecords = resolvedAfterRecords instanceof Collection
            ? resolvedAfterRecords.join(' | ')
            : resolvedAfterRecords

        println ""
        println "${label} before ${resolvedBeforeRecord}"
        println "${label} after ${formattedAfterRecords ?: 'record filtered'}"
    }

    static void printVerboseNote(String label, Object note) {
        if (!verboseEnabled()) {
            return
        }

        Object resolvedNote = resolveVerboseValue(note)

        println ""
        println "${label} ${resolvedNote}"
    }

    static String readFastaBase(File fastaFile, String contig, int position) {
        String currentContig = null
        StringBuilder sequence = new StringBuilder()

        fastaFile.eachLine { line ->
            if (line.startsWith('>')) {
                if (currentContig == contig) {
                    return
                }

                currentContig = line.substring(1).trim()
                sequence = new StringBuilder()
            } else if (currentContig == contig) {
                sequence.append(line.trim())
            }
        }

        if (currentContig != contig || sequence.length() < position) {
            throw new RuntimeException("Could not read FASTA base for ${contig}:${position} from ${fastaFile}")
        }

        sequence.charAt(position - 1).toString()
    }
}
