// Local fork of the nf-core bcftools/concat module.
//
// We keep this process local because this pipeline must preserve the caller-provided
// genomic contig order when concatenating per-contig VCFs before PLINK conversion.
// The upstream nf-core module sorts input filenames internally, which can reorder
// inputs lexicographically (for example chr1, chr10, chr2) instead of the required
// genomic order (for example chr1, chr2, chr10). This local module keeps the same
// interface style but respects the ordered input list exactly as passed by the
// calling subworkflow.

process BCFTOOLS_CONCAT_ORDERED {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b4d52ca9a56d07be3f78a12af654e5116f5112908dba277e6796fd9dfb83fe5/data'
        : 'community.wave.seqera.io/library/bcftools_htslib:1.23.1--9f08ec665533d64a'}"

    input:
    tuple val(meta), path(vcfs), path(tbi)

    output:
    tuple val(meta), path("${prefix}.${extension}"), emit: vcf
    tuple val(meta), path("${prefix}.${extension}.tbi"), emit: tbi, optional: true
    tuple val(meta), path("${prefix}.${extension}.csi"), emit: csi, optional: true
    tuple val("${task.process}"), val('bcftools'), eval("bcftools --version | sed '1!d; s/^.*bcftools //'") , topic: versions, emit: versions_bcftools

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def tbiNames = tbi.findAll { file -> !(file instanceof List) }.collect { file -> file.name }
    def createInputIndex = vcfs.collect { vcf -> tbiNames.contains(vcf.name + '.tbi') || tbiNames.contains(vcf.name + '.csi') ? '' : "tabix ${vcf}" }.join('\n    ')
    extension = args.contains('--output-type b') || args.contains('-Ob')
        ? 'bcf.gz'
        : args.contains('--output-type u') || args.contains('-Ou')
            ? 'bcf'
            : args.contains('--output-type z') || args.contains('-Oz')
                ? 'vcf.gz'
                : args.contains('--output-type v') || args.contains('-Ov')
                    ? 'vcf'
                    : 'vcf'
    def orderedInput = vcfs.collect { vcf -> vcf.toString() }.join(' ')
    """
    ${createInputIndex}

    bcftools concat \
        --output ${prefix}.${extension} \
        ${args} \
        --threads ${task.cpus} \
        ${orderedInput}
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    extension = args.contains('--output-type b') || args.contains('-Ob')
        ? 'bcf.gz'
        : args.contains('--output-type u') || args.contains('-Ou')
            ? 'bcf'
            : args.contains('--output-type z') || args.contains('-Oz')
                ? 'vcf.gz'
                : args.contains('--output-type v') || args.contains('-Ov')
                    ? 'vcf'
                    : 'vcf'
    def indexExtension = args.contains('--write-index=tbi') || args.contains('-W=tbi')
        ? 'tbi'
        : args.contains('--write-index=csi') || args.contains('-W=csi')
            ? 'csi'
            : args.contains('--write-index') || args.contains('-W')
                ? 'csi'
                : ''
    def createCmd = extension.endsWith('.gz') ? 'echo \'\' | gzip >' : 'touch'
    def createIndex = extension.endsWith('.gz') && indexExtension.matches('csi|tbi') ? "touch ${prefix}.${extension}.${indexExtension}" : ''

    """
    ${createCmd} ${prefix}.${extension}
    ${createIndex}
    """
}