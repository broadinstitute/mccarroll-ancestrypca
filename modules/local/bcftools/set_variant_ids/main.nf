process SET_VARIANT_IDS {
    tag "${meta.id}"
    label 'process_low'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b4d52ca9a56d07be3f78a12af654e5116f5112908dba277e6796fd9dfb83fe5/data' :
        'community.wave.seqera.io/library/bcftools_htslib:1.23.1--9f08ec665533d64a'}"

    input:
    tuple val(meta), path(vcf), path(index)

    output:
    tuple val(meta), path('*.bcf.gz'), emit: vcf_bcf, optional: true
    tuple val(meta), path('*.vcf.gz'), emit: vcf_gz, optional: true
    tuple val(meta), path('*.csi'), emit: csi, optional: true
    tuple val(meta), path('*.tbi'), emit: tbi, optional: true
    tuple val("${task.process}"), val('bcftools'), eval("bcftools --version | sed '1!d; s/^.*bcftools //'") , emit: versions, topic: versions

    script:
    def outputType = task.ext.output_type ?: 'b'
    def outputExtension = outputType == 'z' ? 'vcf.gz' : 'bcf.gz'
    def writeIndexArg = outputType == 'z' ? '--write-index=tbi' : '--write-index'
    def prefix = "${meta.id}.annotated"
    """
    bcftools annotate \
        --remove ID \
        --set-id '%CHROM:%POS:%REF:%ALT' \
        --output-type ${outputType} \
        ${writeIndexArg} \
        --output ${prefix}.${outputExtension} \
        ${vcf}
    """

    stub:
    def outputType = task.ext.output_type ?: 'b'
    def outputExtension = outputType == 'z' ? 'vcf.gz' : 'bcf.gz'
    def indexExtension = outputType == 'z' ? 'tbi' : 'csi'
    def prefix = "${meta.id}.annotated"
    """
    echo '##fileformat=VCFv4.2' | gzip > ${prefix}.${outputExtension}
    touch ${prefix}.${outputExtension}.${indexExtension}
    """
}