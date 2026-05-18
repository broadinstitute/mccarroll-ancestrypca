// TODO: If the duplicateCountsFile has no markers, then this should be a no-op, not a call to view the VCF file, which is expensive.
process FILTER_DUPLICATE_VARIANT_IDS {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b4d52ca9a56d07be3f78a12af654e5116f5112908dba277e6796fd9dfb83fe5/data' :
        'community.wave.seqera.io/library/bcftools_htslib:1.23.1--9f08ec665533d64a'}"

    input:
    tuple val(meta), path(vcf), path(index), path(id_list)

    output:
    tuple val(meta), path('*.vcf.gz'), emit: vcf
    tuple val(meta), path('*.tbi'), emit: tbi, optional: true
    tuple val(meta), path('*.csi'), emit: csi, optional: true
    tuple val(meta), path('*.duplicate_id_counts.txt'), emit: duplicate_counts
    tuple val("${task.process}"), val('bcftools'), eval("bcftools --version | sed '1!d; s/^.*bcftools //'") , emit: versions, topic: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}.dedup"
    def duplicateCountsFile = "${meta.id}.duplicate_id_counts.txt"
    def duplicateIdsFile = "${meta.id}.duplicate_ids.txt"
    """
    sort "${id_list}" \
        | uniq -c \
        | awk '
            \$1 > 1 {
                count = \$1
                \$1 = ""
                sub(/^[[:space:]]+/, "")
                print count "\\t" \$0
            }
        ' \
        > "${duplicateCountsFile}"

    cut -f 2- "${duplicateCountsFile}" > "${duplicateIdsFile}"

    if [[ -s "${duplicateIdsFile}" ]]; then
        bcftools view \
            --exclude "ID=@${duplicateIdsFile}" \
            --output-type z \
            --write-index=tbi \
            --threads ${task.cpus} \
            --output "${prefix}.vcf.gz" \
            "${vcf}"             
    else
        bcftools view \
            --output-type z \
            --write-index=tbi \
            --threads ${task.cpus} \
            --output "${prefix}.vcf.gz" \
            "${vcf}"             
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.dedup"
    def duplicateCountsFile = "${meta.id}.duplicate_id_counts.txt"
    def duplicateIdsFile = "${meta.id}.duplicate_ids.txt"
    """
    : > "${duplicateCountsFile}"
    cut -f 2- "${duplicateCountsFile}" > "${duplicateIdsFile}"

    if [[ -s "${duplicateIdsFile}" ]]; then
        printf '##fileformat=VCFv4.2\n' > "${prefix}.vcf"
        bgzip -c "${prefix}.vcf" > "${prefix}.vcf.gz"
        rm -f "${prefix}.vcf"
    else
        cp "${vcf}" "${prefix}.vcf.gz"
    fi

    touch "${prefix}.vcf.gz.tbi"
    """
}