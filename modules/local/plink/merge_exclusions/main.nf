process PLINK_MERGE_EXCLUSIONS {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'docker://ubuntu:24.04' :
        'docker.io/library/ubuntu:24.04' }"

    input:
    tuple val(meta), path(miss_ex), path(hwe_ex), path(ld_ex)

    output:
    tuple val(meta), path("*.ex"), emit: ex

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    cat ${miss_ex} ${hwe_ex} ${ld_ex} | sort | uniq > ${prefix}.ex
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.ex
    """
}