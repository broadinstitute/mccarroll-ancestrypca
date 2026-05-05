process PLINK_EXTRACT_SEX_EXCLUSIONS {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'docker://ubuntu:24.04' :
        'docker.io/library/ubuntu:24.04' }"

    input:
    tuple val(meta), path(assoc_fisher), val(sex_assoc_p)

    output:
    tuple val(meta), path("*.sex.ex"), emit: sex_ex

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    awk -v p="${sex_assoc_p}" 'NR>1 && \$8 != "NA" && \$8 < p { print \$2 }' ${assoc_fisher} | sort > ${prefix}.sex.ex
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.sex.ex
    """
}