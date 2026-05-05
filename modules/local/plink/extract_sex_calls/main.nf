process PLINK_EXTRACT_SEX_CALLS {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'docker://ubuntu:24.04' :
        'docker.io/library/ubuntu:24.04' }"

    input:
    tuple val(meta), path(sexcheck)

    output:
    tuple val(meta), path("*.sex_confident.keep"), emit: sex_confident_keep
    tuple val(meta), path("*.sex_ambiguous.samples"), emit: sex_ambiguous_samples

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    awk 'NR>1 && (\$4 == 1 || \$4 == 2) { print \$1, \$2 }' ${sexcheck} > ${prefix}.sex_confident.keep
    awk 'NR>1 && \$4 == 0 { print \$1, \$2, \$6 }' ${sexcheck} > ${prefix}.sex_ambiguous.samples

    if [[ ! -s ${prefix}.sex_confident.keep ]]; then
        echo "PLINK_EXTRACT_SEX_CALLS did not find any confidently inferred-sex donors in ${sexcheck}" >&2
        exit 1
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.sex_confident.keep
    touch ${prefix}.sex_ambiguous.samples
    """
}