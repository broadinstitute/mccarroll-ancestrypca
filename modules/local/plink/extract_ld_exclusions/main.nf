process PLINK_EXTRACT_LD_EXCLUSIONS {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'docker://ubuntu:24.04' :
        'docker.io/library/ubuntu:24.04' }"

    input:
    tuple val(meta), path(set_file)

    output:
    tuple val(meta), path("*.ld.ex"), emit: ld_ex

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    awk 'NF && \$1 != "LD" && \$1 != "END" {print \$1}' ${set_file} | sort > ${prefix}.ld.ex
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.ld.ex
    """
}