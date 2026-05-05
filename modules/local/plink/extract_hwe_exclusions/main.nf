process PLINK_EXTRACT_HWE_EXCLUSIONS {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'docker://ubuntu:24.04' :
        'docker.io/library/ubuntu:24.04' }"

    input:
    tuple val(meta), path(hwe_file), val(hwe_pval)

    output:
    tuple val(meta), path("*.hwe.ex"), emit: hwe_ex

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    awk -v hwe_pval="${hwe_pval}" 'NR>1 && \$3 ~ "ALL" && (\$9 < hwe_pval && \$7 > \$8) {print \$2}' ${hwe_file} | sort > ${prefix}.hwe.ex
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.hwe.ex
    """
}