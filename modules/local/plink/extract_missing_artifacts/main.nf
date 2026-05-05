process PLINK_EXTRACT_MISSING_ARTIFACTS {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'docker://ubuntu:24.04' :
        'docker.io/library/ubuntu:24.04' }"

    input:
    tuple val(meta), path(lmiss_file), path(imiss_file), val(lmiss_threshold)

    output:
    tuple val(meta), path("*.miss.ex"), emit: miss_ex
    tuple val(meta), path("*.lhist"), emit: lhist
    tuple val(meta), path("*.ihist"), emit: ihist

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    awk -v f="${lmiss_threshold}" 'NR>1 && \$5 >= f {print \$2}' ${lmiss_file} | sort > ${prefix}.miss.ex
    awk 'NR>1 {x[\$3]++} END {for (i in x) print i"\\t"x[i]}' ${lmiss_file} | sort -k1,1n | awk '{SUM += \$2; print \$0"\\t"SUM}' > ${prefix}.lhist
    awk 'NR>1 {x[\$4]++} END {for (i in x) print i"\\t"x[i]}' ${imiss_file} | sort -k1,1n | awk '{SUM += \$2; print \$0"\\t"SUM}' > ${prefix}.ihist
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.miss.ex
    touch ${prefix}.lhist
    touch ${prefix}.ihist
    """
}