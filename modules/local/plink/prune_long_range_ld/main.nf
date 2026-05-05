process PLINK_PRUNE_LONG_RANGE_LD {
    tag "$meta.id"
    label 'process_low'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/plink:1.90b6.21--h779adbc_1' :
        'quay.io/biocontainers/plink:1.90b6.21--h779adbc_1' }"

    input:
    tuple val(meta), path(bed), path(bim), path(fam), path(ld_bed)

    output:
    tuple val(meta), path("*.set"), emit: set
    tuple val(meta), path("*.log"), emit: log
    tuple val("${task.process}"), val('plink'), eval("plink --version 2>&1 | sed 's/^PLINK v//;s/ .*//'"), emit: versions_plink, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    plink \
        --bed ${bed} \
        --bim ${bim} \
        --fam ${fam} \
        --keep-allele-order \
        --make-set ${ld_bed} \
        --write-set \
        ${args} \
        --out ${prefix}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.set
    touch ${prefix}.log
    """
}