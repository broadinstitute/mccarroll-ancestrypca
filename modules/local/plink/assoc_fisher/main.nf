process PLINK_ASSOC_FISHER {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/plink:1.90b6.21--h779adbc_1' :
        'quay.io/biocontainers/plink:1.90b6.21--h779adbc_1' }"

    input:
    tuple val(meta), path(bed), path(bim), path(fam), path(keep)

    output:
    tuple val(meta), path("*.assoc.fisher"), emit: assoc_fisher
    tuple val(meta), path("*.log"), emit: log
    tuple val("${task.process}"), val('plink'), eval("plink --version 2>&1 | sed 's/^PLINK v//;s/ .*//'"), emit: versions_plink, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    plink \
        --bed ${bed} \
        --bim ${bim} \
        --fam ${fam} \
        --keep-allele-order \
        --keep ${keep} \
        --autosome-xy \
        --pheno ${fam} \
        --mpheno 3 \
        --assoc fisher \
        --threads ${task.cpus} \
        --out ${prefix}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.assoc.fisher
    touch ${prefix}.log
    """
}