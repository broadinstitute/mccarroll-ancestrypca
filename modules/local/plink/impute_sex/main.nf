process PLINK_IMPUTE_SEX {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/plink:1.90b6.21--h779adbc_1' :
        'quay.io/biocontainers/plink:1.90b6.21--h779adbc_1' }"

    input:
    tuple val(meta), path(bed), path(bim), path(fam), val(sex_impute_female_max), val(sex_impute_male_min)

    output:
    tuple val(meta), path("*.bed"), emit: bed
    tuple val(meta), path("*.bim"), emit: bim
    tuple val(meta), path("*.fam"), emit: fam
    tuple val(meta), path("*.sexcheck"), emit: sexcheck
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
        --impute-sex ${sex_impute_female_max} ${sex_impute_male_min} \
        --make-bed \
        --threads ${task.cpus} \
        --out ${prefix}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.bed
    touch ${prefix}.bim
    touch ${prefix}.fam
    touch ${prefix}.sexcheck
    touch ${prefix}.log
    """
}