process PLINK_PCA {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/plink:1.90b6.21--h779adbc_1' :
        'quay.io/biocontainers/plink:1.90b6.21--h779adbc_1' }"

    input:
    tuple val(meta), path(bed), path(bim), path(fam), path(sex_ex), val(pca_components)

    output:
    tuple val(meta), path("*.eigenvec"), emit: eigenvec
    tuple val(meta), path("*.eigenval"), emit: eigenval
    tuple val(meta), path("*.log"), emit: logfile
    tuple val("${task.process}"), val('plink'), eval("plink --version 2>&1 | sed 's/^PLINK v//;s/ .*//'") , emit: versions_plink, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}.pca"

    """
    exclude_arg=''
    if [[ -s ${sex_ex} ]]; then
        exclude_arg="--exclude ${sex_ex}"
    fi

    retained_autosomal_markers=\$(awk '
        ARGIND == 1 {
            exclude[\$1] = 1
            next
        }
            \$1 >= 1 && \$1 <= 22 && !(\$2 in exclude) {
            count++
        }
        END {
            print count + 0
        }
    ' ${sex_ex} ${bim})

    if [[ "\${retained_autosomal_markers}" -eq 0 ]]; then
        echo "PLINK_PCA did not find any autosomal markers remaining after applying sex exclusions." >&2
        exit 1
    fi

    plink \
        --bed ${bed} \
        --bim ${bim} \
        --fam ${fam} \
        --keep-allele-order \
        --autosome \
        \${exclude_arg} \
        --pca ${pca_components} header tabs \
        --threads ${task.cpus} \
        --out ${prefix}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.pca"

    """
    touch ${prefix}.eigenvec
    touch ${prefix}.eigenval
    touch ${prefix}.log
    """
}