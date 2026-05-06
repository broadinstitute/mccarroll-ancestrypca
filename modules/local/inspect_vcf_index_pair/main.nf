process INSPECT_VCF_INDEX_PAIR {
    tag "${meta.id ?: vcf.baseName}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b4d52ca9a56d07be3f78a12af654e5116f5112908dba277e6796fd9dfb83fe5/data'
        : 'community.wave.seqera.io/library/bcftools_htslib:1.23.1--9f08ec665533d64a'}"

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("*.inspection.tsv"), emit: inspection
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: (meta.id ?: vcf.baseName)
    def sourceId = meta.id ?: ''
    def sourceName = meta.containsKey('source') ? meta.source : ''
    """
    set +e
    bcftools index -s "${vcf}" > "${prefix}.index_stats.tsv.raw" 2> "${prefix}.stderr.log"
    exit_code=\$?
    set -e

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        'source_id' \
        'source' \
        'vcf' \
        'index' \
        'status' \
        'message' \
        'contig' \
        'start' \
        'end' \
        'record_count' > "${prefix}.inspection.tsv"

    if [[ "\$exit_code" -eq 0 ]]; then
        if [[ -s "${prefix}.index_stats.tsv.raw" ]]; then
            while read -r contig contig_end record_count; do
                printf '%s\t%s\t%s\t%s\tOK\t\t%s\t1\t%s\t%s\n' \
                    "${sourceId}" \
                    "${sourceName}" \
                    "${vcf.name}" \
                    "${tbi.name}" \
                    "\${contig}" \
                    "\${contig_end}" \
                    "\${record_count}" >> "${prefix}.inspection.tsv"
            done < "${prefix}.index_stats.tsv.raw"
        else
            printf '%s\t%s\t%s\t%s\tOK\t\t\t\t\t\n' \
                "${sourceId}" \
                "${sourceName}" \
                "${vcf.name}" \
                "${tbi.name}" >> "${prefix}.inspection.tsv"
        fi
    else
        message=\$(xargs < "${prefix}.stderr.log")
        printf '%s\t%s\t%s\t%s\tERROR\t%s\t\t\t\t\n' \
            "${sourceId}" \
            "${sourceName}" \
            "${vcf.name}" \
            "${tbi.name}" \
            "\$message" >> "${prefix}.inspection.tsv"
    fi

    printf '"%s":\n    bcftools: %s\n' \
        "${task.process}" \
        "\$(bcftools --version | sed '1!d; s/^.*bcftools //')" > versions.yml
    """

    stub:
    def prefix = task.ext.prefix ?: (meta.id ?: vcf.baseName)
    def sourceId = meta.id ?: ''
    def sourceName = meta.containsKey('source') ? meta.source : ''
    """
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        'source_id' \
        'source' \
        'vcf' \
        'index' \
        'status' \
        'message' \
        'contig' \
        'start' \
        'end' \
        'record_count' > "${prefix}.inspection.tsv"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${sourceId}" \
        "${sourceName}" \
        "${vcf.name}" \
        "${tbi.name}" \
        'OK' \
        '' \
        'chr1' \
        '1' \
        '248956422' \
        '1' >> "${prefix}.inspection.tsv"

    printf '"%s":\n    bcftools: %s\n' \
        "${task.process}" \
        '1.23.1' > versions.yml
    """
}