#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

process GOOGLEBATCH_SMOKE {
    label 'process_single'
    container 'docker.io/library/ubuntu:24.04'

    output:
    path 'smoke.txt'

    script:
    '''
    echo smoke-ok > smoke.txt
    '''
}

workflow {
    GOOGLEBATCH_SMOKE()
}