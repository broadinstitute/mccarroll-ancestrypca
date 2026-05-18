#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    mccarroll/ancestrypca
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/mccarroll/ancestrypca
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { ANCESTRYPCA  } from './workflows/ancestrypca'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_ancestrypca_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_ancestrypca_pipeline'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow MCCARROLL_ANCESTRYPCA {

    take:
    source_manifest_rows // channel: manifest rows read in from --input
    requested_contigs_file // path: requested contigs file applied to all sources
    workflow_output_dir // string: resolved Nextflow output directory for workflow-owned artifacts

    main:

    //
    // WORKFLOW: Run pipeline
    //
    ANCESTRYPCA (
        source_manifest_rows,
        requested_contigs_file,
        workflow_output_dir
    )

    emit:
    sex_imputed_tuples    = ANCESTRYPCA.out.sex_imputed_tuples
    sexcheck              = ANCESTRYPCA.out.sexcheck
    sex_confident_keep    = ANCESTRYPCA.out.sex_confident_keep
    sex_ambiguous_samples = ANCESTRYPCA.out.sex_ambiguous_samples
    sex_assoc_fisher      = ANCESTRYPCA.out.sex_assoc_fisher
    sex_ex                = ANCESTRYPCA.out.sex_ex
    pca_eigenvec          = ANCESTRYPCA.out.pca_eigenvec
    pca_eigenval          = ANCESTRYPCA.out.pca_eigenval
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    resolved_output_dir = workflow.outputDir.toUri().toString()

    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        resolved_output_dir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main workflow
    //
    // Input parsing now emits manifest rows with source, vcf, and tbi.
    //
    MCCARROLL_ANCESTRYPCA (
        PIPELINE_INITIALISATION.out.source_manifest_rows,
        params.requested_contigs_file,
        resolved_output_dir
    )

    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        resolved_output_dir,
        params.monochrome_logs,
    )

    publish:
    sex_imputed_plink     = MCCARROLL_ANCESTRYPCA.out.sex_imputed_tuples
    sexcheck              = MCCARROLL_ANCESTRYPCA.out.sexcheck
    sex_confident_keep    = MCCARROLL_ANCESTRYPCA.out.sex_confident_keep
    sex_ambiguous_samples = MCCARROLL_ANCESTRYPCA.out.sex_ambiguous_samples
    sex_assoc_fisher      = MCCARROLL_ANCESTRYPCA.out.sex_assoc_fisher
    sex_ex                = MCCARROLL_ANCESTRYPCA.out.sex_ex
    pca_eigenvec          = MCCARROLL_ANCESTRYPCA.out.pca_eigenvec
    pca_eigenval          = MCCARROLL_ANCESTRYPCA.out.pca_eigenval
}

output {
    sex_imputed_plink {
        path { entry ->
            entry[1] >> resolvePublishedFilename(entry[1].name, params.output_prefix)
            entry[2] >> resolvePublishedFilename(entry[2].name, params.output_prefix)
            entry[3] >> resolvePublishedFilename(entry[3].name, params.output_prefix)
        }
        mode params.publish_dir_mode
    }

    sexcheck {
        path { entry ->
            entry[1] >> resolvePublishedFilename(entry[1].name, params.output_prefix)
        }
        mode params.publish_dir_mode
    }

    sex_confident_keep {
        path { entry ->
            entry[1] >> resolvePublishedFilename(entry[1].name, params.output_prefix)
        }
        mode params.publish_dir_mode
    }

    sex_ambiguous_samples {
        path { entry ->
            entry[1] >> resolvePublishedFilename(entry[1].name, params.output_prefix)
        }
        mode params.publish_dir_mode
    }

    sex_assoc_fisher {
        path { entry ->
            entry[1] >> resolvePublishedFilename(entry[1].name, params.output_prefix)
        }
        mode params.publish_dir_mode
    }

    sex_ex {
        path { entry ->
            entry[1] >> resolvePublishedFilename(entry[1].name, params.output_prefix)
        }
        mode params.publish_dir_mode
    }

    pca_eigenvec {
        path { entry ->
            entry[1] >> resolvePublishedFilename(entry[1].name, params.output_prefix)
        }
        mode params.publish_dir_mode
    }

    pca_eigenval {
        path { entry ->
            entry[1] >> resolvePublishedFilename(entry[1].name, params.output_prefix)
        }
        mode params.publish_dir_mode
    }
}

def resolvePublishedFilename(filename, outputPrefix) {
    if (!outputPrefix) {
        return filename
    }

    def normalizedPrefix = outputPrefix.toString().trim()
    if (!normalizedPrefix) {
        return filename
    }

    def fileName = filename.toString()
    def separatorIndex = fileName.indexOf('.')

    if (separatorIndex == -1) {
        return normalizedPrefix
    }

    return normalizedPrefix + fileName.substring(separatorIndex)
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
