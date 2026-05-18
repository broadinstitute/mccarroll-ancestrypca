//
// Subworkflow with functionality specific to the mccarroll/ancestrypca pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    _monochrome_logs  // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    _outdir           //  string: The output directory where the results will be saved
    _input            //  string: Path to input VCF manifest
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    // Input: none.
    // Emits: empty versions channel reserved for future pipeline-initialisation tool versions.
    ch_versions = channel.empty()

    // Input: active workflow profile and launcher environment.
    // Emits: no channel output; fails early when Google Batch launcher prerequisites are missing.
    validateGoogleBatchLauncherPrerequisites(_outdir)

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        _outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //
    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input manifest.csv --requested_contigs_file requested_contigs.txt --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        "",
        "",
        command
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Create channel from input manifest provided through params.input
    //

    // Input: CSV rows from params.input with source, vcf, and tbi columns.
    // The manifest preserves historical vcf/tbi column names, but values may be VCF or BCF plus a TBI or CSI index.
    // Relative VCF/index paths are resolved against the manifest file's parent directory.
    // Emits: manifest row maps [source, vcf, tbi] consumed by the main ANCESTRYPCA workflow.
    manifestFile = file(params.input)

    channel
        .fromPath(manifestFile)
        .splitCsv(header: true)
        .map { row ->
            [
                source: row.source,
                vcf   : resolveManifestEntryPath(manifestFile, row.vcf, 'vcf', row.source),
                tbi   : resolveManifestEntryPath(manifestFile, row.tbi, 'tbi', row.source)
            ]
        }
        .set { ch_source_manifest_rows }

    emit:
    source_manifest_rows = ch_source_manifest_rows
    versions             = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    _outdir         //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output

    main:
    paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")

    //
    // Completion email and summary
    //
    workflow.onComplete {

        completionSummary(monochrome_logs)
    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs: https://nf-co.re/docs/usage/troubleshooting"
    }
}

def validateGoogleBatchLauncherPrerequisites(outdir) {
    if (!workflow.profile.tokenize(',').collect { profileName -> profileName.trim() }.contains('googlebatch')) {
        return
    }

    def googleProjectId = System.getenv('GOOGLE_PROJECT_ID')?.trim()
    def googleLocation = System.getenv('GOOGLE_LOCATION')?.trim() ?: 'us-central1'
    def credentialEnvPath = System.getenv('GOOGLE_APPLICATION_CREDENTIALS')?.trim()
    def adcHomeFile = new File(System.getProperty('user.home'), '.config/gcloud/application_default_credentials.json')

    def hasReadableCredentialEnvFile = credentialEnvPath ? new File(credentialEnvPath).isFile() : false
    def hasReadableAdcFile = adcHomeFile.isFile()
    def launcherCanAccessOutdir = true
    def launcherAccessError = null

    if (outdir?.startsWith('gs://')) {
        try {
            java.nio.file.Files.exists(file(outdir))
        }
        catch (Exception error) {
            launcherCanAccessOutdir = false
            launcherAccessError = error.message ?: error.class.simpleName
        }
    }

    def problems = []
    if (!googleProjectId) {
        problems << 'GOOGLE_PROJECT_ID is not set. conf/google_batch.config expects this environment variable to populate google.project.'
    }
    if (!hasReadableCredentialEnvFile && !hasReadableAdcFile) {
        problems << 'No Google Application Default Credentials were found. A gcloud CLI login alone is not sufficient for Nextflow launcher writes to gs:// paths.'
    }
    if (!launcherCanAccessOutdir) {
        problems << "The Nextflow launcher could not access ${outdir} using the current Google credentials: ${launcherAccessError}"
    }

    if (!problems.isEmpty()) {
        error("""\
ANCESTRYPCA Google Batch launcher preflight failed.

This profile writes pipeline-owned metadata such as params JSON and pipeline reports to the configured outdir from the local Nextflow launcher before any Google Batch tasks are submitted. The launcher therefore needs Google Application Default Credentials and an explicit Google project.

Observed configuration:
- profile: ${workflow.profile}
- outdir: ${outdir}
- GOOGLE_PROJECT_ID: ${googleProjectId ?: '<unset>'}
- GOOGLE_LOCATION: ${googleLocation}
- GOOGLE_APPLICATION_CREDENTIALS: ${credentialEnvPath ?: '<unset>'}
- ADC file: ${hasReadableAdcFile ? adcHomeFile.absolutePath : '<missing>'}
- launcher access to outdir: ${launcherCanAccessOutdir ? 'ok' : 'failed'}

Problems:
- ${problems.join('\n- ')}

Fix one of these setups before rerunning:
1. Run `gcloud auth application-default login` and export `GOOGLE_PROJECT_ID=466764025528`.
2. Export `GOOGLE_APPLICATION_CREDENTIALS=/path/to/service-account.json` and export `GOOGLE_PROJECT_ID=466764025528`.

Optional:
- export `GOOGLE_LOCATION=${googleLocation}` if you need a region other than the default.

Note: `gcloud auth login` or a configured gcloud default project alone does not satisfy this launcher requirement.
""".stripIndent())
    }
}

def resolveManifestEntryPath(manifestFile, entryPath, fieldName, sourceId) {
    def directPath = file(entryPath)

    if (directPath.exists()) {
        return directPath
    }

    def manifestDir = manifestFile.parent
    if (manifestDir) {
        def resolvedRelativePath = manifestDir.resolve(entryPath.toString())
        if (resolvedRelativePath.exists()) {
            return resolvedRelativePath
        }
    }

    error("""\
Input manifest validation failed.

Could not resolve the ${fieldName} path for source '${sourceId}'.
- manifest: ${manifestFile}
- ${fieldName}: ${entryPath}

Use an absolute path, a cloud URI, or a path relative to the manifest file location.
""".stripIndent())
}

