include { PLINK_PCA } from '../../../modules/local/plink/pca/main'

workflow PLINK_PCA_ANCESTRY {
    take:
    sex_imputed_tuples
    sex_ex
    pca_components

    main:
    // Input: sex-imputed PLINK tuples plus one marker exclusion list and the workflow-level PCA component count.
    // Emits: module input tuples [meta, bed, bim, fam, sex_ex, pca_components] for PLINK ancestry PCA.
    ch_pca_input = sex_imputed_tuples
        .join(sex_ex)
        .combine(pca_components)

    // Input: sex-imputed PLINK tuples with the final marker exclusion list and requested number of components.
    // Emits: eigenvectors, eigenvalues, and log output for one ancestry PCA run per metadata map.
    PLINK_PCA(ch_pca_input)

    // Input: separate PCA eigenvector, eigenvalue, and log emits for the same metadata map.
    // Emits: one joined tuple [meta, eigenvec, eigenval, log] for downstream plotting or ancestry labeling.
    ch_pca_tuples = PLINK_PCA.out.eigenvec
        .join(PLINK_PCA.out.eigenval)
        .join(PLINK_PCA.out.logfile)
        .map { tuple -> [tuple[0], tuple[1], tuple[2], tuple[3]] }

    emit:
    eigenvec    = PLINK_PCA.out.eigenvec
    eigenval    = PLINK_PCA.out.eigenval
    logfile     = PLINK_PCA.out.logfile
    pca_tuples  = ch_pca_tuples
    versions    = PLINK_PCA.out.versions_plink
}