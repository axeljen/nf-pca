process PLOT_PCA {
    input:
    path matrix
    path eigenvalues
    path samples
    val method

    output:
    tuple path('pca.png'), path('pca.pdf'),
          path('pca.scores.tsv'), path('pca.eigenvalues.tsv'), emit: files

    script:
    def eigenvalue_arg = eigenvalues ? "--eigenvalues '${eigenvalues}'" : ''
    """
    MPLCONFIGDIR=.matplotlib plot_pca.py \\
        --matrix '${matrix}' --samples '${samples}' --method '${method}' \\
        --components ${params.pca_components} ${eigenvalue_arg} \\
        ${params.label_samples.toString().toBoolean() ? '--label-samples' : ''}
    """
}
