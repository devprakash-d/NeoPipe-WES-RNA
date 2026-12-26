process MHC_PREDICT {
    tag "${patient}"
    label 'process_low'

    publishDir "${params.outdir}/mhc", mode: 'copy'

    input:
    tuple val(patient), path(peptides_tsv), path(hla_txt)

    output:
    tuple val(patient), path("${patient}.mhc_predictions.tsv"), emit: predictions

    script:
    """
    predict_mhc_binding.py \\
        --peptides ${peptides_tsv} \\
        --hla-file ${hla_txt} \\
        --out-tsv ${patient}.mhc_predictions.tsv
    """
}
