process PRIORITIZE_REPORT {
    tag "${patient}"
    label 'process_low'

    publishDir "${params.outdir}/report", mode: 'copy'

    input:
    tuple val(patient), path(mhc_tsv), path(expr_tsv), path(hla_txt)

    output:
    tuple val(patient), path("${patient}.prioritized_neoantigens.tsv"), emit: ranked
    tuple val(patient), path("${patient}.neoantigen_report.html"),      emit: html

    script:
    """
    rank_and_report.py \\
        --patient ${patient} \\
        --mhc-tsv ${mhc_tsv} \\
        --expr-tsv ${expr_tsv} \\
        --hla-file ${hla_txt} \\
        --max-ic50 ${params.max_ic50_nm} \\
        --max-pct ${params.max_mhc_percentile} \\
        --out-tsv ${patient}.prioritized_neoantigens.tsv \\
        --out-html ${patient}.neoantigen_report.html
    """
}
