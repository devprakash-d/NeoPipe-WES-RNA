process QA_GATE {
    tag "${patient}"
    label 'process_low'

    publishDir "${params.outdir}/qa", mode: 'copy'

    input:
    tuple val(patient), path(vcf), path(tbi), path(expr_tsv), path(hla_txt), path(ranked_tsv), path(report_html)
    path qa_script

    output:
    tuple val(patient), path("${patient}.qa_summary.txt"), emit: summary

    script:
    """
    python3 ${qa_script} \\
        --vcf ${vcf} \\
        --expr-tsv ${expr_tsv} \\
        --hla-file ${hla_txt} \\
        --ranked-tsv ${ranked_tsv} \\
        --report-html ${report_html} \\
        --out-qa ${patient}.qa_summary.txt
    """
}
