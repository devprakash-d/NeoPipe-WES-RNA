process ANNOTATE_PEPTIDES {
    tag "${patient}"
    label 'process_low'

    publishDir "${params.outdir}/peptides", mode: 'copy'

    input:
    tuple val(patient), path(expr_tsv)
    path fasta
    path gtf

    output:
    tuple val(patient), path("${patient}.candidate_peptides.tsv"), emit: peptides

    script:
    """
    annotate_and_extract_peptides.py \\
        --expr-tsv ${expr_tsv} \\
        --fasta ${fasta} \\
        --gtf ${gtf} \\
        --lengths ${params.peptide_lengths} \\
        --out-peptides ${patient}.candidate_peptides.tsv
    """
}
