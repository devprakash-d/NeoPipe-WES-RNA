process RNA_VARIANT_EXPR {
    tag "${patient}"
    label 'process_low'

    conda "bioconda::pysam=0.22.1"
    container "quay.io/biocontainers/pysam:0.22.1--py310h804392c_2"

    publishDir "${params.outdir}/expression", mode: 'copy'

    input:
    tuple val(patient), path(vcf), path(tbi), path(rna_bam), path(rna_bai)
    path gtf

    output:
    tuple val(patient), path("${patient}.somatic_rna_expr.tsv"), emit: variant_expr
    tuple val(patient), path("${patient}.gene_tpm.tsv"),         emit: gene_tpm

    script:
    """
    rna_variant_expr.py \\
        --patient ${patient} \\
        --vcf ${vcf} \\
        --rna-bam ${rna_bam} \\
        --gtf ${gtf} \\
        --min-rna-alt ${params.min_rna_alt_reads} \\
        --min-tpm ${params.min_tpm} \\
        --out-variants ${patient}.somatic_rna_expr.tsv \\
        --out-tpm ${patient}.gene_tpm.tsv
    """
}
