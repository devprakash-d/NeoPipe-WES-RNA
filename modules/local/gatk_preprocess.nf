process GATK_PREPROCESS {
    tag "${meta.id}"
    label 'process_medium'

    conda "bioconda::gatk4=4.5.0.0 bioconda::samtools=1.20"
    container "broadinstitute/gatk:4.5.0.0"

    publishDir "${params.outdir}/align/wes", mode: 'copy', pattern: '*.{metrics.txt,flagstat.txt}'

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta
    path fai
    path dict

    output:
    tuple val(meta), path("${meta.id}.ready.bam"), path("${meta.id}.ready.bam.bai"), emit: bam
    tuple val(meta), path("${meta.id}.markdup.metrics.txt"),                          emit: metrics
    tuple val(meta), path("${meta.id}.flagstat.txt"),                                 emit: flagstat

    script:
    def run_bqsr = (params.dbsnp_vcf && params.known_indels_vcf)
    if (run_bqsr)
    """
    gatk --java-options "-Xmx4g" MarkDuplicates \\
        -I ${bam} \\
        -O ${meta.id}.markdup.bam \\
        -M ${meta.id}.markdup.metrics.txt \\
        --CREATE_INDEX true

    gatk --java-options "-Xmx4g" BaseRecalibrator \\
        -R ${fasta} \\
        -I ${meta.id}.markdup.bam \\
        --known-sites ${params.dbsnp_vcf} \\
        --known-sites ${params.known_indels_vcf} \\
        -O ${meta.id}.recal.table

    gatk --java-options "-Xmx4g" ApplyBQSR \\
        -R ${fasta} \\
        -I ${meta.id}.markdup.bam \\
        --bqsr-recal-file ${meta.id}.recal.table \\
        -O ${meta.id}.ready.bam

    samtools index ${meta.id}.ready.bam
    samtools flagstat ${meta.id}.ready.bam > ${meta.id}.flagstat.txt
    """
    else
    """
    gatk --java-options "-Xmx4g" MarkDuplicates \\
        -I ${bam} \\
        -O ${meta.id}.ready.bam \\
        -M ${meta.id}.markdup.metrics.txt \\
        --CREATE_INDEX true

    samtools index ${meta.id}.ready.bam
    samtools flagstat ${meta.id}.ready.bam > ${meta.id}.flagstat.txt
    """
}
