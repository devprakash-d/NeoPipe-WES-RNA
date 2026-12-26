process FASTP {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::fastp=0.23.4"
    container "quay.io/biocontainers/fastp:0.23.4--hadf994f_2"

    publishDir "${params.outdir}/qc/fastp", mode: 'copy', pattern: '*.{json,html}'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_R{1,2}.trimmed.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}.fastp.json"),              emit: json
    tuple val(meta), path("${meta.id}.fastp.html"),              emit: html

    script:
    """
    fastp \\
        --in1 ${reads[0]} \\
        --in2 ${reads[1]} \\
        --out1 ${meta.id}_R1.trimmed.fastq.gz \\
        --out2 ${meta.id}_R2.trimmed.fastq.gz \\
        --detect_adapter_for_pe \\
        --trim_poly_g \\
        --qualified_quality_phred 20 \\
        --length_required 50 \\
        --thread ${task.cpus} \\
        --json ${meta.id}.fastp.json \\
        --html ${meta.id}.fastp.html
    """
}
