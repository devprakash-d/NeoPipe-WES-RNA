process GATK_MUTECT2 {
    tag "${patient}"
    label 'process_medium'

    conda "bioconda::gatk4=4.5.0.0 bioconda::samtools=1.20"
    container "broadinstitute/gatk:4.5.0.0"

    publishDir "${params.outdir}/variants/somatic", mode: 'copy'

    input:
    tuple val(patient), val(tumor_id), path(tumor_bam), path(tumor_bai), val(normal_id), path(normal_bam), path(normal_bai)
    path fasta
    path fai
    path dict
    path intervals_bed

    output:
    tuple val(patient), path("${patient}.somatic.pass.vcf.gz"), path("${patient}.somatic.pass.vcf.gz.tbi"), emit: vcf
    tuple val(patient), path("${patient}.filtered.vcf.gz"),     path("${patient}.unfiltered.vcf.gz.stats"),   emit: filtered_all

    script:
    def germline_arg = params.gnomad_vcf ? "--germline-resource ${params.gnomad_vcf}" : ""
    def pon_arg      = params.pon_vcf    ? "--panel-of-normals ${params.pon_vcf}"     : ""
    """
    gatk --java-options "-Xmx4g" Mutect2 \\
        -R ${fasta} \\
        -I ${tumor_bam} \\
        -I ${normal_bam} \\
        -normal ${normal_id} \\
        -L ${intervals_bed} \\
        ${germline_arg} \\
        ${pon_arg} \\
        --f1r2-tar-gz ${patient}.f1r2.tar.gz \\
        -O ${patient}.unfiltered.vcf.gz

    gatk --java-options "-Xmx4g" LearnReadOrientationModel \\
        -I ${patient}.f1r2.tar.gz \\
        -O ${patient}.read-orientation-model.tar.gz

    gatk --java-options "-Xmx4g" FilterMutectCalls \\
        -R ${fasta} \\
        -V ${patient}.unfiltered.vcf.gz \\
        --ob-priors ${patient}.read-orientation-model.tar.gz \\
        -O ${patient}.filtered.vcf.gz

    gatk --java-options "-Xmx4g" LeftAlignAndTrimVariants \\
        -R ${fasta} \\
        -V ${patient}.filtered.vcf.gz \\
        --split-multi-allelics \\
        -O ${patient}.norm.vcf.gz

    gatk --java-options "-Xmx4g" SelectVariants \\
        -R ${fasta} \\
        -V ${patient}.norm.vcf.gz \\
        --exclude-filtered true \\
        -O ${patient}.somatic.pass.vcf.gz
    """
}
