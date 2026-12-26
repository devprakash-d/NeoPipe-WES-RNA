process BWA_ALIGN {
    tag "${meta.id}"
    label 'process_medium'

    conda "bioconda::bwa=0.7.18 bioconda::samtools=1.20"
    container "quay.io/biocontainers/mulled-v2-fe8faa35dbf6dc65a0f7f5d4ea12e31a79f73e40:219b6c272b25e7e642ae3ff0bf0c5c81a5135ab4-0"

    input:
    tuple val(meta), path(reads)
    path fasta
    path bwa_idx

    output:
    tuple val(meta), path("${meta.id}.sorted.bam"), path("${meta.id}.sorted.bam.bai"), emit: bam

    script:
    def rg = "@RG\\\\tID:${meta.id}\\\\tSM:${meta.id}\\\\tPL:ILLUMINA\\\\tLB:${meta.id}_lib1"
    """
    bwa mem -t ${task.cpus} -R "${rg}" ${fasta} ${reads[0]} ${reads[1]} \\
        | samtools sort -@ ${task.cpus} -o ${meta.id}.sorted.bam -
    samtools index ${meta.id}.sorted.bam
    """
}
