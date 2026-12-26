process STAR_ALIGN {
    tag "${meta.id}"
    label 'process_high'

    conda "bioconda::star=2.7.11b bioconda::samtools=1.20"
    container "quay.io/biocontainers/mulled-v2-1fa26d1ce03c295fe2fdcf85831a92fbcbd7e8c2:1df389393721fc66f3fd8778ad938ac711951107-0"

    publishDir "${params.outdir}/align/rna", mode: 'copy', pattern: '*.Log.final.out'

    input:
    tuple val(meta), path(reads)
    path fasta
    path gtf

    output:
    tuple val(meta), path("${meta.id}.Aligned.sortedByCoord.out.bam"), path("${meta.id}.Aligned.sortedByCoord.out.bam.bai"), emit: bam
    tuple val(meta), path("${meta.id}.Log.final.out"),                                                                        emit: log

    script:
    """
    GENOME_LEN=\$(grep -v '^>' ${fasta} | tr -d '\\n' | wc -c)
    SA_NBASES=\$(python3 -c "import math; print(min(14, max(4, int(math.log2(max(100, \${GENOME_LEN}))/2 - 1))))")

    mkdir -p star_idx
    STAR --runThreadN ${task.cpus} \\
        --runMode genomeGenerate \\
        --genomeDir star_idx \\
        --genomeFastaFiles ${fasta} \\
        --sjdbGTFfile ${gtf} \\
        --sjdbOverhang 99 \\
        --genomeSAindexNbases \${SA_NBASES}

    STAR --runThreadN ${task.cpus} \\
        --genomeDir star_idx \\
        --readFilesIn ${reads[0]} ${reads[1]} \\
        --readFilesCommand gunzip -c \\
        --outSAMtype BAM SortedByCoordinate \\
        --outFileNamePrefix ${meta.id}.

    samtools index ${meta.id}.Aligned.sortedByCoord.out.bam
    """
}
