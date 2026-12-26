process REF_INDEX {
    tag "${fasta.baseName}"
    label 'process_low'

    conda "bioconda::bwa=0.7.18 bioconda::samtools=1.20 bioconda::gatk4=4.5.0.0"
    container "quay.io/biocontainers/mulled-v2-fe8faa35dbf6dc65a0f7f5d4ea12e31a79f73e40:219b6c272b25e7e642ae3ff0bf0c5c81a5135ab4-0"

    input:
    path fasta

    output:
    path fasta,                         emit: fasta
    path "${fasta}.fai",                emit: fai
    path "${fasta.baseName}.dict",      emit: dict
    path "${fasta}.{amb,ann,bwt,pac,sa}", emit: bwa_idx

    script:
    """
    bwa index ${fasta}
    samtools faidx ${fasta}
    gatk --java-options "-Xmx4g" CreateSequenceDictionary \\
        -R ${fasta} \\
        -O ${fasta.baseName}.dict
    """
}
