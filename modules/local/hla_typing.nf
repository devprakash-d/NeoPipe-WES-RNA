process HLA_TYPING {
    tag "${patient}"
    label 'process_low'

    publishDir "${params.outdir}/hla", mode: 'copy'

    input:
    tuple val(patient), path(rna_bam), path(rna_bai)

    output:
    tuple val(patient), path("${patient}.hla_class1.txt"), emit: alleles

    script:
    if (params.hla_alleles)
    """
    echo "${params.hla_alleles}" | tr ',' '\\n' > ${patient}.hla_class1.txt
    """
    else
    """
    # Production GRCh38/chr6 mode using arcasHLA on Tumor RNA-seq BAM
    arcasHLA extract ${rna_bam} -o . -t ${task.cpus} --paired
    arcasHLA genotype *.fq.gz -g A,B,C -o . -t ${task.cpus}
    python3 -c "import json, glob; d=json.load(open(glob.glob('*.genotype.json')[0])); print('\\n'.join(['HLA-'+a for v in d.values() for a in v]))" > ${patient}.hla_class1.txt
    """
}
