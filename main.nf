#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { FASTQC          } from './modules/local/fastqc'
include { FASTP           } from './modules/local/fastp'
include { REF_INDEX       } from './modules/local/ref_index'
include { BWA_ALIGN       } from './modules/local/bwa_align'
include { GATK_PREPROCESS } from './modules/local/gatk_preprocess'
include { GATK_MUTECT2    } from './modules/local/gatk_mutect2'

workflow {
    // Parse patient-level samplesheet and emit 3 tagged libraries per patient
    ch_reads = Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .flatMap { row ->
            [
                [
                    [ id: "${row.patient}_tumor_wes",  patient: row.patient, assay: 'tumor_wes'  ],
                    [ file(row.tumor_wes_r1, checkIfExists: true),  file(row.tumor_wes_r2, checkIfExists: true)  ]
                ],
                [
                    [ id: "${row.patient}_normal_wes", patient: row.patient, assay: 'normal_wes' ],
                    [ file(row.normal_wes_r1, checkIfExists: true), file(row.normal_wes_r2, checkIfExists: true) ]
                ],
                [
                    [ id: "${row.patient}_tumor_rna",  patient: row.patient, assay: 'tumor_rna'  ],
                    [ file(row.tumor_rna_r1, checkIfExists: true),  file(row.tumor_rna_r2, checkIfExists: true)  ]
                ]
            ]
        }

    // Phase 2: Raw read QC and adapter/quality trimming
    FASTQC(ch_reads)
    FASTP(ch_reads)

    // Split trimmed reads into DNA (WES) vs. RNA streams
    ch_dna_reads = FASTP.out.reads.filter { meta, reads -> meta.assay in ['tumor_wes', 'normal_wes'] }
    ch_rna_reads = FASTP.out.reads.filter { meta, reads -> meta.assay == 'tumor_rna' }

    // Phase 3: Reference indexing, BWA-MEM alignment & GATK4 MarkDuplicates/BQSR
    ch_fasta = Channel.fromPath(params.fasta, checkIfExists: true)
    REF_INDEX(ch_fasta)

    BWA_ALIGN(
        ch_dna_reads,
        REF_INDEX.out.fasta.first(),
        REF_INDEX.out.bwa_idx.first()
    )

    GATK_PREPROCESS(
        BWA_ALIGN.out.bam,
        REF_INDEX.out.fasta.first(),
        REF_INDEX.out.fai.first(),
        REF_INDEX.out.dict.first()
    )

    // Phase 4: Pair Tumor + Normal BAMs by patient ID and run Mutect2 somatic calling
    ch_tumor_bam = GATK_PREPROCESS.out.bam
        .filter { meta, bam, bai -> meta.assay == 'tumor_wes' }
        .map    { meta, bam, bai -> [ meta.patient, meta.id, bam, bai ] }

    ch_normal_bam = GATK_PREPROCESS.out.bam
        .filter { meta, bam, bai -> meta.assay == 'normal_wes' }
        .map    { meta, bam, bai -> [ meta.patient, meta.id, bam, bai ] }

    ch_paired_wes = ch_tumor_bam.join(ch_normal_bam)
    ch_intervals  = Channel.fromPath(params.intervals_bed, checkIfExists: true)

    GATK_MUTECT2(
        ch_paired_wes,
        REF_INDEX.out.fasta.first(),
        REF_INDEX.out.fai.first(),
        REF_INDEX.out.dict.first(),
        ch_intervals.first()
    )
}
