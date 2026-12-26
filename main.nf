#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { FASTQC            } from './modules/local/fastqc'
include { FASTP             } from './modules/local/fastp'
include { REF_INDEX         } from './modules/local/ref_index'
include { BWA_ALIGN         } from './modules/local/bwa_align'
include { GATK_PREPROCESS   } from './modules/local/gatk_preprocess'
include { GATK_MUTECT2      } from './modules/local/gatk_mutect2'
include { STAR_ALIGN        } from './modules/local/star_align'
include { RNA_VARIANT_EXPR  } from './modules/local/rna_variant_expr'
include { HLA_TYPING        } from './modules/local/hla_typing'
include { ANNOTATE_PEPTIDES } from './modules/local/annotate_peptides'
include { MHC_PREDICT       } from './modules/local/mhc_predict'
include { PRIORITIZE_REPORT } from './modules/local/prioritize_report'
include { QA_GATE           } from './modules/local/qa_gate'

workflow {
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

    // Phase 2: Read QC & trimming
    FASTQC(ch_reads)
    FASTP(ch_reads)

    ch_dna_reads = FASTP.out.reads.filter { meta, reads -> meta.assay in ['tumor_wes', 'normal_wes'] }
    ch_rna_reads = FASTP.out.reads.filter { meta, reads -> meta.assay == 'tumor_rna' }

    // Phase 3: Reference indexing, DNA alignment & GATK4 preprocessing
    ch_fasta = Channel.fromPath(params.fasta, checkIfExists: true)
    ch_gtf   = Channel.fromPath(params.gtf,   checkIfExists: true)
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

    // Phase 4: Paired Tumor-Normal Mutect2 somatic calling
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

    // Phase 5: Splice-aware Tumor RNA-seq alignment + TPM & mutant allele expression
    STAR_ALIGN(
        ch_rna_reads,
        REF_INDEX.out.fasta.first(),
        ch_gtf.first()
    )

    ch_rna_bam_by_patient = STAR_ALIGN.out.bam
        .map { meta, bam, bai -> [ meta.patient, bam, bai ] }

    ch_vcf_plus_rna = GATK_MUTECT2.out.vcf.join(ch_rna_bam_by_patient)

    RNA_VARIANT_EXPR(
        ch_vcf_plus_rna,
        ch_gtf.first()
    )

    // Phase 6: Patient HLA Class I typing + CDS annotation & 8-11-mer peptide extraction
    HLA_TYPING(ch_rna_bam_by_patient)

    ANNOTATE_PEPTIDES(
        RNA_VARIANT_EXPR.out.variant_expr,
        REF_INDEX.out.fasta.first(),
        ch_gtf.first()
    )

    // Phase 7: MHC Class I binding affinity & agretopicity scoring
    ch_peptides_and_hla = ANNOTATE_PEPTIDES.out.peptides.join(HLA_TYPING.out.alleles)
    MHC_PREDICT(ch_peptides_and_hla)

    // Phase 8: Clinical prioritization, HTML report & automated 6-check QA gate
    ch_for_report = MHC_PREDICT.out.predictions
        .join(RNA_VARIANT_EXPR.out.variant_expr)
        .join(HLA_TYPING.out.alleles)

    PRIORITIZE_REPORT(ch_for_report)

    ch_for_qa = GATK_MUTECT2.out.vcf
        .join(RNA_VARIANT_EXPR.out.variant_expr)
        .join(HLA_TYPING.out.alleles)
        .join(PRIORITIZE_REPORT.out.ranked)
        .join(PRIORITIZE_REPORT.out.html)

    QA_GATE(ch_for_qa, file("${projectDir}/tests/qa_validate.py", checkIfExists: true))
}
