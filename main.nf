#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { FASTQC } from './modules/local/fastqc'
include { FASTP  } from './modules/local/fastp'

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
}
