# NeoPipe-WES-RNA

[[https://img.shields.io/badge/Nextflow-DSL2-23aa62?logo=nextflow&logoColor=white]](https://www.nextflow.io/)
[[https://img.shields.io/badge/Python-3.10-3776ab?logo=python&logoColor=white]](https://www.python.org/)
[[https://img.shields.io/badge/Docker-Ready-2496ed?logo=docker&logoColor=white]](containers/Dockerfile)
[[https://img.shields.io/badge/QA%20Gate-6%2F6%20PASS-16a34a]](tests/qa_validate.py)
[[https://img.shields.io/badge/License-MIT-blue.svg]](LICENSE)

An end-to-end **Nextflow DSL2** immuno-oncology pipeline integrating **paired Tumor–Normal Whole-Exome Sequencing (WES)** and **Tumor RNA-seq** to identify, validate, and prioritize personalized MHC Class I cancer neoantigen vaccine candidates.

## Architecture

```mermaid
flowchart TD
    A[Paired FASTQs: Tumor WES, Normal WES, Tumor RNA] --> B[FastQC & fastp QC/Trimming]
    B --> C[BWA-MEM Alignment & GATK4 MarkDuplicates/BQSR]
    B --> D[STAR Splice-Aware Tumor RNA Alignment]
    C --> E[GATK4 Mutect2 + Orientation Bias + PASS Filter]
    E --> F[pysam Gene TPM & Mutant Allele RNA Pileup]
    D --> F
    D --> G[Patient HLA Class I Typing - arcasHLA]
    F --> H[Spliced CDS Translation & 8-11-mer Mutant/WT Peptides]
    H --> I[MHC-I Binding & Agretopicity Scoring - MHCflurry / PSSM]
    G --> I
    I --> J[Multi-Criteria Tiering & Clinical HTML Report]
    J --> K[Automated 6-Check CI/CD QA Gate]
```

## Key Engineering Highlights

- **True Multi-Assay Integration:** Combines somatic DNA variant calling (`GATK4 Mutect2` + `LearnReadOrientationModel`) with splice-aware RNA-seq (`STAR`) and base-level mutant allele expression verification (`pysam` pileup + TPM) so transcriptionally silent mutations are eliminated.
- **Agretopicity-Aware Epitope Ranking:** Generates overlapping 8–11-mer mutant vs. wild-type peptide pairs and scores differential MHC-I binding (`wt_ic50 / mut_ic50`) across the patient's Class I HLA alleles (`HLA-A`, `HLA-B`, `HLA-C`).
- **Dual-Mode Reproducibility:** Supports `-profile conda` and `-profile docker` (with `containers/Dockerfile` packaging `pysam` + `MHCflurry`) plus a deterministic ground-truth `-profile test` suite verified by an automated 6-assertion QA gate.

## Verified Test Benchmark (`-profile test,conda`)

| Metric | Result |
| :--- | :--- |
| Somatic Recall / Precision (`Mutect2` PASS) | **100% / 100%** (`TP53_mini` 37.2% VAF, `ERBB2_mini` 33.9% VAF) |
| Germline Rejection (`BRCA1_mini` SNP) | **100% rejected** via Tumor–Normal subtraction |
| RNA Expression Gate (`pysam` + `STAR`) | `TP53_mini` **PASS** (43.4% RNA VAF), silent `ERBB2_mini` **Filtered** |
| Epitope Pairs Scored (38 peptides x 5 HLA alleles) | **190 scored**; top anchor neoantigens up to **4.46x agretopicity** |
| Automated QA Gate (`tests/qa_validate.py`) | **6 / 6 PASS** |

## Quick Start

```bash
# 1. Generate lightweight deterministic test data (~2 MB)
python3 tests/generate_test_data.py

# 2. Run the full 13-process pipeline
# Linux:
nextflow run main.nf -profile test,conda

# macOS (Apple Silicon):
CONDA_SUBDIR=osx-64 nextflow run main.nf -profile test,conda

# 3. Open the clinical HTML report
open results_test/report/HCC1395.neoantigen_report.html      # macOS
xdg-open results_test/report/HCC1395.neoantigen_report.html  # Linux
```

## Scaling to Full SEQC2 HCC1395 / GRCh38 Data

See `docs/data_sources.md` for SEQC2 (`SRP162370`) paired WES + RNA-seq accessions and GRCh38 decoy+HLA reference instructions:

```bash
nextflow run main.nf -profile docker \
  --input assets/samplesheet.csv \
  --fasta references/GRCh38_full_analysis_set_plus_decoy_hla.fa \
  --gtf references/gencode.v44.annotation.gtf \
  --gnomad_vcf references/af-only-gnomad.hg38.vcf.gz \
  --dbsnp_vcf references/dbsnp_146.hg38.vcf.gz \
  --known_indels_vcf references/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
```

## Repository Layout

```text
NeoPipe-WES-RNA/
├── main.nf                  # Master 13-process Nextflow DSL2 workflow
├── nextflow.config          # Params, Conda/Docker/test profiles & reports
├── conf/                    # Resource tiers (base.config) & test.config
├── modules/local/           # 13 DSL2 modules (QC, BWA, GATK4, STAR, HLA, MHC)
├── bin/                     # Python engines (pysam, CDS, MHCflurry, HTML)
├── containers/Dockerfile    # Reproducible Python + pysam + MHCflurry image
├── assets/samplesheet.csv   # Paired Tumor/Normal WES + Tumor RNA manifest
├── docs/data_sources.md     # SEQC2 (SRP162370) & GRCh38 decoy+HLA sources
├── tests/                   # Synthetic chr17 generator & 6-check QA gate
├── LICENSE                  # MIT License
└── README.md                # Pipeline documentation & benchmark summary
```
