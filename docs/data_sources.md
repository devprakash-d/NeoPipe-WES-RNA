# Public Benchmark Datasets & References

## Paired Tumor-Normal WES + Tumor RNA-seq
- **Cell Line Pair:** HCC1395 (triple-negative breast cancer, TP53-mutant) + HCC1395BL (matched normal B-lymphoblastoid cell line)
- **Fast Test Subset (chr6 HLA locus + chr17 TP53/BRCA1/ERBB2):** Griffith Lab Precision Medicine archive (`https://genomedata.org/pmbio-workshop/fastqs/all/`)
- **Full Benchmark Archive (SEQC2 Somatic Mutation Working Group):** ENA/SRA Study `SRP162370` (`https://www.ebi.ac.uk/ena/browser/view/SRP162370`)
- **SEQC2 High-Confidence Somatic Truth VCF:** `ftp://ftp-trace.ncbi.nlm.nih.gov/seqc/ftp/Somatic_Mutation_WG/`

## Reference Genome
- **Assembly:** `GRCh38_full_analysis_set_plus_decoy_hla.fa` (1000 Genomes FTP — includes decoy sequences and HLA alt contigs for accurate HLA typing)
- **Gene Annotation:** GRCh38 GENCODE / Ensembl GTF
