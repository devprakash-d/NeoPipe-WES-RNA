#!/usr/bin/env python3
"""Generate deterministic ~5 MB paired Tumor WES, Normal WES, and Tumor RNA-seq test FASTQs."""
import gzip
import os
import random
from pathlib import Path

random.seed(42)

ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
CODONS = [
    "GCT","GCC","GCA","TGT","GAT","GAC","GAA","GAG","TTT","TTC",
    "GGT","GGC","CAT","CAC","ATT","ATC","AAA","AAG","CTG","CTC",
    "ATG","AAT","AAC","CCT","CCC","CAA","CAG","CGT","CGC","TCT",
    "TCC","ACT","ACC","GTT","GTC","TGG","TAT","TAC"
]

def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]

def rand_dna(n: int) -> str:
    return "".join(random.choices("ACGT", weights=[0.26, 0.24, 0.24, 0.26], k=n))

def make_cds_exon(n_codons: int, start_atg: bool = False) -> str:
    seq = ["ATG"] if start_atg else []
    seq.extend(random.choices(CODONS, k=n_codons - (1 if start_atg else 0)))
    return "".join(seq)

def make_qual(length: int, low_tail: bool = False) -> str:
    quals = [random.choice("GHIJJ") for _ in range(length)]
    if low_tail and length > 15:
        for i in range(length - 12, length):
            quals[i] = random.choice("#$%&'()012")
    return "".join(quals)

def add_seq_errors(seq: str, rate: float = 0.002) -> str:
    bases = list(seq)
    for i in range(len(bases)):
        if random.random() < rate:
            bases[i] = random.choice([b for b in "ACGT" if b != bases[i]])
    return "".join(bases)

def main():
    Path("references").mkdir(exist_ok=True)
    Path("data/fastq").mkdir(parents=True, exist_ok=True)
    Path("tests").mkdir(exist_ok=True)

    # 1. Build 60 kb mini chr17 with 3 realistic 3-exon genes
    genome = list(rand_dna(60000))
    genes = {
        "TP53_mini":  [(5000, 5300), (6500, 6800), (8000, 8300)],
        "ERBB2_mini": [(20000, 20300), (21500, 21800), (23000, 23300)],
        "BRCA1_mini": [(35000, 35300), (36500, 36800), (38000, 38300)],
    }

    for gene, exons in genes.items():
        for idx, (start, end) in enumerate(exons):
            cds = make_cds_exon((end - start) // 3, start_atg=(idx == 0))
            genome[start:end] = list(cds)

    # Plant known codons at exact coordinates for deterministic missense mutations
    # 1) TP53_mini somatic expressed: pos 5150 (1-based 5151) CGT (Arg) -> CAT (His)
    genome[5149:5152] = list("CGT")
    # 2) ERBB2_mini somatic unexpressed: pos 20150 (1-based 20151) GGT (Gly) -> GAT (Asp)
    genome[20149:20152] = list("GGT")
    # 3) BRCA1_mini germline SNP: pos 35150 (1-based 35151) GAA (Glu) -> AAA (Lys)
    genome[35149:35152] = list("GAA")

    ref_seq = "".join(genome)

    # Write FASTA
    with open("references/mini_chr17.fa", "w") as fa:
        fa.write(">chr17\n")
        for i in range(0, len(ref_seq), 80):
            fa.write(ref_seq[i:i+80] + "\n")

    # Write GTF & Target BED
    with open("references/mini_chr17.gtf", "w") as gtf, open("references/mini_targets.bed", "w") as bed:
        for gene, exons in genes.items():
            g_start, g_end = exons[0][0] + 1, exons[-1][1]
            attr = f'gene_id "{gene}"; gene_name "{gene}"; transcript_id "{gene}.1";'
            gtf.write(f"chr17\tNeoPipe\tgene\t{g_start}\t{g_end}\t.\t+\t.\t{attr}\n")
            gtf.write(f"chr17\tNeoPipe\ttranscript\t{g_start}\t{g_end}\t.\t+\t.\t{attr}\n")
            for idx, (s, e) in enumerate(exons, 1):
                gtf.write(f'chr17\tNeoPipe\texon\t{s+1}\t{e}\t.\t+\t.\t{attr} exon_number "{idx}";\n')
                gtf.write(f'chr17\tNeoPipe\tCDS\t{s+1}\t{e}\t.\t+\t0\t{attr} exon_number "{idx}";\n')
                bed.write(f"chr17\t{s}\t{e}\t{gene}_exon{idx}\n")

    # Write ground-truth table for automated QA benchmarking
    with open("tests/truth_variants.tsv", "w") as tv:
        tv.write("gene\tchrom\tpos_1based\tref\talt\tclass\texpected_in_rna\n")
        tv.write("TP53_mini\tchr17\t5151\tG\tA\tsomatic_expressed\tyes\n")
        tv.write("ERBB2_mini\tchr17\t20151\tG\tA\tsomatic_unexpressed\tno\n")
        tv.write("BRCA1_mini\tchr17\t35150\tG\tA\tgermline_het\tyes\n")

    def write_wes_pair(prefix: str, n_pairs: int, muts: dict):
        r1_path = f"data/fastq/{prefix}_R1.fastq.gz"
        r2_path = f"data/fastq/{prefix}_R2.fastq.gz"
        all_exons = [ex for exs in genes.values() for ex in exs]
        with gzip.open(r1_path, "wt") as f1, gzip.open(r2_path, "wt") as f2:
            for i in range(1, n_pairs + 1):
                s, e = random.choice(all_exons)
                frag_len = random.randint(180, 260)
                f_start = max(0, random.randint(s - 40, e - frag_len + 40))
                frag = list(ref_seq[f_start:f_start + frag_len])
                for m_pos, (alt_base, vaf) in muts.items():
                    if f_start <= m_pos < f_start + frag_len and random.random() < vaf:
                        frag[m_pos - f_start] = alt_base
                frag_s = "".join(frag)
                r1 = add_seq_errors(frag_s[:100])
                r2 = add_seq_errors(revcomp(frag_s[-100:]))
                if random.random() < 0.5:
                    r1, r2 = r2, r1
                low_tail = random.random() < 0.12
                if random.random() < 0.08:
                    cut = random.randint(72, 88)
                    r1 = r1[:cut] + ADAPTER[:100 - cut]
                    r2 = r2[:cut] + ADAPTER[:100 - cut]
                f1.write(f"@{prefix}_{i}/1\n{r1}\n+\n{make_qual(100, low_tail)}\n")
                f2.write(f"@{prefix}_{i}/2\n{r2}\n+\n{make_qual(100, low_tail)}\n")

    def write_rna_pair(prefix: str, n_pairs: int):
        r1_path = f"data/fastq/{prefix}_R1.fastq.gz"
        r2_path = f"data/fastq/{prefix}_R2.fastq.gz"
        # Express TP53_mini (with somatic mut) and BRCA1_mini (germline); keep ERBB2_mini silent!
        tx_seqs = {}
        for gene in ("TP53_mini", "BRCA1_mini"):
            tx_seqs[gene] = "".join(ref_seq[s:e] for s, e in genes[gene])
        with gzip.open(r1_path, "wt") as f1, gzip.open(r2_path, "wt") as f2:
            for i in range(1, n_pairs + 1):
                gene = random.choices(["TP53_mini", "BRCA1_mini"], weights=[0.65, 0.35])[0]
                tx = list(tx_seqs[gene])
                if gene == "TP53_mini" and random.random() < 0.45:
                    tx[150] = "A"  # 5150 - 5000 = 150
                if gene == "BRCA1_mini" and random.random() < 0.50:
                    tx[149] = "A"  # 35149 - 35000 = 149
                tx_s = "".join(tx)
                frag_len = random.randint(180, 260)
                f_start = random.randint(0, len(tx_s) - frag_len)
                frag_s = tx_s[f_start:f_start + frag_len]
                r1 = add_seq_errors(frag_s[:100])
                r2 = add_seq_errors(revcomp(frag_s[-100:]))
                if random.random() < 0.5:
                    r1, r2 = r2, r1
                low_tail = random.random() < 0.10
                if random.random() < 0.08:
                    cut = random.randint(72, 88)
                    r1 = r1[:cut] + ADAPTER[:100 - cut]
                    r2 = r2[:cut] + ADAPTER[:100 - cut]
                f1.write(f"@{prefix}_{i}/1\n{r1}\n+\n{make_qual(100, low_tail)}\n")
                f2.write(f"@{prefix}_{i}/2\n{r2}\n+\n{make_qual(100, low_tail)}\n")

    write_wes_pair("HCC1395_WES", 2000, {5150: ("A", 0.40), 20150: ("A", 0.35), 35149: ("A", 0.50)})
    write_wes_pair("HCC1395BL_WES", 2000, {35149: ("A", 0.50)})
    write_rna_pair("HCC1395_RNA", 2000)
    print("Generated mini chr17 reference and 6 paired-end FASTQ files successfully.")

if __name__ == "__main__":
    main()
