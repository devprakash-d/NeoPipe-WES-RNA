#!/usr/bin/env python3
"""Annotate expressed somatic SNVs on spliced CDS and extract 8-11-mer mutant vs. WT peptide pairs."""
import argparse
import csv
import re
from collections import defaultdict

CODON_TABLE = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}

def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]

def read_fasta(fasta_path: str) -> dict:
    seqs = {}
    name, buf = None, []
    with open(fasta_path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if name:
            seqs[name] = "".join(buf).upper()
    return seqs

def parse_gtf_cds(gtf_path: str):
    cds = defaultdict(list)
    meta = {}
    with open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "CDS":
                continue
            chrom, start, end, strand, attr = parts[0], int(parts[3]) - 1, int(parts[4]), parts[6], parts[8]
            m = re.search(r'gene_name "([^"]+)"', attr) or re.search(r'gene_id "([^"]+)"', attr)
            if not m:
                continue
            gene = m.group(1)
            cds[gene].append((start, end))
            meta[gene] = (chrom, strand)
    for g in cds:
        cds[g].sort(reverse=(meta[g][1] == "-"))
    return cds, meta

def translate(dna: str) -> str:
    return "".join(CODON_TABLE.get(dna[i:i+3], "X") for i in range(0, len(dna) - 2, 3))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--expr-tsv", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--lengths", default="8,9,10,11")
    ap.add_argument("--out-peptides", required=True)
    args = ap.parse_args()

    lengths = [int(x) for x in args.lengths.split(",")]
    genome = read_fasta(args.fasta)
    cds_map, gene_meta = parse_gtf_cds(args.gtf)

    out_cols = [
        "patient", "gene", "chrom", "pos", "ref", "alt",
        "dna_vaf", "rna_alt", "rna_vaf", "gene_tpm",
        "consequence", "codon_change", "aa_change",
        "peptide_len", "mut_pos_in_pep", "mut_peptide", "wt_peptide"
    ]

    rows_written = 0
    with open(args.expr_tsv) as inf, open(args.out_peptides, "w", newline="") as outf:
        reader = csv.DictReader(inf, delimiter="\t")
        writer = csv.DictWriter(outf, fieldnames=out_cols, delimiter="\t")
        writer.writeheader()

        for row in reader:
            if row["expressed_pass"].strip().lower() != "true":
                continue
            gene = row["gene"]
            if gene not in cds_map:
                continue
            chrom, strand = gene_meta[gene]
            pos0 = int(row["pos"]) - 1
            ref, alt = row["ref"].upper(), row["alt"].upper()
            if len(ref) != 1 or len(alt) != 1:
                continue

            # Build spliced CDS and map genomic pos0 -> CDS index
            wt_cds_parts = []
            cds_idx = None
            offset = 0
            for s, e in cds_map[gene]:
                seg = genome[chrom][s:e]
                if strand == "-":
                    if s <= pos0 < e:
                        cds_idx = offset + (e - 1 - pos0)
                    wt_cds_parts.append(revcomp(seg))
                else:
                    if s <= pos0 < e:
                        cds_idx = offset + (pos0 - s)
                    wt_cds_parts.append(seg)
                offset += (e - s)

            if cds_idx is None:
                continue

            wt_cds = "".join(wt_cds_parts)
            mut_base = revcomp(alt) if strand == "-" else alt
            mut_cds = wt_cds[:cds_idx] + mut_base + wt_cds[cds_idx + 1:]

            codon_i = cds_idx // 3
            wt_codon = wt_cds[codon_i * 3 : codon_i * 3 + 3]
            mut_codon = mut_cds[codon_i * 3 : codon_i * 3 + 3]
            wt_aa = CODON_TABLE.get(wt_codon, "X")
            mut_aa = CODON_TABLE.get(mut_codon, "X")

            if wt_aa == mut_aa:
                continue  # Skip synonymous variants
            if mut_aa == "*":
                continue  # Skip nonsense/stop_gained for SNV peptide windowing

            wt_prot = translate(wt_cds)
            mut_prot = translate(mut_cds)
            aa_change = f"p.{wt_aa}{codon_i + 1}{mut_aa}"

            for k in lengths:
                start_min = max(0, codon_i - k + 1)
                start_max = min(codon_i, len(mut_prot) - k)
                for st in range(start_min, start_max + 1):
                    mut_pep = mut_prot[st : st + k]
                    wt_pep = wt_prot[st : st + k]
                    if "*" in mut_pep or mut_pep == wt_pep:
                        continue
                    writer.writerow({
                        "patient": row["patient"],
                        "gene": gene,
                        "chrom": chrom,
                        "pos": row["pos"],
                        "ref": ref,
                        "alt": alt,
                        "dna_vaf": row["dna_vaf"],
                        "rna_alt": row["rna_alt"],
                        "rna_vaf": row["rna_vaf"],
                        "gene_tpm": row["gene_tpm"],
                        "consequence": "missense_variant",
                        "codon_change": f"{wt_codon}>{mut_codon}",
                        "aa_change": aa_change,
                        "peptide_len": k,
                        "mut_pos_in_pep": (codon_i - st) + 1,
                        "mut_peptide": mut_pep,
                        "wt_peptide": wt_pep,
                    })
                    rows_written += 1

    print(f"Extracted {rows_written} mutant/WT peptide pairs.")

if __name__ == "__main__":
    main()
