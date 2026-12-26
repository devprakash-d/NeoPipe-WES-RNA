#!/usr/bin/env python3
"""Quantify gene-level TPM and verify mutant allele expression (RNA VAF) from STAR BAM + Mutect2 VCF."""
import argparse
import re
from collections import defaultdict
import pysam


def parse_gtf_exons(gtf_path: str):
    exons = defaultdict(list)
    gene_chrom = {}
    with open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "exon":
                continue
            chrom, start, end, attr = parts[0], int(parts[3]) - 1, int(parts[4]), parts[8]
            m = re.search(r'gene_name "([^"]+)"', attr) or re.search(r'gene_id "([^"]+)"', attr)
            if not m:
                continue
            gene = m.group(1)
            exons[gene].append((start, end))
            gene_chrom[gene] = chrom
    return exons, gene_chrom


def compute_gene_tpm(bam_path: str, exons: dict, gene_chrom: dict):
    bam = pysam.AlignmentFile(bam_path, "rb")
    rpk = {}
    counts = {}
    for gene, intervals in exons.items():
        chrom = gene_chrom[gene]
        merged_len = sum(e - s for s, e in intervals)
        seen_reads = set()
        for s, e in intervals:
            for read in bam.fetch(chrom, s, e):
                if not read.is_unmapped and not read.is_secondary and not read.is_supplementary:
                    seen_reads.add(read.query_name)
        counts[gene] = len(seen_reads)
        rpk[gene] = counts[gene] / (merged_len / 1000.0) if merged_len > 0 else 0.0
    bam.close()

    total_rpk = sum(rpk.values())
    tpm = {g: (v / total_rpk * 1e6 if total_rpk > 0 else 0.0) for g, v in rpk.items()}
    return counts, tpm


def find_gene_at_pos(chrom: str, pos0: int, exons: dict, gene_chrom: dict):
    for gene, intervals in exons.items():
        if gene_chrom[gene] != chrom:
            continue
        for s, e in intervals:
            if s <= pos0 < e:
                return gene
    return "INTERGENIC"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--patient", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--rna-bam", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--min-rna-alt", type=int, default=2)
    ap.add_argument("--min-tpm", type=float, default=1.0)
    ap.add_argument("--out-variants", required=True)
    ap.add_argument("--out-tpm", required=True)
    args = ap.parse_args()

    exons, gene_chrom = parse_gtf_exons(args.gtf)
    gene_counts, gene_tpm = compute_gene_tpm(args.rna_bam, exons, gene_chrom)

    with open(args.out_tpm, "w") as tf:
        tf.write("patient\tgene\trna_fragments\ttpm\n")
        for g in sorted(gene_tpm):
            tf.write(f"{args.patient}\t{g}\t{gene_counts[g]}\t{gene_tpm[g]:.2f}\n")

    vcf = pysam.VariantFile(args.vcf)
    tumor_sample = [s for s in vcf.header.samples if "tumor" in s.lower()]
    tumor_sample = tumor_sample[0] if tumor_sample else vcf.header.samples[0]

    bam = pysam.AlignmentFile(args.rna_bam, "rb")
    with open(args.out_variants, "w") as out:
        out.write(
            "patient\tchrom\tpos\tref\talt\tgene\tdna_dp\tdna_alt\tdna_vaf\t"
            "rna_dp\trna_ref\trna_alt\trna_vaf\tgene_tpm\texpressed_pass\n"
        )
        for rec in vcf:
            chrom, pos, ref, alt = rec.chrom, rec.pos, rec.ref, rec.alts[0]
            ts = rec.samples[tumor_sample]
            ad = ts.get("AD", (0, 0))
            dna_ref, dna_alt = int(ad[0]), int(ad[1])
            dna_dp = dna_ref + dna_alt
            dna_vaf = dna_alt / dna_dp if dna_dp > 0 else 0.0

            rna_ref = 0
            rna_alt = 0
            rna_dp = 0
            for col in bam.pileup(chrom, pos - 1, pos, truncate=True, stepper="nofilter", min_base_quality=20):
                if col.reference_pos == pos - 1:
                    for pr in col.pileups:
                        if pr.is_del or pr.is_refskip or pr.query_position is None:
                            continue
                        base = pr.alignment.query_sequence[pr.query_position].upper()
                        rna_dp += 1
                        if base == ref.upper():
                            rna_ref += 1
                        elif base == alt.upper():
                            rna_alt += 1

            rna_vaf = rna_alt / rna_dp if rna_dp > 0 else 0.0
            gene = find_gene_at_pos(chrom, pos - 1, exons, gene_chrom)
            tpm_val = gene_tpm.get(gene, 0.0)
            expressed = (rna_alt >= args.min_rna_alt) and (tpm_val >= args.min_tpm)

            out.write(
                f"{args.patient}\t{chrom}\t{pos}\t{ref}\t{alt}\t{gene}\t"
                f"{dna_dp}\t{dna_alt}\t{dna_vaf:.4f}\t"
                f"{rna_dp}\t{rna_ref}\t{rna_alt}\t{rna_vaf:.4f}\t"
                f"{tpm_val:.2f}\t{expressed}\n"
            )
    bam.close()


if __name__ == "__main__":
    main()
