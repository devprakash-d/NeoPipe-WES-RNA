#!/usr/bin/env python3
"""Predict MHC Class I binding affinity (IC50 nM) and agretopicity for mutant vs. WT peptides."""
import argparse
import csv
import math

# Allele-specific MHC-I P2 and C-terminal (P-omega) anchor preferences (curated IEDB/NetMHC motifs)
ALLELE_MOTIFS = {
    "HLA-A*29:02": {"p2": set("EFILM"), "p_end": set("YFL")},
    "HLA-B*08:01": {"p2": set("LRK"),   "p_end": set("LFIKV")},
    "HLA-B*45:01": {"p2": set("ED"),    "p_end": set("AFVLI")},
    "HLA-C*06:02": {"p2": set("RYK"),   "p_end": set("LFYIV")},
    "HLA-C*07:01": {"p2": set("RYH"),   "p_end": set("YFLIM")},
}
HYDROPHOBIC = set("AILMFWVY")


def score_biophysical_ic50(peptide: str, allele: str) -> float:
    """Deterministic allele-anchor biophysical IC50 (nM) fallback when MHCflurry is not installed."""
    motif = ALLELE_MOTIFS.get(allele, {"p2": set("LMIVQ"), "p_end": set("VLIFY")})
    score = 0.0
    # Length preference (9-mers are canonical Class I optimum)
    score += {9: 1.4, 10: 0.9, 8: 0.7, 11: 0.4}.get(len(peptide), 0.2)
    # Primary anchor P2
    if len(peptide) >= 2 and peptide[1] in motif["p2"]:
        score += 2.2
    elif len(peptide) >= 2 and peptide[1] in HYDROPHOBIC:
        score += 0.7
    # Primary C-terminal anchor P-omega
    if peptide[-1] in motif["p_end"]:
        score += 2.6
    elif peptide[-1] in HYDROPHOBIC:
        score += 0.9
    # Secondary auxiliary anchor (P3/P5) + net hydrophobic core
    if len(peptide) >= 3 and peptide[2] in HYDROPHOBIC:
        score += 0.5
    hydro_frac = sum(aa in HYDROPHOBIC for aa in peptide) / len(peptide)
    score += 1.2 * hydro_frac
    # Map score (0..8) monotonically to realistic IC50 range (~15 nM to ~18,000 nM)
    ic50 = 18000.0 * math.exp(-0.88 * score)
    return round(max(10.0, min(25000.0, ic50)), 2)


def run_mhcflurry(peptides: list, alleles: list):
    """Run neural-network MHCflurry Class1PresentationPredictor if available."""
    from mhcflurry import Class1PresentationPredictor
    predictor = Class1PresentationPredictor.load()
    scores = {}
    for allele in alleles:
        df = predictor.predict(peptides=peptides, alleles=[allele], verbose=0)
        for _, r in df.iterrows():
            scores[(r["peptide"], allele)] = (
                round(float(r["affinity"]), 2),
                round(float(r["affinity_percentile"]), 3),
            )
    return scores


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--peptides", required=True)
    ap.add_argument("--hla-file", required=True)
    ap.add_argument("--out-tsv", required=True)
    args = ap.parse_args()

    with open(args.hla_file) as hf:
        alleles = [line.strip() for line in hf if line.strip()]

    with open(args.peptides) as pf:
        rows = list(csv.DictReader(pf, delimiter="\t"))

    unique_peps = sorted({r["mut_peptide"] for r in rows} | {r["wt_peptide"] for r in rows})

    engine = "mhcflurry"
    mhc_scores = None
    try:
        mhc_scores = run_mhcflurry(unique_peps, alleles)
    except Exception:
        engine = "biophysical_anchor_pssm"

    results = []
    for r in rows:
        for allele in alleles:
            if mhc_scores is not None:
                mut_ic50, mut_pct = mhc_scores[(r["mut_peptide"], allele)]
                wt_ic50, _ = mhc_scores[(r["wt_peptide"], allele)]
            else:
                mut_ic50 = score_biophysical_ic50(r["mut_peptide"], allele)
                wt_ic50 = score_biophysical_ic50(r["wt_peptide"], allele)
                # Empirical rank percentile approximation from IC50
                mut_pct = round(min(100.0, max(0.05, (mut_ic50 / 500.0) * 1.8)), 3)

            agretopicity = round(wt_ic50 / mut_ic50, 3) if mut_ic50 > 0 else 0.0
            results.append({
                "patient": r["patient"],
                "gene": r["gene"],
                "aa_change": r["aa_change"],
                "dna_vaf": r["dna_vaf"],
                "rna_alt": r["rna_alt"],
                "rna_vaf": r["rna_vaf"],
                "gene_tpm": r["gene_tpm"],
                "hla_allele": allele,
                "peptide_len": r["peptide_len"],
                "mut_pos_in_pep": r["mut_pos_in_pep"],
                "mut_peptide": r["mut_peptide"],
                "wt_peptide": r["wt_peptide"],
                "mut_ic50_nm": mut_ic50,
                "wt_ic50_nm": wt_ic50,
                "agretopicity_ratio": agretopicity,
                "mut_percentile": mut_pct,
                "predictor_engine": engine,
            })

    results.sort(key=lambda x: (x["mut_ic50_nm"], -x["agretopicity_ratio"]))

    cols = list(results[0].keys()) if results else []
    with open(args.out_tsv, "w", newline="") as outf:
        writer = csv.DictWriter(outf, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(results)

    print(f"Scored {len(results)} peptide-HLA pairs using engine={engine}.")


if __name__ == "__main__":
    main()
