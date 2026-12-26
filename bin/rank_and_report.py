#!/usr/bin/env python3
"""Prioritize neoantigen candidates into clinical tiers and generate a self-contained HTML report."""
import argparse
import csv
import html
import math


def compute_neoscore(ic50: float, agretopicity: float, dna_vaf: float, rna_vaf: float) -> float:
    bind_s = max(0.0, min(1.0, (math.log10(5000.0) - math.log10(max(1.0, ic50))) / math.log10(5000.0)))
    agret_s = min(1.0, math.log2(max(1.0, agretopicity)) / 2.5)
    vaf_s = min(1.0, (dna_vaf + rna_vaf) / 0.8)
    return round(100.0 * (0.50 * bind_s + 0.30 * agret_s + 0.20 * vaf_s), 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--patient", required=True)
    ap.add_argument("--mhc-tsv", required=True)
    ap.add_argument("--expr-tsv", required=True)
    ap.add_argument("--hla-file", required=True)
    ap.add_argument("--max-ic50", type=float, default=500.0)
    ap.add_argument("--max-pct", type=float, default=2.0)
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-html", required=True)
    args = ap.parse_args()

    with open(args.hla_file) as hf:
        alleles = [l.strip() for l in hf if l.strip()]

    with open(args.expr_tsv) as ef:
        expr_rows = list(csv.DictReader(ef, delimiter="\t"))

    with open(args.mhc_tsv) as mf:
        mhc_rows = list(csv.DictReader(mf, delimiter="\t"))

    ranked = []
    for r in mhc_rows:
        ic50 = float(r["mut_ic50_nm"])
        pct = float(r["mut_percentile"])
        agret = float(r["agretopicity_ratio"])
        dna_vaf = float(r["dna_vaf"])
        rna_vaf = float(r["rna_vaf"])

        if ic50 <= args.max_ic50 and pct <= args.max_pct and agret > 1.2:
            tier = "Tier 1 (High-Confidence)"
            tier_rank = 1
        elif ic50 <= args.max_ic50 and pct <= args.max_pct:
            tier = "Tier 2 (Moderate / TCR-Facing)"
            tier_rank = 2
        else:
            tier = "Tier 3 (Weak Binder)"
            tier_rank = 3

        score = compute_neoscore(ic50, agret, dna_vaf, rna_vaf)
        row_out = dict(r)
        row_out["tier"] = tier
        row_out["neo_score"] = score
        row_out["_rank"] = tier_rank
        ranked.append(row_out)

    ranked.sort(key=lambda x: (x["_rank"], -x["neo_score"], float(x["mut_ic50_nm"])))

    cols = [k for k in ranked[0].keys() if k != "_rank"] if ranked else []
    with open(args.out_tsv, "w", newline="") as outf:
        writer = csv.DictWriter(outf, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        for r in ranked:
            writer.writerow({k: r[k] for k in cols})

    n_somatic = len(expr_rows)
    n_expr = sum(1 for x in expr_rows if x["expressed_pass"].strip().lower() == "true")
    n_t1 = sum(1 for x in ranked if x["_rank"] == 1)
    n_t2 = sum(1 for x in ranked if x["_rank"] == 2)
    engine = ranked[0]["predictor_engine"] if ranked else "N/A"

    top_rows_html = []
    for r in ranked[:15]:
        badge_cls = "t1" if r["_rank"] == 1 else ("t2" if r["_rank"] == 2 else "t3")
        top_rows_html.append(
            f"<tr>"
            f"<td><span class='badge {badge_cls}'>{html.escape(r['tier'])}</span></td>"
            f"<td><b>{html.escape(r['gene'])}</b> {html.escape(r['aa_change'])}</td>"
            f"<td><code>{html.escape(r['hla_allele'])}</code></td>"
            f"<td><code>{html.escape(r['mut_peptide'])}</code></td>"
            f"<td><code>{html.escape(r['wt_peptide'])}</code></td>"
            f"<td>{r['mut_ic50_nm']}</td>"
            f"<td>{r['wt_ic50_nm']}</td>"
            f"<td><b>{r['agretopicity_ratio']}x</b></td>"
            f"<td>{float(r['dna_vaf'])*100:.1f}% / {float(r['rna_vaf'])*100:.1f}%</td>"
            f"<td><b>{r['neo_score']}</b></td>"
            f"</tr>"
        )

    hla_chips = " ".join(f"<span class='chip'>{html.escape(a)}</span>" for a in alleles)
    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>NeoPipe-WES-RNA Report — {html.escape(args.patient)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; max-width: 1120px; margin: 32px auto; padding: 0 20px; color: #1f2937; background: #f8fafc; }}
  h1 {{ font-size: 24px; margin-bottom: 4px; }}
  .sub {{ color: #64748b; font-size: 14px; margin-bottom: 24px; }}
  .kpis {{ display: grid; grid-template-columns: repeat(4, 1fr); gap: 14px; margin-bottom: 24px; }}
  .card {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 10px; padding: 16px; }}
  .card .lbl {{ font-size: 12px; color: #64748b; text-transform: uppercase; letter-spacing: 0.04em; }}
  .card .val {{ font-size: 28px; font-weight: 700; margin-top: 6px; color: #0f172a; }}
  .chips {{ margin-bottom: 24px; }}
  .chip {{ display: inline-block; background: #e2e8f0; color: #0f172a; padding: 4px 10px; border-radius: 999px; font-size: 12px; font-family: monospace; margin-right: 6px; }}
  table {{ width: 100%; border-collapse: collapse; background: #fff; border: 1px solid #e2e8f0; border-radius: 10px; overflow: hidden; font-size: 13px; }}
  th, td {{ padding: 10px 12px; text-align: left; border-bottom: 1px solid #f1f5f9; }}
  th {{ background: #f1f5f9; font-weight: 600; color: #334155; }}
  .badge {{ padding: 3px 8px; border-radius: 6px; font-size: 11px; font-weight: 600; }}
  .t1 {{ background: #dcfce7; color: #166534; }}
  .t2 {{ background: #dbeafe; color: #1e40af; }}
  .t3 {{ background: #f1f5f9; color: #475569; }}
</style>
</head>
<body>
  <h1>NeoPipe-WES-RNA — Personalized Neoantigen Report</h1>
  <div class="sub">Patient: <b>{html.escape(args.patient)}</b> &nbsp;|&nbsp; MHC Scoring Engine: <code>{html.escape(engine)}</code> &nbsp;|&nbsp; Cutoffs: IC50 &le; {args.max_ic50} nM, %Rank &le; {args.max_pct}%</div>
  <div class="kpis">
    <div class="card"><div class="lbl">Somatic PASS Variants</div><div class="val">{n_somatic}</div></div>
    <div class="card"><div class="lbl">RNA-Expressed Somatic</div><div class="val">{n_expr}</div></div>
    <div class="card"><div class="lbl">Tier 1 High-Confidence</div><div class="val">{n_t1}</div></div>
    <div class="card"><div class="lbl">Tier 2 Moderate</div><div class="val">{n_t2}</div></div>
  </div>
  <div class="chips"><b>Patient HLA Class I Genotype:</b> &nbsp;{hla_chips}</div>
  <table>
    <thead>
      <tr><th>Priority Tier</th><th>Gene / Variant</th><th>HLA Allele</th><th>Mutant Peptide</th><th>WT Peptide</th><th>Mut IC50 (nM)</th><th>WT IC50 (nM)</th><th>Agretopicity</th><th>DNA / RNA VAF</th><th>NeoScore</th></tr>
    </thead>
    <tbody>
      {''.join(top_rows_html)}
    </tbody>
  </table>
</body>
</html>
"""
    with open(args.out_html, "w") as hf:
        hf.write(html_doc)

    print(f"Prioritized {len(ranked)} epitopes: Tier1={n_t1}, Tier2={n_t2}.")


if __name__ == "__main__":
    main()
