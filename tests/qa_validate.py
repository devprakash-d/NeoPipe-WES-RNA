#!/usr/bin/env python3
"""Automated 6-assertion QA gate for NeoPipe-WES-RNA."""
import argparse
import csv
import gzip
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--expr-tsv", required=True)
    ap.add_argument("--hla-file", required=True)
    ap.add_argument("--ranked-tsv", required=True)
    ap.add_argument("--report-html", required=True)
    ap.add_argument("--out-qa", required=True)
    args = ap.parse_args()

    checks = []

    called_positions = set()
    with gzip.open(args.vcf, "rt") as vf:
        for line in vf:
            if not line.startswith("#"):
                p = line.split("\t")
                called_positions.add((p[0], int(p[1])))
    checks.append(("Somatic PASS VCF non-empty", len(called_positions) >= 1, f"{len(called_positions)} PASS calls"))
    checks.append(("Germline BRCA1_mini (chr17:35150) rejected", ("chr17", 35150) not in called_positions, "absent from PASS VCF"))

    with open(args.expr_tsv) as ef:
        expr_rows = list(csv.DictReader(ef, delimiter="\t"))
    expr_pass = [r for r in expr_rows if r["expressed_pass"].lower() == "true"]
    expr_fail = [r for r in expr_rows if r["expressed_pass"].lower() == "false"]
    checks.append(("RNA gate retains expressed somatic variants", len(expr_pass) >= 1, f"{len(expr_pass)} expressed, {len(expr_fail)} silent filtered"))

    with open(args.hla_file) as hf:
        alleles = [l.strip() for l in hf if l.strip()]
    checks.append(("Patient Class I HLA alleles loaded", len(alleles) >= 3, f"{len(alleles)} unique alleles"))

    with open(args.ranked_tsv) as rf:
        ranked = list(csv.DictReader(rf, delimiter="\t"))
    t1 = [r for r in ranked if r["tier"].startswith("Tier 1")]
    checks.append(("Tier 1 high-confidence neoantigens identified", len(t1) >= 1, f"{len(t1)} Tier 1 out of {len(ranked)} scored"))

    html_txt = open(args.report_html).read()
    checks.append(("Clinical HTML report rendered cleanly", "Personalized Neoantigen Report" in html_txt and len(html_txt) > 1000, f"{len(html_txt)} bytes"))

    passed = sum(1 for _, ok, _ in checks if ok)
    with open(args.out_qa, "w") as out:
        out.write(f"NeoPipe-WES-RNA QA Gate Summary: {passed}/{len(checks)} PASS\n")
        for name, ok, detail in checks:
            status = "PASS" if ok else "FAIL"
            out.write(f"[{status}] {name} — {detail}\n")

    print(open(args.out_qa).read())
    if passed != len(checks):
        sys.exit(1)


if __name__ == "__main__":
    main()
