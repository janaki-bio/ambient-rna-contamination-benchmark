#!/usr/bin/env python3
"""04zn_review_tables.py - Phase 4 review follow-ups (2026-10-21; read-only,
post hoc, descriptive). Items 4 and 5 of the review list:

4. FastCAR primary at c = 1 (f0, c1_f0.02 / 0.05 / 0.10): class B excess
   without Hb (sum over the 4 types), class C recovery (pooled) and class C
   log2FC bias (median over kept planted C genes, as 04b_statements.R),
   with None alongside; per seed and mean [min, max] (n).
5. c1_f0.10, every method on the common seeds only (3 and 4, where no
   method failed): the same columns plus class A recovery and the mean FDP
   at FDR 0.05 (scores.csv), for the Phase 4 grid (7 methods), FastCAR (3
   variants) and data clusters (3 tools).

Inputs: results/04b_de/statements/seed_values.csv (04b_statements.R; the
per-seed values behind the 8.3 statements); results/04_methods/seed<k>/
scores.csv and results/04b_de/<set>/seed<k>/scores.csv (mean_FDP).
Output: results/checks/04zn_review_tables/summary.md
Run from the project root: python3 -I analysis/checks/04zn_review_tables.py
"""
import csv, os

if not os.path.exists(".project-root"):
    raise SystemExit("Run from the project root.")
OUT = "results/checks/04zn_review_tables"
os.makedirs(OUT, exist_ok=True)
sv = list(csv.DictReader(open("results/04b_de/statements/seed_values.csv")))
LBL = {"none": "None", "osca_filter": "OSCA 10% filter", "osca_control": "OSCA control genes",
       "osca_subtract": "OSCA subtraction", "soupx_auto": "SoupX automatic", "soupx_hb": "SoupX marker-guided",
       "decontx": "DecontX", "fastcar_primary": "FastCAR primary", "fastcar_secondary": "FastCAR secondary",
       "fastcar_recommended": "FastCAR recommended"}
SCORES = {"phase4": "results/04_methods/seed{k}/scores.csv", "fastcar": "results/04b_de/fastcar/seed{k}/scores.csv",
          "datacl": "results/04b_de/datacl/seed{k}/scores.csv"}
fdp = {}
for st, pat in SCORES.items():
    for k in range(1, 6):
        for r in csv.DictReader(open(pat.format(k=k))):
            fdp[(st, str(k), r["scenario"], r["method"])] = r["mean_FDP"]


def rows(st, sc, m, seeds=None):
    return sorted((r for r in sv if r["set"] == st and r["scenario"] == sc and r["method"] == m
                   and (seeds is None or r["seed"] in seeds)), key=lambda r: int(r["seed"]))


def agg(vals, fmt):
    v = [float(x) for x in vals if x not in ("NA", "")]
    if not v:
        return "–"
    return f"{fmt.format(sum(v) / len(v))} [{fmt.format(min(v))}, {fmt.format(max(v))}] ({len(v)})"


o = ["# Phase 4 review follow-ups: items 4 and 5 (post hoc, descriptive)", "",
     "Source: results/04b_de/statements/seed_values.csv; FDP from per-seed scores.csv. "
     "Values: mean [min, max] (n seeds). B excess = class B false calls without Hb minus the method's own f0, "
     "summed over 4 types; recovery pooled over 4 types; C bias = median (estimated - planted log2FC) over kept "
     "planted class C genes. A failed method x scenario x seed has no row.", ""]

o += ["## Item 4. FastCAR primary at c = 1 (set fastcar; None from the same set)", "",
      "| Scenario | Method | B excess (no Hb) | C recovery | C log2FC bias | per seed B excess / C rec / C bias |",
      "|---|---|---|---|---|---|"]
for sc in ["f0", "c1_f0.02", "c1_f0.05", "c1_f0.10"]:
    for m in ["none", "fastcar_primary"]:
        rs = rows("fastcar", sc, m)
        per = "; ".join(f"s{r['seed']} {float(r['B_FP_noHb_excess']):.0f} / {float(r['C_recovery']):.3f} / "
                        f"{float(r['C_lfc_bias']):+.3f}" for r in rs)
        o.append(f"| {sc} | {LBL[m]} | {agg([r['B_FP_noHb_excess'] for r in rs], '{:.1f}')} | "
                 f"{agg([r['C_recovery'] for r in rs], '{:.3f}')} | {agg([r['C_lfc_bias'] for r in rs], '{:+.3f}')} | {per} |")
o += ["", "For comparison, FastCAR primary at c = 6 (F1 / F2 / F3 in 8.3): same columns.", "",
      "| Scenario | Method | B excess (no Hb) | C recovery | C log2FC bias |", "|---|---|---|---|---|"]
for sc in ["c6_f0.02", "c6_f0.05", "c6_f0.10", "c6_f0.20"]:
    for m in ["none", "fastcar_primary"]:
        rs = rows("fastcar", sc, m)
        o.append(f"| {sc} | {LBL[m]} | {agg([r['B_FP_noHb_excess'] for r in rs], '{:.1f}')} | "
                 f"{agg([r['C_recovery'] for r in rs], '{:.3f}')} | {agg([r['C_lfc_bias'] for r in rs], '{:+.3f}')} |")

o += ["", "## Item 5. c1_f0.10 on the common seeds 3 and 4 (all methods ran in both)", "",
      "Default-range methods fail at c1_f0.10 in seeds 1, 2, 5 (sample 28's empty soup range); seeds 3 and 4 have "
      "group B on the 5-sample side. Values: mean [min, max] (n = 2); per seed s3 / s4 in the last column (C recovery).", "",
      "| Set | Method | B excess (no Hb) | A recovery | C recovery | C log2FC bias | mean FDP | C recovery s3 / s4 |",
      "|---|---|---|---|---|---|---|---|"]
for st, ms in [("phase4", ["none", "osca_filter", "osca_control", "osca_subtract", "soupx_auto", "soupx_hb", "decontx"]),
               ("fastcar", ["none", "fastcar_primary", "fastcar_secondary", "fastcar_recommended"]),
               ("datacl", ["none", "soupx_auto", "soupx_hb", "decontx"])]:
    for m in ms:
        rs = rows(st, "c1_f0.10", m, {"3", "4"})
        if not rs:
            o.append(f"| {st} | {LBL[m]} | failed (seeds 3, 4) | | | | | |")
            continue
        f = [fdp.get((st, r["seed"], "c1_f0.10", m), "NA") for r in rs]
        o.append(f"| {st} | {LBL[m]} | {agg([r['B_FP_noHb_excess'] for r in rs], '{:.1f}')} | "
                 f"{agg([r['A_recovery'] for r in rs], '{:.3f}')} | {agg([r['C_recovery'] for r in rs], '{:.3f}')} | "
                 f"{agg([r['C_lfc_bias'] for r in rs], '{:+.3f}')} | {agg(f, '{:.3f}')} | "
                 + " / ".join(f"{float(r['C_recovery']):.3f}" for r in rs) + " |")
# Context: the same methods at c1_f0.10 over all seeds that ran (the Phase 4 report's n)
o += ["", "Context: Phase 4 grid methods at c1_f0.10 over every seed with a result (C recovery, n):", "",
      "| Method | C recovery all seeds | seeds |", "|---|---|---|"]
for m in ["none", "osca_filter", "osca_control", "osca_subtract", "soupx_auto", "soupx_hb", "decontx"]:
    rs = rows("phase4", "c1_f0.10", m)
    o.append(f"| {LBL[m]} | {agg([r['C_recovery'] for r in rs], '{:.3f}')} | {','.join(r['seed'] for r in rs)} |")
open(f"{OUT}/summary.md", "w").write("\n".join(o) + "\n")
print("\n".join(o))
