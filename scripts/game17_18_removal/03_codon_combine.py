#!/usr/bin/env python3
"""Codon-test tables for the 9-locus pathway set (2026-12-22). No HyPhy rerun for existing families.
(a) per-family: drop GAME18; BH q recomputed over the 9 remaining families (bh_fdr of scripts/24).
(b) class-combined HMP + Stouffer (functions of scripts/73): GAME_only (6), sterol_GT (3), all_9.
(c) per-subtree: drop GAME18_sub01; GAME7_sub01 taken entirely from the corrected 3-taxon run
    (_pathway/GAME7_rerun_tomato3taxon); GAME6_sub02_chr7ortholog added (best-alt-LnL BUSTED of 5 multi-starts);
    GAME6_sub01 relabelled as the S. macrocarpon chromosome-4 paralog subtree. Extraction = scripts/25 functions."""
import csv, json, glob, os, shutil, importlib.util, subprocess, io
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
def load(name, path):
    spec = importlib.util.spec_from_file_location(name, f"{ROOT}/scripts/{path}"); m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m
m24 = load("m24", "24_pathway_perfamily_combine.py"); m73 = load("m73", "73_recompute_by_class.py"); m25 = load("m25", "25_subtree_selection_summary.py")
P = f"{ROOT}/results/game_selection/_pathway"
DROP_FAM = {"GAME18"}
# results/game_selection/ is gitignored, so the pre-removal summaries are frozen in results/game17_18_removal/inputs_before/
# (identical to the tracked S6 body and S7 numeric columns); reading them keeps this script rerunnable.
BEFORE = f"{ROOT}/results/game17_18_removal/inputs_before"
def at_base(rel):
    return open(f"{BEFORE}/{os.path.basename(rel)}")
# (a) per-family
rows = [r for r in csv.DictReader(at_base("results/game_selection/_pathway/perfamily_selection_summary.tsv"), delimiter="\t") if r["family"] not in DROP_FAM]
rq = m24.bh_fdr([(r["family"], float(r["relax_p"])) for r in rows]); bq = m24.bh_fdr([(r["family"], float(r["busted_p"])) for r in rows])
with open(f"{P}/perfamily_selection_summary.tsv", "w") as fh:
    fh.write("family\trelax_p\trelax_q_BH\trelax_k\tbusted_p\tbusted_q_BH\n")
    for r in rows:
        fh.write(f"{r['family']}\t{r['relax_p']}\t{rq[r['family']]:.4g}\t{r['relax_k']}\t{r['busted_p']}\t{bq[r['family']]:.4f}\n")
# (b) class-combined
pf = {r["family"]: r for r in rows}
GAME = sorted({"GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11"} & set(pf)); STER = sorted({"SGT1", "SGT2", "SGT3"} & set(pf))
with open(f"{ROOT}/results/tables/Table_P1_selection_by_class.tsv", "w") as fh:
    fh.write("# BUSTED/RELAX combined across families by class. HMP = unweighted harmonic-mean p (Wilson 2019).\n")
    fh.write("# Stouffer Z one-sided (small p=evidence); p clamped to (1e-6,1-1e-6) so p=1 (GAME7 RELAX) is finite.\n")
    fh.write("# Per-family p-values from perfamily_selection_summary.tsv. GAME17 and GAME18 removed 2026-12-22 (no ortholog).\n")
    fh.write("set\ttest\tn_families\tharmonic_mean_p\tstouffer_Z\tstouffer_combined_p\tfamilies\n")
    for lab, fams in (("GAME_only", GAME), ("sterol_GT", STER), ("all_9", sorted(pf))):
        for key, name in (("busted_p", "BUSTED"), ("relax_p", "RELAX")):
            ps = [float(pf[f][key]) for f in fams]; Z, cp = m73.stouffer(ps)
            fh.write(f"{lab}\t{name}\t{len(ps)}\t{m73.harmonic_mean_p(ps):.4f}\t{Z:.3f}\t{cp:.4f}\t{','.join(fams)}\n")
# (c) per-subtree
sub = [r for r in csv.DictReader(at_base("results/game_selection/_pathway/subtree_selection_summary.tsv"), delimiter="\t") if r["subtree"] != "GAME18_sub01"]
fmt = m25.fmt
def row_from(sid, bj, rj, aj, dom_names):
    bp = m25.busted_p(bj); rp, rk = m25.relax_vals(rj)
    j = json.load(open(aj)); tr = j["test results"]; ba = j["branch attributes"]["0"]
    dom = [(n, a.get("Corrected P-value")) for n, a in ba.items() if n.split("__")[0] in dom_names]
    hits = [f"{n.split('__')[0]}({fmt(p, '.3g')})" for n, p in dom if p is not None and p < 0.05]
    minp = min((p for _, p in dom if p is not None), default=None)
    return {"subtree": sid, "busted_p": f"{bp:.4f}", "relax_p": fmt(rp), "relax_k": fmt(rk, ".3g"),
            "absrel_tested": str(tr["tested"]), "absrel_positive": str(tr["positive test results"]),
            "absrel_dom_minp": fmt(minp, ".3g"), "absrel_dom_hits": ",".join(hits) or "-"}
G7 = f"{P}/GAME7_rerun_tomato3taxon"
g7 = row_from("GAME7_sub01", f"{G7}/busted.json", f"{G7}/relax.json", f"{G7}/absrel.json", {"aethiopicum", "macrocarpon"})
D6 = f"{ROOT}/results/game_selection/GAME6/subtrees/GAME6_sub02_chr7ortholog"
best = max(glob.glob(f"{D6}/GAME6_sub02_chr7ortholog.BUSTED.seed*.json"),
           key=lambda f: json.load(open(f))["fits"]["Unconstrained model"]["Log Likelihood"])
shutil.copy(best, f"{D6}/GAME6_sub02_chr7ortholog.BUSTED.json")
open(f"{D6}/BUSTED_best_start.txt", "w").write(os.path.basename(best) + "\n")
g6 = row_from("GAME6_sub02_chr7ortholog", f"{D6}/GAME6_sub02_chr7ortholog.BUSTED.json", f"{D6}/GAME6_sub02_chr7ortholog.RELAX.json",
              f"{D6}/GAME6_sub02_chr7ortholog.aBSREL.json", {"aethiopicum", "macrocarpon"})
out = []
for r in sub:
    if r["subtree"] == "GAME7_sub01": r = g7
    out.append(r)
    if r["subtree"] == "GAME6_sub01": out.append(g6)
cols = ["subtree", "busted_p", "relax_p", "relax_k", "absrel_tested", "absrel_positive", "absrel_dom_minp", "absrel_dom_hits"]
with open(f"{P}/subtree_selection_summary.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in out: fh.write("\t".join(r[c] for c in cols) + "\n")
print(open(f"{P}/perfamily_selection_summary.tsv").read()); print(open(f"{ROOT}/results/tables/Table_P1_selection_by_class.tsv").read()); print(open(f"{P}/subtree_selection_summary.tsv").read())
