#!/usr/bin/env python3
"""Install the GAME2 S. torvum chr7 results (2026-12-23):
  per-family GAME2 row of perfamily_selection_summary.tsv <- results/game2_torvum_chr7 (RELAX single run, BUSTED best
  alternative LnL of 5 multi-starts as doc 41); BH q over the 9 families and the class-combined HMP/Stouffer recomputed
  (scripts/24 bh_fdr, scripts/73 stouffer/harmonic_mean_p); S6 and S16 bodies rewritten;
  _pathway_GAMEonly: GAMEonly / GAMEnoGAME4 RELAX, BUSTED, FitMG94 <- the GAME2-chr7 no-GAME18 fits;
  torvum_matched FitMG94 <- results/game2_torvum_chr7 (the committed file kept as *.GAME2chr10.json)."""
import csv, glob, gzip, json, os, shutil, importlib.util
ROOT = os.getcwd(); P = "results/game_selection/_pathway"; G = f"{P}_GAMEonly"; N = "results/game2_torvum_chr7"; O = "results/game17_18_removal/supermatrix"
def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
m24 = load("m24", "scripts/24_pathway_perfamily_combine.py"); m73 = load("m73", "scripts/73_recompute_by_class.py")
def jl(p): return json.load(gzip.open(p + ".gz")) if not os.path.exists(p) else json.load(open(p))
def best(prefix):
    fs = sorted({f[:-3] if f.endswith(".gz") else f for f in glob.glob(prefix + ".BUSTED.seed*.json*")})
    return max(fs, key=lambda f: jl(f)["fits"]["Unconstrained model"]["Log Likelihood"])
r = jl(f"{N}/GAME2_chr7.RELAX.json")["test results"]; b = jl(best(f"{N}/GAME2_chr7"))["test results"]
rows = list(csv.DictReader(open(f"{P}/perfamily_selection_summary.tsv"), delimiter="\t"))
for x in rows:
    if x["family"] == "GAME2":
        x["relax_p"] = f"{r['p-value']:.4f}"; x["relax_k"] = f"{r['relaxation or intensification parameter']:.3g}"; x["busted_p"] = f"{b['p-value']:.4f}"
rq = m24.bh_fdr([(x["family"], float(x["relax_p"])) for x in rows]); bq = m24.bh_fdr([(x["family"], float(x["busted_p"])) for x in rows])
body = "family\trelax_p\trelax_q_BH\trelax_k\tbusted_p\tbusted_q_BH\n" + "".join(
    f"{x['family']}\t{x['relax_p']}\t{rq[x['family']]:.4g}\t{x['relax_k']}\t{x['busted_p']}\t{bq[x['family']]:.4f}\n" for x in rows)
open(f"{P}/perfamily_selection_summary.tsv", "w").write(body)
pf = {x["family"]: x for x in rows}
GAME = sorted({"GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11"}); STER = ["SGT1", "SGT2", "SGT3"]
sel = "set\ttest\tn_families\tharmonic_mean_p\tstouffer_Z\tstouffer_combined_p\tfamilies\n"
for lab, fams in (("GAME_only", GAME), ("sterol_GT", STER), ("all_9", sorted(pf))):
    for key, name in (("busted_p", "BUSTED"), ("relax_p", "RELAX")):
        ps = [float(pf[f][key]) for f in fams]; Z, cp = m73.stouffer(ps)
        sel += f"{lab}\t{name}\t{len(ps)}\t{m73.harmonic_mean_p(ps):.4f}\t{Z:.3f}\t{cp:.4f}\t{','.join(fams)}\n"
t = "results/tables/Table_P1_selection_by_class.tsv"; hdr = "".join(l for l in open(t) if l.startswith("#"))
open(t, "w").write(hdr + sel)
for n, b2 in ((6, body), (16, sel)):
    s = f"docs/manuscript/PLOS_supporting_datasets/S{n}_Dataset.tsv"; h = "".join(l for l in open(s) if l.startswith("#"))
    if n == 6 and "GAME2 S. torvum" not in h: h = h.replace("# Columns:", "# GAME2: S. torvum = the syntenic chr7 copy Soltor1_07g014590 (2026-12-23; was the chr10 gene Soltor1_10g021360).\n# Columns:", 1)
    open(s, "w").write(h + b2)
shutil.copy(f"{P}/perfamily_selection_summary.tsv", "results/supplementary/paper1/SupplementaryData_P1S6_selection_perfamily.tsv")
# supermatrix fits
for src, dst in ((f"{O}/GAMEonly_noGAME18_GAME2chr7.RELAX.json", f"{G}/GAMEonly.RELAX.json"),
                 (best(f"{O}/GAMEonly_noGAME18_GAME2chr7"), f"{G}/GAMEonly.BUSTED.json"),
                 (f"{O}/GAMEonly_noGAME18_GAME2chr7.FitMG94.local.json", f"{G}/GAMEonly.FitMG94.local.json"),
                 (f"{O}/GAMEnoGAME4_noGAME18_GAME2chr7.FitMG94.local.json", f"{G}/GAMEnoGAME4.FitMG94.local.json"),
                 (f"{O}/GAMEonly_noGAME18_GAME2chr7_supermatrix.fasta", f"{G}/GAMEonly_supermatrix.fasta"),
                 (f"{O}/GAMEnoGAME4_noGAME18_GAME2chr7_supermatrix.fasta", f"{G}/GAMEnoGAME4_supermatrix.fasta")):
    if src.endswith(".json") and not os.path.exists(src): open(dst, "w").write(gzip.open(src + ".gz").read().decode())
    else: shutil.copy(src, dst)
tm = f"{G}/torvum_matched.FitMG94.local.json"
if not os.path.exists(f"{G}/torvum_matched.FitMG94.local.GAME2chr10.json"): shutil.copy(tm, f"{G}/torvum_matched.FitMG94.local.GAME2chr10.json")
os.makedirs("results/game17_18_removal/inputs_before/_pathway_GAMEonly", exist_ok=True)
b0 = "results/game17_18_removal/inputs_before/_pathway_GAMEonly/torvum_matched.FitMG94.local.json"
if not os.path.exists(b0): shutil.copy(f"{G}/torvum_matched.FitMG94.local.GAME2chr10.json", b0)
shutil.copy(f"{N}/torvum_matched_GAME2chr7.FitMG94.local.json", tm)
shutil.copy(f"{N}/torvum_matched_GAME2chr7_supermatrix.fasta", f"{G}/torvum_matched_supermatrix.fasta")
print(body); print(sel)
