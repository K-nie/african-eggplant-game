#!/usr/bin/env python3
"""Old vs new GAME-only supermatrix fits. Old = committed _pathway_GAMEonly JSONs (RELAX/BUSTED: pre-GAME7-correction
matrix, cluster HyPhy without a runtime stamp; FitMG94: GAME7-corrected matrix). New = without GAME18, HyPhy 2.5.101,
plus the with-GAME18 control on the corrected matrix (2.5.101) to separate the GAME18 effect from version/GAME7 effects."""
import json, glob, os
O = "results/game17_18_removal/supermatrix"; G = "results/game_selection/_pathway_GAMEonly"
def relax(p):
    j = json.load(open(p)); t = j["test results"]; rd = j["fits"]["MG94xREV with separate rates for branch sets"]["Rate Distributions"]
    return t["p-value"], t["relaxation or intensification parameter"], rd["non-synonymous/synonymous rate ratio for *Test*"][0][0], rd["non-synonymous/synonymous rate ratio for *Reference*"][0][0], j.get("runtime", "no stamp")
def busted(p):
    import gzip
    j = json.load(gzip.open(p + ".gz") if not os.path.exists(p) and os.path.exists(p + ".gz") else open(p)); return j["test results"]["p-value"], j["fits"]["Unconstrained model"]["Log Likelihood"]
def best_busted(tag):
    fs = sorted({f[:-3] if f.endswith(".gz") else f for f in glob.glob(f"{O}/{tag}.BUSTED.seed*.json*")}); b = max(fs, key=lambda f: busted(f)[1]); return busted(b)[0], os.path.basename(b), [round(busted(f)[0], 4) for f in fs]
def fit(p):
    ba = json.load(open(p))["branch attributes"]["0"]
    return {k: v.get("Confidence Intervals", {}) for k, v in ba.items()}
rows = []
for lab, p in (("old (committed; pre-GAME7-correction matrix, old HyPhy)", "results/game17_18_removal/inputs_before/_pathway_GAMEonly/GAMEonly.RELAX.json"),
               ("control: with GAME18, corrected matrix, 2.5.101", f"{O}/GAMEonly_withGAME18.RELAX.json"),
               ("without GAME18, 2.5.101 (GAME2 S. torvum chr10)", f"{O}/GAMEonly_noGAME18.RELAX.json"),
               ("new: without GAME18, GAME2 S. torvum chr7, 2.5.101", f"{O}/GAMEonly_noGAME18_GAME2chr7.RELAX.json")):
    pv, k, dt, dr, rt = relax(p); rows.append(f"RELAX\t{lab}\tp={pv:.4f}\tK={k:.3f}\tdN/dS test={dt:.4f}\treference={dr:.4f}\truntime={rt}")
for lab, p in (("old (committed)", "results/game17_18_removal/inputs_before/_pathway_GAMEonly/GAMEonly.BUSTED.json"),):
    rows.append(f"BUSTED\t{lab}\tp={busted(p)[0]:.4f}")
for tag in ("GAMEonly_withGAME18", "GAMEonly_noGAME18", "GAMEonly_noGAME18_GAME2chr7"):
    rows.append(f"BUSTED\t{tag} single run\tp={busted(f'{O}/{tag}.BUSTED.json')[0]:.4f}")
    bp, bf, allp = best_busted(tag); rows.append(f"BUSTED\t{tag} best of 5 multi-starts\tp={bp:.4f}\t{bf}\tall={allp}")
def fmt(ci): return "not_estimable" if not ci or ci.get("MLE") is None or ci["MLE"] > 50 else f"{ci['MLE']:.4f} ({ci['LB']:.4f}-{ci['UB']:.4f})"
B = "results/game17_18_removal/inputs_before/_pathway_GAMEonly"
for lab, old, ctl, mid, new in (("GAMEonly", f"{B}/GAMEonly.FitMG94.local.json", f"{O}/GAMEonly_withGAME18.FitMG94.local.json", f"{O}/GAMEonly_noGAME18.FitMG94.local.json", f"{O}/GAMEonly_noGAME18_GAME2chr7.FitMG94.local.json"),
                                ("GAMEnoGAME4", f"{B}/GAMEnoGAME4.FitMG94.local.json", None, f"{O}/GAMEnoGAME4_noGAME18.FitMG94.local.json", f"{O}/GAMEnoGAME4_noGAME18_GAME2chr7.FitMG94.local.json"),
                                ("torvum_matched", f"{G}/torvum_matched.FitMG94.local.json", None, None, "results/game2_torvum_chr7/torvum_matched_GAME2chr7.FitMG94.local.json")):
    fo, fn = fit(old), fit(new); fc = fit(ctl) if ctl else {}; fm = fit(mid) if mid else {}
    for br in fo:
        rows.append(f"FitMG94 {lab}\t{br}\told={fmt(fo[br])}\tcontrol_withGAME18_2.5.101={fmt(fc.get(br)) if fc else 'NA'}\tnoGAME18_GAME2chr10={fmt(fm.get(br)) if fm else 'NA'}\tnew={fmt(fn.get(br))}")
open(f"{O}/supermatrix_old_new.tsv", "w").write("\n".join(rows) + "\n"); print("\n".join(rows))
