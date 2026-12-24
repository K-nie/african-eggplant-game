#!/usr/bin/env python3
"""Table_P1_perbranch_dnds.tsv (S15) from the FitMG94 local fits in _pathway_GAMEonly (MLE, 95% profile CI, dN, dS,
LRT p of omega = 1), the layout of the committed table. 2026-12-23: GAMEonly / GAMEnoGAME4 without GAME18 and with the
GAME2 S. torvum chr7 copy; torvum_matched with the GAME2 chr7 copy. --check reproduces the committed table from the
pre-change JSONs (inputs_before/_pathway_GAMEonly)."""
import json, sys
G = "results/game_selection/_pathway_GAMEonly"; B = "results/game17_18_removal/inputs_before/_pathway_GAMEonly"
src = B if "--check" in sys.argv else G
HDR = ["# Per-branch MG94xREV dN/dS (FitMG94.bf v0.4 --type local --lrt Yes --frequencies CF3x4), three GAME supermatrix fits.",
       "# GAMEonly = 6 GAME families (GAME1, GAME2, GAME4, GAME6, GAME7, GAME11; GAME18 removed 2026-12-22; GAME7 corrected: true-ortholog ingroup, S. torvum GAPPED across the GAME7 partition; GAME2 S. torvum = syntenic chr7 copy Soltor1_07g014590, 2026-12-23). GAMEnoGAME4 = minus GAME4.",
       "# torvum_matched = the 4 families that carry real S. torvum data (GAME1,GAME11,GAME2,GAME6), so S. torvum, S. macrocarpon and Node1 are estimated on the SAME gene set (matched comparison; README 30).",
       "# HyPhy 2.5.101 (local, miniconda eggplant-phase1). CI = 95% likelihood-profile. LRT_p = test of dN/dS==1 on that branch."]
out = HDR if "--check" not in sys.argv else []
out.append("fit\tbranch\tdN_dS_MLE\tCI_low\tCI_high\tdN\tdS\tLRT_p_wEQ1")
for fit in ("GAMEonly", "GAMEnoGAME4", "torvum_matched"):
    ba = json.load(open(f"{src}/{fit}.FitMG94.local.json"))["branch attributes"]["0"]
    for br in ("aethiopicum", "anguivi", "macrocarpon", "torvum", "Node1"):
        a = ba[br]; ci = a.get("Confidence Intervals", {}); lrt = a.get("LRT", {})
        out.append("\t".join(str(x) for x in (fit, br, ci.get("MLE"), ci.get("LB"), ci.get("UB"), a.get("dN"), a.get("dS"), lrt.get("p-value"))))
if "--check" in sys.argv:
    import subprocess
    old = [l for l in subprocess.run(["git", "show", "cb3a0c0:results/tables/Table_P1_perbranch_dnds.tsv"], capture_output=True, text=True).stdout.splitlines() if not l.startswith("#")]
    print("reproduces committed body:", sorted(old) == sorted(out)); sys.exit()
open("results/tables/Table_P1_perbranch_dnds.tsv", "w").write("\n".join(out) + "\n")
