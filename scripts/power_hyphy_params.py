#!/usr/bin/env python3
"""Job 4a (HyPhy simulator), step 1: per-family synonymous/non-synonymous branch-length coefficients.

The simulator is SimulateMG94 (veg/hyphy-analyses @ 21d0d5b028, vendored in scripts/vendor/). Its 'partitioned'
branch module sets beta = omega_group * alpha on each branch and then scales the branch to the given total length
L = alpha * (S + omega * N), where S and N are the coefficients of alpha and beta in the model's branch-length
expression. Raising omega on the target branch at a fixed L would therefore lower dS on that branch. To raise dN
only (dS held at its fitted value) the target branch length is set to L * (S + m*omega*N) / (S + omega*N).
S and N depend on the family's GTR rates and CF3x4 frequencies; they are read here from HyPhy's own
branch-length expression (one 10-codon probe simulation per family), not recomputed.
Writes results/power_analysis/family_sn.json: {fam: {S, N, omega_bg, alignment}}."""
import json, re, subprocess, sys, tempfile, pathlib, os
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from power_hyphy_run import build_tree
ROOT = pathlib.Path(__file__).resolve().parents[1]
PARAMS = json.load(open(ROOT / "results/power_analysis/family_params.json"))
SIM = ROOT / "scripts/vendor/hyphy-analyses_SimulateMG94_21d0d5b028/SimulateMG94.bf"
HYPHY = os.environ.get("HYPHY_BIN", "hyphy")
GTR = ("AC", "AT", "CG", "CT", "GT")
P_PATH = ROOT / "results/game_selection/_pathway"

def bg_omega(f):
    """Background omega = all-branch MG94xREV omega of the family's REAL BUSTED fit (GAME7: corrected 3-taxon rerun)."""
    p = P_PATH/"GAME7_rerun_tomato3taxon/busted.json" if f == "GAME7" else P_PATH/f/f"{f}.BUSTED.json"
    d = json.load(open(p)); k = [x for x in d["fits"] if x.startswith("MG94")][0]
    return d["fits"][k]["Rate Distributions"]["non-synonymous/synonymous rate ratio for *test*"][0][0]

def gtr_args(g): return sum((["--" + k, repr(g[k])] for k in GTR), [])

out = {}
for fam, p in PARAMS.items():
    w = bg_omega(fam); aln = ROOT / p["source"]
    with tempfile.TemporaryDirectory() as td:
        td = pathlib.Path(td)
        # probe tree: the family's fitted tree (branch lengths do not enter the branch-length expression)
        (td / "t.nwk").write_text(build_tree(p, p["branch_lengths"]) + "\n")
        r = subprocess.run([HYPHY, str(SIM), "--tree", str(td / "t.nwk"), "--sites", "10", "--replicates", "1",
                            "--seed", "1", "--base-frequencies", str(aln), "--frequency-estimator", "CF3x4",
                            *gtr_args(p["gtr"]), "--branch-variation", "partitioned", "--omega-Background", repr(w),
                            "--site-variation", "constant", "--extension", ".fas", "--output", str(td / "probe")],
                           capture_output=True, text=True)
        txt = (td / "probe").read_text()
    expr = re.search(r'"branch-length-string":"([^"]+)"', txt).group(1)
    th = {k: p["gtr"][k] for k in GTR}; th["AG"] = 1.0
    S = N = 0.0
    for coef, pair, rate in re.findall(r"([0-9.eE+-]+)\*simulator\.substitution_model\.theta_([ACGT]{2})\*(alpha|beta)", expr):
        if rate == "alpha": S += float(coef) * th[pair]
        else: N += float(coef) * th[pair]
    out[fam] = dict(S=S, N=N, omega_bg=w, alignment=p["source"], n_terms=len(re.findall(r"\*(?:alpha|beta)", expr)))
    print(f"{fam}: S={S:.5f} N={N:.5f} N/S={N/S:.4f} omega_bg={w:.4f} terms={out[fam]['n_terms']}")
json.dump(out, open(ROOT / "results/power_analysis/family_sn.json", "w"), indent=2)
