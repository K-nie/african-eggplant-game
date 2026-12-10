#!/usr/bin/env python3
"""Job 4a runner, HyPhy simulator: one replicate = SimulateMG94 alignment -> BUSTED + RELAX.

Simulator: SimulateMG94.bf (veg/hyphy-analyses @ 21d0d5b028, vendored), MG94xREV, CF3x4 frequencies harvested
from the family's REAL codon alignment, the family's Nucleotide-GTR exchangeabilities (held fixed in the real
MG94xREV fit), fitted MG94xREV branch lengths (real RELAX fit), constant rates across sites, 'partitioned' branch
module: every branch omega_bg (all-branch MG94xREV omega of the real BUSTED fit), target branch m*omega_bg with its
length scaled by (S + m*omega_bg*N)/(S + omega_bg*N) so dS stays at the fitted value and only dN rises
(S, N from power_hyphy_params.py). A target branch of fitted length 0 carries no substitutions; that cell equals
the null by construction and is not simulated.
Tests are run exactly as in the real per-family analysis (BUSTED --srv Yes on the unlabelled tree; RELAX
--test Test on the {Test}=aethiopicum+macrocarpon tree), HyPhy CPU=1, ENV=TOLERATE_NUMERICAL_ERRORS=1.
Seed per replicate: same formula as the earlier numpy runner (fam|fg|mult|rep)."""
import json, re, subprocess, tempfile, pathlib, sys, time, os
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
HYPHY = os.environ.get("HYPHY_BIN", "hyphy")
SIM = HERE / "vendor/hyphy-analyses_SimulateMG94_21d0d5b028/SimulateMG94.bf"
PARAMS = json.load(open(ROOT / "results/power_analysis/family_params.json"))
SN_PATH = ROOT / "results/power_analysis/family_sn.json"
GTR = ("AC", "AT", "CG", "CT", "GT")

def load_json(path):
    """HyPhy can write non-finite numbers (nan/inf) that are not valid JSON; map them to null."""
    txt = pathlib.Path(path).read_text()
    txt = re.sub(r'(?<=[:\[,\s])-?(?:nan|inf|NaN|Infinity)(?=[\s,\]}])', 'null', txt)
    return json.loads(txt)

def build_tree(p, bl, target=None):
    """Newick with fitted lengths and {Test}/{Background} labels. bl: branch -> length."""
    lab = lambda n: "{Test}" if n == target else "{Background}"
    t = p["busted_tree"].strip()
    m4 = re.fullmatch(r"\(\((\w+),(\w+)\),(\w+),(\w+)\);", t)
    if m4 and "Node1" in bl:
        a, b, c, d = m4.groups()
        return (f"(({a}{lab(a)}:{bl[a]!r},{b}{lab(b)}:{bl[b]!r}){lab('Node1')}:{bl['Node1']!r},"
                f"{c}{lab(c)}:{bl[c]!r},{d}{lab(d)}:{bl[d]!r});")
    taxa = re.findall(r"\w+", t)
    assert len(taxa) == 3 and set(taxa) == set(bl), (t, bl)   # 3-taxon tree = unrooted star in the fit
    return "(" + ",".join(f"{x}{lab(x)}:{bl[x]!r}" for x in taxa) + ");"

def seed_of(fam, fg, mult, rep):
    return int(np.frombuffer(f"{fam}|{fg}|{mult}|{rep}".encode(), dtype=np.uint8).sum() * 1000003 + rep) % (2**31 - 1)

def simulate(fam, fg, mult, rep, td, sn):
    p = PARAMS[fam]; w = sn["omega_bg"]; bl = dict(p["branch_lengths"]); target = None
    if fg != "none":
        target = fg
        bl[fg] = bl[fg] * (sn["S"] + mult * w * sn["N"]) / (sn["S"] + w * sn["N"])
    (td / "sim.nwk").write_text(build_tree(p, bl, target) + "\n")
    cmd = [HYPHY, str(SIM), "--tree", str(td / "sim.nwk"), "--sites", str(p["n_codons"]), "--replicates", "1",
           "--seed", str(seed_of(fam, fg, mult, rep)), "--base-frequencies", str(ROOT / p["source"]),
           "--frequency-estimator", "CF3x4"]
    for k in GTR: cmd += ["--" + k, repr(p["gtr"][k])]
    cmd += ["--branch-variation", "partitioned", "--omega-Background", repr(w)]
    if target: cmd += ["--omega-Test", repr(mult * w)]
    cmd += ["--site-variation", "constant", "--extension", ".fas", "--output", str(td / "sim")]
    r = subprocess.run(cmd, capture_output=True, text=True, env={"PATH": "/usr/bin:/bin"})
    fa = td / "sim.replicate.1.fas"
    if not fa.exists(): raise RuntimeError("SimulateMG94 failed: " + (r.stdout + r.stderr)[-400:])
    return fa, bl

def run_tests(fa, td, p, out):
    (td / "b.nwk").write_text(p["busted_tree"] + ("\n" if p["busted_tree"].endswith(";") else ";\n"))
    (td / "r.nwk").write_text(p["relax_tree"] + ("\n" if p["relax_tree"].endswith(";") else ";\n"))
    env = {"PATH": "/usr/bin:/bin"}
    t0 = time.time()
    subprocess.run([HYPHY, "CPU=1", "busted", "--alignment", str(fa), "--tree", str(td / "b.nwk"), "--srv", "Yes",
                    "--output", str(td / "b.json"), "ENV=TOLERATE_NUMERICAL_ERRORS=1"], capture_output=True, env=env)
    out["t_busted"] = time.time() - t0
    try:
        d = load_json(td / "b.json"); out["busted_p"] = d["test results"]["p-value"]
        mg = [x for x in d["fits"] if x.startswith("MG94")][0]
        ba = d["branch attributes"]["0"]
        out["refit_tree_length"] = sum(v.get(mg, 0) or 0 for v in ba.values())
    except Exception as e:
        out["busted_p"] = None; out["busted_err"] = str(e)[:200]
    t0 = time.time()
    subprocess.run([HYPHY, "CPU=1", "relax", "--alignment", str(fa), "--tree", str(td / "r.nwk"), "--test", "Test",
                    "--output", str(td / "r.json"), "ENV=TOLERATE_NUMERICAL_ERRORS=1"], capture_output=True, env=env)
    out["t_relax"] = time.time() - t0
    try:
        d = load_json(td / "r.json"); tr = d["test results"]
        out["relax_p"] = tr["p-value"]; out["relax_k"] = tr["relaxation or intensification parameter"]
    except Exception as e:
        out["relax_p"] = None; out["relax_err"] = str(e)[:200]

def run_one(fam, fg, mult, rep):
    sn = json.load(open(SN_PATH))[fam]; p = PARAMS[fam]
    out = dict(fam=fam, fg=fg, mult=mult, rep=rep, seed=seed_of(fam, fg, mult, rep), simulator="SimulateMG94@21d0d5b028")
    with tempfile.TemporaryDirectory() as td:
        td = pathlib.Path(td)
        fa, bl = simulate(fam, fg, mult, rep, td, sn)
        out["input_tree_length"] = sum(bl.values())
        run_tests(fa, td, p, out)
    return out

if __name__ == "__main__":   # power_hyphy_run.py FAM FG MULT R0 R1 OUT.jsonl
    fam, fg, mult, r0, r1, outp = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    with open(outp, "w") as fh:
        for rep in range(r0, r1):
            fh.write(json.dumps(run_one(fam, fg, mult, rep)) + "\n"); fh.flush()
