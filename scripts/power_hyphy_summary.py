#!/usr/bin/env python3
"""Job 4a summary: BUSTED and RELAX rejection rates at alpha = 0.05 per family x target branch x dN/dS multiplier,
from the SimulateMG94 replicates (results/power_analysis/hyphy_sims/*.jsonl). Exact (Clopper-Pearson) 95% CIs.
Rates use replicates with a valid p-value; failed fits are counted and reported, not dropped silently.
Cells whose target branch has fitted length 0 are not simulated: dN/dS on a branch with no substitutions has no
effect, so the cell equals the null by construction and is reported as such (simulated = no).
Per-family columns (2026-12-07): n_taxa; fitted S. aethiopicum and S. macrocarpon terminal branch lengths (MG94xREV,
substitutions per nucleotide site); expected substitutions on the S. aethiopicum branch = length x 3 x codons; and the
observed codon differences between S. aethiopicum and its sister S. anguivi in the real alignment (synonymous /
non-synonymous; an upper bound on the changes the S. aethiopicum branch can carry).
Writes results/power_analysis/Table_power_codon.tsv; copies it and the README to results/figures/."""
import json, pathlib, collections
from scipy.stats import beta
ROOT = pathlib.Path(__file__).resolve().parents[1]
P = json.load(open(ROOT / "results/power_analysis/family_params.json"))
recs = [json.loads(l) for f in sorted((ROOT / "results/power_analysis/hyphy_sims").glob("*.jsonl")) for l in open(f)]
cells = collections.defaultdict(list)
for r in recs: cells[(r["fam"], r["fg"], r["mult"])].append(r)

import itertools, shutil
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {"".join(c): _AA[i] for i, c in enumerate(itertools.product("TCAG", repeat=3))}
def sister_diffs(fam):
    seq = {}; h = None
    for l in open(ROOT / P[fam]["source"]):
        l = l.strip()
        if l.startswith(">"): h = l[1:].split()[0]; seq[h] = ""
        elif h: seq[h] += l.upper()
    a, b = seq.get("aethiopicum"), seq.get("anguivi")
    if not (a and b): return "NA", "NA"
    syn = non = 0
    for i in range(0, min(len(a), len(b)) - 2, 3):
        c1, c2 = a[i:i+3], b[i:i+3]
        if "-" in c1 + c2 or c1 == c2: continue
        if CODE.get(c1) == CODE.get(c2): syn += 1
        else: non += 1
    return syn, non

def cp(k, n):
    if n == 0: return (float("nan"),) * 2
    return (0.0 if k == 0 else beta.ppf(0.025, k, n - k + 1), 1.0 if k == n else beta.ppf(0.975, k + 1, n - k))

rows = ["family\tn_taxa\tbl_aethiopicum\tbl_macrocarpon\taeth_expected_subs\taeth_vs_anguivi_syn_codon_diffs\t"
        "aeth_vs_anguivi_nonsyn_codon_diffs\ttarget_branch\tdNdS_multiplier\tsimulated\tfitted_target_branch_length\tn_reps\t"
        "busted_n_valid\tbusted_reject\tbusted_rate\tbusted_CI95\trelax_n_valid\trelax_reject\trelax_rate\trelax_CI95\t"
        "median_refit_over_input_tree_length"]
for fam in P:
    bl = P[fam]["branch_lengths"]; nt = P[fam]["n_seq"]; ba = bl.get("aethiopicum", 0); bm = bl.get("macrocarpon", 0)
    exp = round(ba * 3 * P[fam]["n_codons"], 2); ss, nn = sister_diffs(fam)
    fcols = [fam, nt, f"{ba:.6f}", f"{bm:.6f}", exp, ss, nn]
    for fg, mults in (("none", (1,)), ("aethiopicum", (2, 5, 10)), ("macrocarpon", (2, 5, 10))):
        for m in mults:
            src = (fam, fg, m) if (fg == "none" or bl.get(fg, 0) > 0) else (fam, "none", 1)
            rs = cells.get(src, []); sim = "yes" if src == (fam, fg, m) else "no (zero-length branch; = null)"
            out = []
            for t in ("busted", "relax"):
                v = [r[f"{t}_p"] for r in rs if r.get(f"{t}_p") is not None]
                k = sum(p < 0.05 for p in v); lo, hi = cp(k, len(v))
                out += [len(v), k, f"{k/len(v):.3f}" if v else "NA", f"{lo:.3f}-{hi:.3f}" if v else "NA"]
            ratio = sorted(r["refit_tree_length"] / r["input_tree_length"] for r in rs
                           if r.get("refit_tree_length") and r.get("input_tree_length"))
            med = f"{ratio[len(ratio)//2]:.3f}" if ratio else "NA"
            blv = bl.get(fg, "") if fg != "none" else ""
            rows.append("\t".join(map(str, [*fcols, fg, m, sim, blv, len(rs), *out, med])))
(ROOT / "results/power_analysis/Table_power_codon.tsv").write_text("\n".join(rows) + "\n")
FIGS = ROOT / "results/figures"
shutil.copy(ROOT / "results/power_analysis/Table_power_codon.tsv", FIGS / "Table_power_codon.tsv")
shutil.copy(ROOT / "results/power_analysis/README.md", FIGS / "README_power_analysis.md")
print("\n".join(rows))
