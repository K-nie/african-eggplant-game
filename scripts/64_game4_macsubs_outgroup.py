#!/usr/bin/env python
"""Paper 1 (§3.7 reduced) — GAME4 macrocarpon-branch substitution count on the TRUE chr10
ortholog, polarised with tomato + potato GAME4 (S. torvum has no chr10-type copy).

The old count (14 macrocarpon substitutions) was on the chr8 transposed paralog with a
S. torvum outgroup. The true GAME4 is the chr10 copy (README 26), a three-ingroup-taxon
family (aeth, anguivi, macrocarpon) with no torvum ortholog, so polarisation uses the
tomato (Solyc12g006460 / NP_001352903.1) and potato (XP_006351981.1) GAME4 proteins as the
outgroup. We align the five proteins (MAFFT), Fitch-reconstruct on the fixed, biologically
determined topology (((aeth,anguivi),macrocarpon),(tomato,potato)), and count lineage-specific
substitutions on the macrocarpon branch (mac != its parent node, the ingroup MRCA) and, as the
coding-conservation check, on the aethiopicum branch.

Inputs : results/game4_identity/og0000319.faa          (chr10 aeth/ang/mac extracted below)
         results/game4_identity/refs/{tomato,potato}_GAME4.faa
Outputs: results/tables/Table_P1_game4_macsubs_chr10.tsv   per-site substitutions + totals
Tool: MAFFT (eggplant-phase1). Stdlib only otherwise.
"""
from __future__ import annotations
import subprocess, tempfile, os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAFFT = Path.home() / "miniconda3/envs/eggplant-phase1/bin/mafft"
OGFAA = ROOT / "results/game4_identity/og0000319.faa"
TOM = ROOT / "results/game4_identity/refs/tomato_GAME4.faa"
POT = ROOT / "results/game4_identity/refs/potato_GAME4.faa"
OUT = ROOT / "results/tables/Table_P1_game4_macsubs_chr10.tsv"

CHR10 = {"aet_Solaet3_10g021600.1": "aethiopicum",
         "ang_Solang8_10g021550.1": "anguivi",
         "mac_Solmac3_10g020950.1": "macrocarpon"}
AA = set("ACDEFGHIKLMNPQRSTVWY")


def read_faa(path):
    seqs, name = {}, None
    for ln in Path(path).read_text().splitlines():
        if ln.startswith(">"):
            name = ln[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def fitch_site(states, topo):
    """states: dict tip->char. topo: nested tuples. Returns dict node->set then assigned."""
    # bottom-up
    up = {}
    def post(n):
        if isinstance(n, str):
            up[n] = {states[n]}; return up[n]
        s = [post(c) for c in n]
        inter = set.intersection(*s)
        up[n] = inter if inter else set.union(*s)
        return up[n]
    post(topo)
    # top-down assignment
    assign = {}
    def pre(n, parent_state):
        if isinstance(n, str):
            assign[n] = states[n]; return
        if parent_state is not None and parent_state in up[n]:
            assign[n] = parent_state
        else:
            assign[n] = sorted(up[n])[0]
        for c in n:
            pre(c, assign[n])
    pre(topo, None)
    return assign


def main():
    og = read_faa(OGFAA)
    tom = read_faa(TOM); pot = read_faa(POT)
    tom_name = next(iter(tom)); pot_name = next(iter(pot))
    seqs = {}
    for k, sp in CHR10.items():
        seqs[sp] = og[k]
    seqs["tomato"] = tom[tom_name]
    seqs["potato"] = pot[pot_name]

    # MAFFT align the 5 proteins
    with tempfile.NamedTemporaryFile("w", suffix=".faa", delete=False) as tf:
        for sp, s in seqs.items():
            tf.write(f">{sp}\n{s}\n")
        inp = tf.name
    aln_txt = subprocess.run([str(MAFFT), "--auto", "--quiet", inp],
                             capture_output=True, text=True, check=True).stdout
    os.unlink(inp)
    aln = {}
    name = None
    for ln in aln_txt.splitlines():
        if ln.startswith(">"):
            name = ln[1:].strip(); aln[name] = []
        elif name:
            aln[name].append(ln.strip())
    aln = {k: "".join(v) for k, v in aln.items()}
    L = len(next(iter(aln.values())))

    # fixed topology: ((aeth,anguivi),macrocarpon) ingroup, (tomato,potato) outgroup
    topo = ((("aethiopicum", "anguivi"), "macrocarpon"), ("tomato", "potato"))
    N1 = ("aethiopicum", "anguivi")           # anc(aeth,ang)
    # we need node handles; reconstruct per-site and read parent states by recomputation
    mac_subs, aeth_subs = [], []
    ncol = 0
    rows = []
    for i in range(L):
        col = {sp: aln[sp][i] for sp in aln}
        if any(col[sp] not in AA for sp in ("aethiopicum", "anguivi", "macrocarpon",
                                            "tomato", "potato")):
            continue
        ncol += 1
        assign = fitch_site(col, topo)
        # macrocarpon parent = ingroup MRCA = node (((aeth,ang),mac)) -> assign[node]
        ingroup_mrca = assign[(("aethiopicum", "anguivi"), "macrocarpon")]
        aeth_anc = assign[("aethiopicum", "anguivi")]
        mac = col["macrocarpon"]; aeth = col["aethiopicum"]
        if mac != ingroup_mrca:
            mac_subs.append((ncol, ingroup_mrca, mac))
            rows.append((ncol, "macrocarpon", ingroup_mrca, mac))
        if aeth != aeth_anc:
            aeth_subs.append((ncol, aeth_anc, aeth))
            rows.append((ncol, "aethiopicum", aeth_anc, aeth))

    OUT.write_text(
        "# GAME4 (chr10 Solaet3_10g021600) lineage substitutions, tomato+potato-polarised\n"
        f"# alignment L={L}, scored columns (gap-free, all 5 taxa)={ncol}\n"
        f"# macrocarpon-branch substitutions = {len(mac_subs)}; "
        f"aethiopicum-branch = {len(aeth_subs)}\n"
        "site\tbranch\tancestral\tderived\n"
        + "".join(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\n" for r in sorted(rows)))
    print(f"GAME4 chr10: scored {ncol} columns")
    print(f"  macrocarpon-branch substitutions = {len(mac_subs)}  (OLD chr8 count = 14)")
    print(f"  aethiopicum-branch substitutions = {len(aeth_subs)}  (coding-conservation check)")
    print(f"wrote {OUT.name}")


if __name__ == "__main__":
    main()
