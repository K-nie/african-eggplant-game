#!/usr/bin/env python3
"""Phase 1b turnover recount. Ordered Sankoff (cost = |i-j|) copy-number parsimony.
Turnover per gene = minimum total |copy-number delta| summed over all tree branches.

Two trees:
  (A) ingroup-only 4-taxon  (((aeth,ang),mac),torvum)        [reproduces the first pass]
  (B) tomato-rooted 5-taxon ((((aeth,ang),mac),torvum),tomato)
Tree (B) lets a clade-wide loss (e.g. GAME25: all ingroup 0, tomato 1) place a loss
event on the clade stem, which tree (A) cannot see. Includes E8 + GAME8 (finalised)."""
import sys

# ---- ordered Sankoff on a rooted binary tree given as nested tuples ----
def sankoff(tree, leafcounts):
    maxN = max(leafcounts.values())
    states = list(range(maxN + 1))
    def cost(n):
        if isinstance(n, str):
            c = leafcounts[n]
            return {s: (0 if s == c else float("inf")) for s in states}
        # internal: two or more children
        kids = [cost(k) for k in n]
        out = {}
        for s in states:
            tot = 0
            for kc in kids:
                tot += min(kc[j] + abs(s - j) for j in states)
            out[s] = tot
        return out
    root = cost(tree)
    return int(min(root.values()))

# ---- copy-number vectors (aeth, ang, mac, tor) + tomato (canonical single ortholog = 1) ----
# clade counts from Table_P1b (GAME4/GAME7 corrected); E8/GAME8 finalised this round.
GENES = {
 # gene        class        aeth ang mac tor  tomato
 "GAME1":   ("core",        (1,1,1,1), 1),
 "GAME2":   ("core",        (1,1,1,2), 1),
 "GAME4":   ("core",        (1,1,1,0), 1),
 "GAME6":   ("core",        (1,1,2,1), 1),
 "GAME7":   ("core",        (1,1,1,0), 1),
 "GAME11":  ("core",        (1,1,1,1), 1),
 "GAME12":  ("core",        (1,1,1,1), 1),
 "GAME8":   ("core",        (1,2,1,1), 1),   # NEW: 061027 synteny-orthoset
 "GAME31":  ("detox",       (2,2,4,4), 1),
 "GAME17":  ("detox",       (1,1,0,0), 1),
 "GAME18":  ("detox",       (1,1,1,0), 1),
 "GAME25":  ("detox",       (0,0,0,0), 1),   # clade-wide loss, tomato retains
 "E8":      ("detox",       (1,1,0,1), 1),   # NEW: multi-tag present aeth/ang/tor, absent mac
 "GAME9_ERF":("regulator",  (1,1,1,2), 1),
 "GAME15":  ("scaffold",    (1,1,1,1), 1),
 "SGT1":    ("sterolGT",    (5,5,1,1), 1),
 "SGT2":    ("sterolGT",    (1,1,1,1), 1),
 "SGT3":    ("sterolGT",    (1,1,1,1), 1),
}

TREE_A = ((("aeth","ang"),"mac"),"torvum")                 # ingroup only (rooted at torvum split)
TREE_B = (((("aeth","ang"),"mac"),"torvum"),"tomato")      # tomato-rooted

def run(tree, with_tomato, label, exclude=()):
    print(f"\n### {label} ###")
    print("gene\tclass\tcounts\ttomato\tturnover")
    byclass = {}
    for g,(cls,(a,ag,m,t),tom) in GENES.items():
        if g in exclude: continue
        lc = {"aeth":a,"ang":ag,"mac":m,"torvum":t}
        if with_tomato: lc["tomato"] = tom
        tv = sankoff(tree, lc)
        toms = str(tom) if with_tomato else "-"
        print(f"{g}\t{cls}\t{a}/{ag}/{m}/{t}\t{toms}\t{tv}")
        byclass.setdefault(cls, []).append(tv)
    print("-- class means --")
    # periphery = detox + regulator + scaffold
    peri = []
    for cls in ["core","detox","regulator","scaffold","sterolGT"]:
        if cls in byclass:
            v = byclass[cls]
            print(f"{cls}: n={len(v)} mean={sum(v)/len(v):.3f} total={sum(v)}")
        if cls in ("detox","regulator","scaffold"):
            peri += byclass.get(cls, [])
    core = byclass.get("core", [])
    print(f"PERIPHERY(detox+reg+scaffold): n={len(peri)} mean={sum(peri)/len(peri):.3f}")
    print(f"CORE: n={len(core)} mean={sum(core)/len(core):.3f}")

if __name__ == "__main__":
    # (A) validation: ingroup-only, EXCLUDE E8+GAME8 (as the first pass did) -> should match first pass
    run(TREE_A, False, "A: ingroup-only 4-taxon, E8+GAME8 excluded (reproduce first pass)",
        exclude=("E8","GAME8"))
    # (A') ingroup-only, now WITH E8+GAME8
    run(TREE_A, False, "A': ingroup-only 4-taxon, E8+GAME8 INCLUDED")
    # (B) tomato-rooted, WITH E8+GAME8  -> the deliverable
    run(TREE_B, True, "B: tomato-rooted 5-taxon, E8+GAME8 INCLUDED (clade-level losses counted)")
