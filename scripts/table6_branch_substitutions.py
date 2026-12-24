#!/usr/bin/env python3
"""Table 6 branch substitution counts, rebuilt for every family (2026-12-08).

Tree (((S. aethiopicum, S. anguivi), S. macrocarpon), outgroup). Amino-acid alignments of the Table 6 ingroups
(results/game_selection/_pathway/<FAM>/<FAM>.pep.aln.faa; GAME7: the corrected 3-taxon rerun) with the outgroup
recorded for each family in Table_P1_macrocarpon_substitutions.tsv:
  S. torvum (from the same alignment) .. GAME1, GAME2, GAME6, GAME11, SGT1, SGT2, SGT3
  tomato Solyc07g062520 (ITAG4.0) ...... GAME7 (the former S. torvum copy is a paralog; 2026-12-23: was Solyc07g062510,
                                         the tandem neighbour; Solyc07g062520 is 100% identical to NP_001352907.1)
  tomato UniProt A0A3Q7EZV4 ............ GAME18 (full-length; the ITAG4.0 model is N-terminally truncated)
  tomato Solyc12g006460 + potato XM_006351919 .. GAME4 (chr10 copy)
Tomato/potato outgroups are added with MAFFT 7.526 --localpair --maxiterate 1000 on the ungapped ingroup +
outgroup proteins; for S. torvum the published alignment is used as is. Only columns with a residue in all three
ingroup taxa and in every outgroup are scored.

Counting rule per column (X = S. aethiopicum + S. anguivi state when they agree, M = S. macrocarpon, O = outgroup
state; with two outgroups O must be shared, otherwise the column is 'outgroups disagree'):
  M == X ................ no S. macrocarpon change
  O == X, M != X ........ 1 change on the S. macrocarpon branch (resolved)
  O == M, X != M ........ change on the aeth+anguivi stem, none on the S. macrocarpon branch
  O third state (O != X, O != M, X != M): two changes are needed and three ancestral states are equally
      parsimonious; reported separately as 'third_state' and NOT in the resolved S. macrocarpon count.
  aeth != anguivi ....... terminal change on S. aethiopicum if only anguivi matches M or O, on S. anguivi if only
      aeth does; if each matches one of them the column is a parsimony tie ('aeth_anguivi_unresolved').
The published counts used Fitch parsimony with ties broken by alphabetical order of the residue letters
(scripts/42_threeway_convergence.py): at a third-state site the root is set to O and the ingroup ancestor to the
alphabetically first of X and M, so the S. macrocarpon branch was charged whenever M sorts after X. That rule is
reproduced here as 'fitch_alpha' for comparison.
Writes results/table6_branch_subs/{Table_branch_substitutions.tsv, sites.tsv}."""
import re, subprocess, collections, pathlib, itertools
ROOT = pathlib.Path(__file__).resolve().parents[1]
P = ROOT / "results/game_selection/_pathway"; O = ROOT / "results/table6_branch_subs"; O.mkdir(exist_ok=True)
MAFFT = "mafft"
AA = set("ACDEFGHIKLMNPQRSTVWY")
CODE = {"".join(c): "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[i]
        for i, c in enumerate(itertools.product("TCAG", repeat=3))}
def rf(p):
    d = {}; h = None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): h = l[1:].split()[0]; d[h] = []
        elif h: d[h].append(l)
    return {k: "".join(v) for k, v in d.items()}
def tr(nt):
    nt = nt.upper().replace("-", ""); p = "".join(CODE.get(nt[i:i+3], "X") for i in range(0, len(nt) - 2, 3))
    return p.rstrip("*")
ITAG = rf(ROOT / "data/genomes/tomato_ITAG4.0/ITAG4.0_proteins.fasta")
def itag(g): return next(v for k, v in ITAG.items() if k.startswith(g + ".")).rstrip("*")
OUT = {"GAME7": {"tomato": itag("Solyc07g062520")},
       "GAME18": {"tomato": list(rf(O / "tomato_GAME18_A0A3Q7EZV4.faa").values())[0]},
       "GAME4": {"tomato": itag("Solyc12g006460"),
                 "potato": tr(list(rf(ROOT / "results/game4_polarize/potato_GAME4_XM_006351919_cds.fna").values())[0])}}
FAMS = ["GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11", "SGT1", "SGT2", "SGT3", "GAME4_chr8", "GAME9", "GAME4_aug28"]
# extra rows (2026-12-08): GAME4_chr8 = the chromosome-8 copies (Solaet3_08g005700, Solang8_08g006260, Solmac3_08g005930)
# with S. torvum Soltor1_08g005850 as outgroup, taken from the original chr8 GAME4 family alignment
# (results/game_selection/GAME4/GAME4.pep.aln.faa); GAME9 = results/game9_locus/selection/GAME9.pep.aln.faa (S. torvum outgroup);
# GAME4_aug28 = the original 2026-08-28 4-taxon alignment behind the earlier ("old") GAME4 codon results
# (results/table6_branch_subs/game4_chr8_original/, from the cluster): its S. aethiopicum, S. anguivi and S. macrocarpon
# sequences are the CHROMOSOME-10 genes; only the S. torvum outgroup is the chromosome-8 paralog Soltor1_08g005850.

def alignment(fam):
    if fam == "GAME4_chr8":
        a = rf(ROOT / "results/game_selection/GAME4/GAME4.pep.aln.faa")
        pick = {"aethiopicum": "aethiopicum__Solaet3_08g005700.1", "anguivi": "anguivi__Solang8_08g006260.1",
                "macrocarpon": "macrocarpon__Solmac3_08g005930.1", "torvum": "torvum__Soltor1_08g005850.1"}
        sub = {k: a[v] for k, v in pick.items()}
        keep = [i for i in range(len(sub["aethiopicum"])) if any(sub[k][i] != "-" for k in sub)]   # drop all-gap columns
        return {k: "".join(v[i] for i in keep) for k, v in sub.items()}, ["torvum"]
    if fam == "GAME4_aug28":
        return {k: tr(v) for k, v in rf(O / "game4_chr8_original/GAME4.codon.fasta").items()}, ["torvum"]
    if fam == "GAME9":
        return rf(ROOT / "results/game9_locus/selection/GAME9.pep.aln.faa"), ["torvum"]
    if fam == "GAME7":
        ing = {k: tr(v) for k, v in rf(P / "GAME7_rerun_tomato3taxon/ingroup.codon.fasta").items()}
    elif fam == "GAME2":
        # 2026-12-23: S. torvum outgroup = the syntenic chr7 copy Soltor1_07g014590 (truncated model, C-terminal 200 of
        # 502 codons) instead of the chr10 gene Soltor1_10g021360 (results/pathway_ortholog_audit)
        ing = rf(ROOT / "results/game2_torvum_chr7/GAME2_chr7.pep.aln.faa")   # gapped MAFFT protein alignment
    else:
        ing = rf(P / fam / f"{fam}.pep.aln.faa")
    if fam not in OUT:
        return {k: ing[k] for k in ("aethiopicum", "anguivi", "macrocarpon", "torvum")}, ["torvum"]
    seqs = {k: ing[k].replace("-", "") for k in ("aethiopicum", "anguivi", "macrocarpon")}; seqs.update(OUT[fam])
    fa = O / f"{fam}.in.faa"; fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    r = subprocess.run([MAFFT, "--quiet", "--localpair", "--maxiterate", "1000", str(fa)], capture_output=True, text=True, check=True)
    al = {}; h = None
    for l in r.stdout.splitlines():
        if l.startswith(">"): h = l[1:].strip(); al[h] = ""
        else: al[h] += l.strip().upper()
    (O / f"{fam}.aln.faa").write_text("".join(f">{k}\n{v}\n" for k, v in al.items())); fa.unlink()
    return al, list(OUT[fam])

rows = []; sites = []
for fam in FAMS:
    al, outs = alignment(fam)
    c = collections.Counter(); ncol = 0
    aeth_pos = []; k_ = 0
    for ch in al["aethiopicum"]:
        if ch != "-": k_ += 1
        aeth_pos.append(k_ if ch != "-" else None)
    for i in range(len(al["aethiopicum"])):
        a, n, m = al["aethiopicum"][i], al["anguivi"][i], al["macrocarpon"][i]; os_ = [al[o][i] for o in outs]
        if any(x not in AA for x in [a, n, m] + os_): continue
        ncol += 1
        o = os_[0] if len(set(os_)) == 1 else None
        # published rule: Fitch, root = outgroup if possible, ties by alphabetical order
        def fitch(*s):
            inter = set.intersection(*s); return inter if inter else set.union(*s)
        s1 = fitch({a}, {n}); s2 = fitch(s1, {m}); so = fitch(*[{x} for x in os_]); sr = fitch(s2, so)
        root = (os_[0] if os_[0] in sr else min(sr)); anc2 = root if root in s2 else min(s2); anc1 = anc2 if anc2 in s1 else min(s1)
        c["fitch_alpha_mac"] += (m != anc2); c["fitch_alpha_aeth"] += (a != anc1)
        # stated rule
        if a != n:
            n_anc = o is not None and (n == m or n == o); a_anc = o is not None and (a == m or a == o)
            if n_anc and not a_anc: c["aeth_terminal"] += 1; kind = "S. aethiopicum terminal"
            elif a_anc and not n_anc: c["anguivi_terminal"] += 1; kind = "S. anguivi terminal"
            else: c["aeth_anguivi_unresolved"] += 1; kind = "aeth/anguivi unresolved (tie)"
            x = None
        else: x = a
        if x is not None and m != x:
            if o is None: c["outgroups_disagree"] += 1; kind = "outgroups disagree"
            elif o == x: c["mac_resolved"] += 1; kind = "S. macrocarpon branch"
            elif o == m: c["stem"] += 1; kind = "aeth+anguivi stem"
            else: c["third_state"] += 1; kind = "third state"
        elif x is not None: continue
        sites.append((fam, i + 1, aeth_pos[i], a, n, m, ",".join(os_), kind, int(m != anc2)))
    rows.append((fam, "+".join(outs), ncol, c["mac_resolved"], c["third_state"], c["stem"], c["outgroups_disagree"],
                 c["aeth_terminal"], c["anguivi_terminal"], c["aeth_anguivi_unresolved"], c["fitch_alpha_mac"], c["fitch_alpha_aeth"]))
H = ["family", "outgroup", "scored_columns", "mac_branch_resolved", "mac_third_state", "aeth_anguivi_stem",
     "outgroups_disagree", "aeth_terminal", "anguivi_terminal", "aeth_anguivi_unresolved", "fitch_alpha_mac", "fitch_alpha_aeth"]
with open(O / "Table_branch_substitutions.tsv", "w") as f:
    f.write("# Table 6 branch substitutions rebuilt (scripts/table6_branch_substitutions.py). mac_branch_resolved = outgroup "
            "carries the aeth+anguivi residue; mac_third_state = outgroup, aeth+anguivi and S. macrocarpon all differ (reported "
            "separately); fitch_alpha_* = the published rule (alphabetical tie-break).\n")
    f.write("\t".join(H) + "\n")
    for r in rows: f.write("\t".join(map(str, r)) + "\n")
with open(O / "sites.tsv", "w") as f:
    f.write("family\taln_col\taeth_residue\taethiopicum\tanguivi\tmacrocarpon\toutgroup\tclass\tfitch_alpha_mac_change\n")
    for s in sites: f.write("\t".join(map(str, s)) + "\n")
print("\t".join(H))
for r in rows: print("\t".join(map(str, r)))
