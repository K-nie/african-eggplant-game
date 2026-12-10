#!/usr/bin/env python3
"""GAME4 (chr10 copy alignment, 3 taxa): where are the S. macrocarpon vs S. aethiopicum/S. anguivi codon
differences, and on which branch did they arise? (2026-12-07)

Inputs: the Table 6 codon alignment (results/game_selection/_pathway/GAME4/GAME4.cds.fna: aethiopicum = Solaet3_10g021600,
anguivi = Solang8_10g021550, macrocarpon = Solmac3_10g020950), tomato GAME4 Solyc12g006460.2.1 (ITAG4.0 CDS) and potato
GAME4 (RefSeq XM_006351919.2, S. tuberosum DM, annotated "beta-amyrin 11-oxidase"; identified as the ortholog by
tblastn of tomato GAME4 against S. tuberosum RefSeq mRNAs: 94% identity, next hit 51%). S. etuberosum
Soletu1_12g005130 (92% to tomato, chr12) is carried as an independent check of the outgroup state.
1. The two outgroups are added by protein alignment (MAFFT 7.526 --localpair --maxiterate 1000 on all five translations)
   and back-translation; only columns where the three ingroup sequences have residues are scored (= the 482 Table 6 codons).
2. Every codon column where S. macrocarpon differs from S. aethiopicum or S. anguivi is listed with its codon position
   in each ingroup CDS, the exon it falls in (from the GFF CDS records, longest isoform), and syn/non-syn.
3. Polarization by parsimony with both outgroups (amino acid for non-synonymous, codon for synonymous
   differences): outgroups share the aeth/anguivi state -> change on the
   S. macrocarpon branch; outgroups share the macrocarpon codon -> change on the aeth+anguivi stem; otherwise
   (outgroups disagree, or match neither) -> unresolved.
4. Clustering: positions of the non-synonymous differences along the protein vs a uniform spread (one-sample
   Kolmogorov-Smirnov) and per exon (observed vs expected by exon length, exact multinomial approximated by a
   chi-square goodness-of-fit, plus the largest count in any 50-codon window vs 10,000 uniform permutations, seed 1).
Writes results/game4_polarize/{game4_5taxa.codon.fna, game4_differences.tsv, summary.txt}."""
import re, subprocess, itertools, collections, pathlib, random
from scipy.stats import kstest, chisquare
ROOT = pathlib.Path(__file__).resolve().parents[1]; O = ROOT / "results/game4_polarize"
MAFFT = "mafft"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {"".join(c): AA[i] for i, c in enumerate(itertools.product("TCAG", repeat=3))}
def rf(p):
    d = {}; h = None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): h = l[1:].split()[0]; d[h] = []
        elif h: d[h].append(l)
    return {k: "".join(v).upper() for k, v in d.items()}
def tr(s): return "".join(CODE.get(s[i:i+3], "X") for i in range(0, len(s) - 2, 3))

ing = rf(ROOT / "results/game_selection/_pathway/GAME4/GAME4.cds.fna")
ITAG = rf(ROOT / "results/phase1b_pangenome/_label_audit_inputs/ITAG4.0_CDS.fasta")
out = {"tomato": ITAG["Solyc12g006460.2.1"], "potato": list(rf(O / "potato_GAME4_XM_006351919_cds.fna").values())[0],
       "etuberosum": list(rf(O / "setu_GAME4_cds_all.fna").values())[0]}
for k in out:
    if CODE.get(out[k][-3:]) == "*": out[k] = out[k][:-3]
L = len(ing["aethiopicum"]) // 3
# protein profile alignment: ingroup protein alignment kept fixed, outgroups added (--add --keeplength would drop
# outgroup insertions relative to the ingroup, which is what we want: only ingroup columns are scored)
(O / "ing.faa").write_text("".join(f">{k}\n{tr(v)}\n" for k, v in ing.items()))
(O / "out.faa").write_text("".join(f">{k}\n{tr(v)}\n" for k, v in out.items()))
(O / "all.faa").write_text((O / "ing.faa").read_text() + (O / "out.faa").read_text())
r = subprocess.run([MAFFT, "--quiet", "--localpair", "--maxiterate", "1000", str(O / "all.faa")],
                   capture_output=True, text=True, check=True)
pal = {}; h = None
for l in r.stdout.splitlines():
    if l.startswith(">"): h = l[1:].split()[0]; pal[h] = ""
    else: pal[h] += l.strip()
allnt = {**ing, **out}
def backtr(k):
    s = []; j = 0
    for a in pal[k]:
        if a == "-": s.append("---")
        else: s.append(allnt[k][3*j:3*j+3]); j += 1
    return s
bt = {k: backtr(k) for k in pal}
# keep only columns where all three ingroup sequences have a residue (the 3-taxon alignment has no internal gaps,
# so these columns are exactly its 482 codons, in order)
keep = [i for i in range(len(pal["aethiopicum"])) if all(pal[k][i] != "-" for k in ("aethiopicum", "anguivi", "macrocarpon"))]
cod = {k: "".join(bt[k][i] for i in keep) for k in pal}
assert all(cod[k] == ing[k] for k in ing), "ingroup codons changed by realignment"
idp = {k: sum(1 for i in keep if pal[k][i] == pal["aethiopicum"][i]) / len(keep) for k in out}
print("outgroup amino-acid identity to S. aethiopicum over ingroup columns:", {k: round(v, 3) for k, v in idp.items()})
assert all(len(v) == 3 * L for v in cod.values()), {k: len(v) for k, v in cod.items()}
(O / "game4_5taxa.codon.fna").write_text("".join(f">{k}\n{v}\n" for k, v in cod.items()))

def exons(gff, gene, pref):
    """CDS segments of the gene's longest isoform, in CDS order (strand-aware) -> list of (exon_no, start_nt, end_nt) in CDS coords."""
    segs = collections.defaultdict(list)
    for line in open(gff):
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS": continue
        m = re.search(r"Parent=mRNA:([^;\s]+)", f[8])
        if m and m.group(1).startswith(gene + "."): segs[m.group(1)].append((int(f[3]), int(f[4]), f[6], f[0]))
    mid = max(segs, key=lambda k: sum(b - a + 1 for a, b, _, _ in segs[k]))
    s = sorted(segs[mid], key=lambda x: x[0], reverse=(segs[mid][0][2] == "-"))
    out_ = []; pos = 1
    for i, (a, b, st, ch) in enumerate(s, 1):
        out_.append((i, pos, pos + (b - a), a, b, st, ch)); pos += b - a + 1
    return out_, mid
EX = {"aethiopicum": exons(ROOT / "data/genomes/aethiopicum/Saethiopicum_genes.gff3", "Solaet3_10g021600", "Solaet3"),
      "macrocarpon": exons(ROOT / "data/genomes/macrocarpon/Smacrocarpon_genes.gff3", "Solmac3_10g020950", "Solmac3")}
def exon_of(sp, codon_idx):         # codon_idx 1-based along the (ungapped) ingroup CDS
    nt = 3 * (codon_idx - 1) + 1
    for i, a, b, *_ in EX[sp][0]:
        if a <= nt <= b: return i
    return None

rows = []
ungap = {k: 0 for k in ("aethiopicum", "anguivi", "macrocarpon")}
for c in range(L):
    cc = {k: cod[k][3*c:3*c+3] for k in cod}
    for k in ungap:
        if cc[k] != "---": ungap[k] += 1
    m, a, n = cc["macrocarpon"], cc["aethiopicum"], cc["anguivi"]
    if "-" in m + a + n or (m == a and m == n): continue
    if m == a == n: continue
    def kind(x, y): return "same" if x == y else ("syn" if CODE.get(x) == CODE.get(y) else "nonsyn")
    ka, kn = kind(m, a), kind(m, n)
    if ka == "same" and kn == "same": continue
    t, p = cc["tomato"], cc["potato"]
    ns_site = "nonsyn" in (ka, kn)
    st = (lambda x: CODE.get(x, "-")) if ns_site else (lambda x: x)   # amino acid for non-syn, codon for syn
    # ancestral S. aethiopicum + S. anguivi state: shared, or (when they differ) undefined
    ingroup = st(a) if st(a) == st(n) else None
    if "-" in t + p: branch = "unresolved (outgroup gapped)"
    elif st(t) == st(p):
        o = st(t)
        if ingroup is None: branch = "S. aethiopicum vs S. anguivi differ"
        elif o == ingroup: branch = "S. macrocarpon branch"
        elif o == st(m): branch = "aethiopicum+anguivi stem"
        else: branch = "unresolved (outgroups share a third state)"
    else: branch = "unresolved (tomato and potato differ)"
    e = cc["etuberosum"]; etu_agrees = ("NA" if "-" in e or not branch.startswith(("S. macro", "aethiop")) else
        str(st(e) == (ingroup if branch.startswith("S. macro") else st(m))))
    rows.append(dict(col=c + 1, aeth_codon_no=ungap["aethiopicum"], mac_codon_no=ungap["macrocarpon"],
                     aeth_exon=exon_of("aethiopicum", ungap["aethiopicum"]), mac_exon=exon_of("macrocarpon", ungap["macrocarpon"]),
                     macrocarpon=f"{m}({CODE[m]})", aethiopicum=f"{a}({CODE[a]})", anguivi=f"{n}({CODE[n]})",
                     tomato=f"{t}({CODE.get(t,'-')})", potato=f"{p}({CODE.get(p,'-')})", etuberosum=f"{e}({CODE.get(e,'-')})",
                     mac_vs_aeth=ka, mac_vs_anguivi=kn, branch=branch, etuberosum_agrees=etu_agrees))
cols = list(rows[0].keys())
with open(O / "game4_differences.tsv", "w") as f:
    f.write("\t".join(cols) + "\n")
    for r_ in rows: f.write("\t".join(str(r_[k]) for k in cols) + "\n")

# summary + clustering
lines = []
P = lambda *x: lines.append(" ".join(str(y) for y in x))
P("GAME4 chr10-copy alignment:", L, "codon columns; exons (CDS order, CDS-nt ranges):")
for sp in EX: P(" ", sp, EX[sp][1], [(i, a, b) for i, a, b, *_ in EX[sp][0]])
for lab, key in (("mac vs aeth", "mac_vs_aeth"), ("mac vs anguivi", "mac_vs_anguivi")):
    P(lab, dict(collections.Counter(r_[key] for r_ in rows if r_[key] != "same")))
for kind_ in ("nonsyn", "syn"):
    sub = [r_ for r_ in rows if r_["mac_vs_aeth"] == kind_ or (r_["mac_vs_aeth"] == "same" and r_["mac_vs_anguivi"] == kind_)]
    P(f"{kind_}: n={len(sub)} by branch", dict(collections.Counter(r_["branch"] for r_ in sub)),
      "| by macrocarpon exon", dict(sorted(collections.Counter(r_["mac_exon"] for r_ in sub).items())))
ns = [r_["mac_codon_no"] for r_ in rows if "nonsyn" in (r_["mac_vs_aeth"], r_["mac_vs_anguivi"])]
P("non-syn positions (macrocarpon codon no.):", ns)
P("KS vs uniform over", L, "codons: D=%.3f p=%.3g" % kstest([x / L for x in ns], "uniform"))
exl = [(i, (b - a + 1) / 3) for i, a, b, *_ in EX["macrocarpon"][0]]
obs = [sum(1 for r_ in rows if "nonsyn" in (r_["mac_vs_aeth"], r_["mac_vs_anguivi"]) and r_["mac_exon"] == i) for i, _ in exl]
tot = sum(w for _, w in exl); exp = [len(ns) * w / tot for _, w in exl]
P("per exon observed", obs, "expected", [round(e, 1) for e in exp], "chi-square p=%.3g" % chisquare(obs, exp).pvalue)
def maxwin(xs, w=50): return max(sum(1 for x in xs if s <= x < s + w) for s in range(1, L - w + 2))
mw = maxwin(ns); random.seed(1)
perm = [maxwin(sorted(random.sample(range(1, L + 1), len(ns)))) for _ in range(10000)]
P(f"max non-syn differences in any 50-codon window: {mw}; uniform permutation p = {(sum(x >= mw for x in perm) + 1) / 10001:.4f}")
(O / "summary.txt").write_text("\n".join(lines) + "\n"); print("\n".join(lines))
