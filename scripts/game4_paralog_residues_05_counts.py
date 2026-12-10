#!/usr/bin/env python3
"""GAME4 paralog residue comparison -- step 5: substitution counts + Fisher tests.

For a query copy vs tomato GAME4, over MAFFT alignment columns where BOTH have a residue,
count amino-acid differences partitioned into pocket (<=5 A of heme, from step 4) vs
non-pocket positions, and run Fisher's exact test for enrichment of differences in the
pocket. Done for the chr8 silent copy and, as a control, the chr10 expressed copy.

Also: how many of the chr8 copy's differences from GAME4 are SHARED with "the tomato chr8
block gene". MCScanX block 659 contains NO cytochrome P450 (see sequences step), so the
block-gene comparison is not computable; we report it against Solyc08g007050, the nearest
tomato chr8 CYP72-like P450, which lies OUTSIDE block 659 -- clearly flagged as such.

Writes: results/game4_paralogs/substitution_counts.tsv
"""
import os
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scipy.stats import fisher_exact

OUT = "results/game4_paralogs"
TOM = "SlGAME4_Solyc12g006460"
CHR8 = "Saet_chr8_Solaet3_08g005700"
CHR10 = "Saet_chr10_Solaet3_10g021600"
CHR8_BLOCK_PROXY = "Sl_chr8CYP_Solyc08g007050"  # nearest tomato chr8 P450, NOT in block 659

def read_fasta(path):
    d, n, s = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if n: d[n] = "".join(s)
            n = line[1:].split()[0]; s = []
        else: s.append(line.strip())
    if n: d[n] = "".join(s)
    return d

aln = read_fasta(f"{OUT}/game4_set.aln.faa")
pocket_cols = set(int(l.split("\t")[3]) for l in open(f"{OUT}/pocket_residues.tsv")
                  if l and l[0].isdigit())

def diff_counts(query):
    """return (pkt_diff, pkt_same, non_diff, non_same, diff_cols) over aligned pairs."""
    t, q = aln[TOM], aln[query]
    pd = ps = nd = ns = 0
    diff_cols = []
    for col, (a, b) in enumerate(zip(t, q)):
        if a == "-" or b == "-":
            continue
        inpkt = col in pocket_cols
        if a != b:
            diff_cols.append(col)
            if inpkt: pd += 1
            else: nd += 1
        else:
            if inpkt: ps += 1
            else: ns += 1
    return pd, ps, nd, ns, diff_cols

rows = []
for name, q in [("chr8_copy_vs_GAME4", CHR8), ("chr10_copy_vs_GAME4 (control)", CHR10)]:
    pd, ps, nd, ns, dcols = diff_counts(q)
    npk = pd + ps; nnp = nd + ns
    # Fisher 2x2: rows = pocket/non-pocket, cols = diff/same
    odds, p2 = fisher_exact([[pd, ps], [nd, ns]], alternative="two-sided")
    _, pg = fisher_exact([[pd, ps], [nd, ns]], alternative="greater")
    rows.append(dict(comparison=name, pocket_positions=npk, pocket_diff=pd,
                     pocket_pct=round(100*pd/npk, 1) if npk else 0,
                     nonpocket_positions=nnp, nonpocket_diff=nd,
                     nonpocket_pct=round(100*nd/nnp, 1) if nnp else 0,
                     total_positions=npk+nnp, total_diff=pd+nd,
                     fisher_OR=round(odds, 3), fisher_p_twosided=f"{p2:.3g}",
                     fisher_p_greater=f"{pg:.3g}"))

# shared differences chr8 vs GAME4 that match the chr8-CYP proxy
t, c8, proxy = aln[TOM], aln[CHR8], aln[CHR8_BLOCK_PROXY]
_, _, _, _, c8_diffcols = diff_counts(CHR8)
shared = shared_pkt = 0; proxy_cov = 0
for col in c8_diffcols:
    if proxy[col] != "-":
        proxy_cov += 1
        if proxy[col] == c8[col] and proxy[col] != t[col]:
            shared += 1
            if col in pocket_cols: shared_pkt += 1

with open(f"{OUT}/substitution_counts.tsv", "w") as f:
    f.write("# Differences vs tomato GAME4 over MAFFT columns where both have a residue. "
            "Pocket = <=5A of heme (step 4, 33 residues).\n")
    cols = ["comparison","pocket_positions","pocket_diff","pocket_pct",
            "nonpocket_positions","nonpocket_diff","nonpocket_pct",
            "total_positions","total_diff","fisher_OR","fisher_p_twosided","fisher_p_greater"]
    f.write("\t".join(cols) + "\n")
    for r in rows:
        f.write("\t".join(str(r[c]) for c in cols) + "\n")
    f.write("#\n# chr8 copy differences-from-GAME4 shared with tomato chr8 P450:\n")
    f.write("# NOTE: MCScanX block 659 (tomato-chr8 collinear block) has NO P450; "
            "proxy used = Solyc08g007050 (nearest tomato chr8 CYP72-like, OUTSIDE block 659).\n")
    f.write(f"# chr8_total_diffs_from_GAME4\t{len(c8_diffcols)}\n")
    f.write(f"# proxy_covered_of_those\t{proxy_cov}\n")
    f.write(f"# shared_with_proxy (chr8==proxy!=GAME4)\t{shared}\n")
    f.write(f"# shared_and_in_pocket\t{shared_pkt}\n")
    f.write("# tomato_chr8_BLOCK659_P450_count\t0\t(block-gene comparison not computable)\n")

print(open(f"{OUT}/substitution_counts.tsv").read())
