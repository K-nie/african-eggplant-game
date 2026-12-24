#!/usr/bin/env python3
"""Step 3: per audited locus, the three tests that GAME17/GAME18 failed (results/game17_18_orthology).
  RBH      : the locus is the anchor's best forward hit in its genome AND the anchor is the locus's best reverse hit
             in ITAG4.0 (best HSP per pair, bitscore).
  tree     : in the IQ-TREE gene tree rooted on the outgroup, the smallest clade holding the locus and the tomato
             anchor contains no other tomato gene (support of that clade = SH-aLRT/UFBoot); otherwise the tomato genes
             of the smallest clade holding the locus and any tomato gene are reported.
  synteny  : the anchor is among the locus's collinear tomato partners in the existing MCScanX runs vs ITAG4.0
             (aethiopicum: tbtools aeth_tomato.collinearity; others: chain-C runs), with the block id.
  positional synteny (for tandem arrays, where MCScanX keeps one array member): the locus lies within 3 genes of an
             eggplant gene collinear with the anchor, or its collinear partner lies within 3 genes of the anchor.
  sister   : the locus's sister group in the tree (in-paralog if the sister is the same species' syntenic copy).
Writes results/pathway_ortholog_audit/audit_table.tsv."""
import csv, collections, re
from Bio import Phylo
R = "results/pathway_ortholog_audit"; SP = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
COLL = {"aethiopicum": "docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity",
        **{g: f"results/phase1b_pangenome/_label_audit_inputs/mcx_{g}/{g}.collinearity" for g in SP[1:]}}
part = collections.defaultdict(set)
for sp, f in COLL.items():
    blk = None
    for l in open(f):
        m = re.match(r"## Alignment (\d+):", l)
        if m: blk = m.group(1); continue
        m = re.match(r"\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)", l)
        if m:
            a, b = m.group(1), m.group(2)
            if b.startswith("Solyc") and not a.startswith("Solyc"): part[a].add((b, blk))
            if a.startswith("Solyc") and not b.startswith("Solyc"): part[b].add((a, blk))
GFF = {"aethiopicum": "data/genomes/aethiopicum/Saethiopicum_genes.gff3", "anguivi": "data/genomes/anguivi/Sanguivi_genes.gff3",
       "macrocarpon": "data/genomes/macrocarpon/Smacrocarpon_genes.gff3", "torvum": "data/genomes/torvum/Storvum_genes.gff3",
       "tomato": "data/genomes/tomato_ITAG4.0/ITAG4.0_gene_models.gff"}
order = {}
for sp, f in GFF.items():
    gs = collections.defaultdict(list)
    for l in open(f):
        x = l.split("\t")
        if len(x) > 8 and x[2] == "gene":
            gid = re.sub(r"\.\d+(\.\d+)?$", "", x[8].split("ID=")[1].split(";")[0].replace("gene:", "")); gs[x[0]].append((int(x[3]), gid))
    for c, L in gs.items():
        for i, (_, g) in enumerate(sorted(L)): order[g] = (c, i)
def adjacent(a, b, k=3): return a in order and b in order and order[a][0] == order[b][0] and abs(order[a][1] - order[b][1]) <= k
def hits(tsv):
    h = collections.defaultdict(list); seen = set()
    for r in csv.reader(open(tsv), delimiter="\t"):
        if (r[0], r[1]) in seen: continue
        seen.add((r[0], r[1])); h[r[0]].append((r[1], float(r[2]), float(r[11])))
    return h
cfg = [l.rstrip("\n").split("\t") for l in open("scripts/pathway_ortholog_audit/audit_config.tsv") if not l.startswith("#") and l.strip()]
out = []
for fam in dict.fromkeys(c[0] for c in cfg):
    rows = [c for c in cfg if c[0] == fam]; anc = rows[0][1]; d = f"{R}/{fam}"
    rev = hits(f"{d}/rev_vs_itag4.tsv")
    fwd = {sp: hits(f"{d}/fwd_{sp}.tsv").get(anc, []) for sp in SP}
    t = Phylo.read(f"{d}/tree.treefile", "newick")
    og = open(f"{d}/outgroup.txt").read().strip()
    t.root_with_outgroup(next(c for c in t.get_terminals() if c.name == f"tomato|{og}"))
    tip = {c.name.split("|", 1)[1]: c for c in t.get_terminals()}
    def tomato_in(cl): return sorted(x.name.split("|", 1)[1] for x in cl.get_terminals() if x.name.startswith("tomato|"))
    apath = t.get_path(tip[anc]); anc_clade = tip[anc]
    for c in reversed(apath[:-1]):
        if tomato_in(c) != [anc]: break
        anc_clade = c
    def sup(cl): return cl.name if cl.name else (f"{cl.confidence:g}" if cl.confidence is not None else "-")
    for _, _, extra, sp, loc, role in rows:
        f = fwd[sp]; best = f[0][0] if f else "none"
        rb = rev.get(loc, []); rbest = rb[0][0] if rb else "none"
        idt = next((p for s, p, _ in f if s == loc), None)
        rbh = "yes" if (best == loc and rbest == anc) else "no"
        rbh_txt = f"{rbh} (fwd best {best}; rev best {rbest} {rb[0][2]:.0f} bits" + (f", anchor {next(b for s, _, b in rb if s == anc):.0f}" if any(s == anc for s, _, _ in rb) and rbest != anc else "") + ")" if rb else f"{rbh} (no reverse hit)"
        ca = t.common_ancestor(tip[loc], tip[anc]); tin = tomato_in(ca)
        if tin == [anc]:
            tree_ok = "yes"; tree_txt = f"yes: groups with {anc} only ({sup(ca)})"
        else:
            tree_ok = "no"; cl = tip[loc]
            path = t.get_path(tip[loc])
            near = next((c for c in reversed(path[:-1]) if tomato_in(c)), t.root)
            tree_txt = f"no: nearest tomato {','.join(tomato_in(near)[:4])}{'...' if len(tomato_in(near)) > 4 else ''} ({sup(near)}); clade with {anc} also holds {len(tin) - 1} other tomato genes"
        ps = sorted(part.get(loc, ()))
        syn_ok = "yes" if any(p == anc for p, _ in ps) else "no"
        syn_txt = (f"yes: block {next(b for p, b in ps if p == anc)}" if syn_ok == "yes" else
                   f"no: partners {','.join(sorted({p for p, _ in ps})) or 'none'}")
        syn_orth = sorted(g for g, s in part.items() if any(p == anc for p, _ in s) and g.startswith({'aethiopicum': 'Solaet3', 'anguivi': 'Solang8', 'macrocarpon': 'Solmac3', 'torvum': 'Soltor1'}[sp]))
        # positional: seed = eggplant genes (this genome) collinear with the anchor or a tomato gene within 3 genes of it;
        # extended along a tandem array: genes of the anchor's tomato-free clade within 3 genes of a member already in
        # the set (walked to convergence). The locus passes if it is in the set or within 3 genes of a member.
        pre = {'aethiopicum': 'Solaet3', 'anguivi': 'Solang8', 'macrocarpon': 'Solmac3', 'torvum': 'Soltor1'}[sp]
        nb = {g for g in order if g.startswith("Solyc") and adjacent(g, anc)}
        S = {g for g, pp in part.items() if g.startswith(pre) and any(p in nb for p, _ in pp)}
        clade_genes = {x.name.split("|", 1)[1] for x in anc_clade.get_terminals() if x.name.split("|", 1)[1].startswith(pre)}
        grow = True
        while grow:
            new = {g for g in clade_genes if g not in S and any(adjacent(g, m) for m in S)}; S |= new; grow = bool(new)
        pos_ok = "yes" if (loc in S or any(adjacent(loc, m) for m in S)) else "no"
        pos_set = ",".join(sorted(S)) or "none"
        par = t.get_path(tip[loc]); parent = par[-2] if len(par) > 1 else t.root
        sis = [x.name for x in parent.get_terminals() if x is not tip[loc]]
        sis_txt = ",".join(sorted(sis)[:5]) + ("..." if len(sis) > 5 else "") + f" ({sup(parent)})"
        n = sum(x == "yes" for x in (rbh, tree_ok, syn_ok))
        rev_ok = "yes" if rbest == anc else "no"
        if rev_ok == tree_ok == pos_ok == "yes":
            verdict = "co-ortholog (tandem-array copy)" if role == "array copy" else "ortholog"
        elif tree_ok == "yes" and pos_ok == "no":
            verdict = "anchor-lineage copy, not at the syntenic position (not the positional ortholog)"
        elif tree_ok == "no":
            verdict = "not an ortholog (tree places it with another tomato gene)"
        else:
            verdict = "unresolved"
        out.append(dict(family=fam, tomato_anchor=anc, species=sp, locus=loc, role=role, identity_pct=f"{idt:.1f}" if idt else "NA",
                        reciprocal_best_hit=rbh_txt, tree_placement=tree_txt, synteny=syn_txt,
                        syntenic_partner_of_anchor_in_genome=",".join(syn_orth) or "none", tests_passed=f"{n}/3",
                        reverse_best_is_anchor="yes" if rbest == anc else "no", positional_synteny=pos_ok,
                        positional_set=pos_set, tree_sister=sis_txt, verdict=verdict))
cols = list(out[0].keys())
with open(f"{R}/audit_table.tsv", "w") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(out)
for r in out: print(r["family"], r["species"], r["locus"], r["role"][:20], r["tests_passed"], "|", r["reciprocal_best_hit"][:60], "|", r["tree_placement"][:70], "|", r["synteny"][:40])
