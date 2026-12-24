#!/usr/bin/env python3
"""Ortholog audit of the kept pathway loci (and GAME9), same three tests as results/game17_18_orthology.
Step 1: DIAMOND searches and gene-tree sequence sets, one family at a time.
  forward  : tomato anchor (ITAG4.0) vs each longest-isoform eggplant-clade proteome (--very-sensitive, e 1e-5)
  reverse  : every audited locus vs ITAG4.0
  tree set : anchor (+ named extra tomato gene); top 5 ITAG4.0 hits of the anchor; top 5 reverse hits of every
             audited locus; top 10 forward hits per species; all audited loci; tomato genes collinear with any
             eggplant tip (existing MCScanX runs) kept if bitscore >= 100 to the anchor; outgroup = the weakest
             ITAG4.0 hit of the anchor with query coverage >= 60% (rank <= 200)."""
import csv, collections, os, re, subprocess
R = "results/pathway_ortholog_audit"; P = "results/game17_18_orthology/proteomes"
D = os.environ.get("DIAMOND", os.path.expanduser("diamond"))
SK = os.environ.get("SEQKIT", os.path.expanduser("seqkit"))
SP = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
PFX = {"Solaet3": "aethiopicum", "Solang8": "anguivi", "Solmac3": "macrocarpon", "Soltor1": "torvum"}
FMT = "qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore"
COLL = {"aethiopicum": "docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity",
        **{g: f"results/phase1b_pangenome/_label_audit_inputs/mcx_{g}/{g}.collinearity" for g in SP[1:]}}
cfg = [l.rstrip("\n").split("\t") for l in open("scripts/pathway_ortholog_audit/audit_config.tsv") if not l.startswith("#") and l.strip()]
fams = collections.OrderedDict()
for fam, anc, extra, sp, loc, role in cfg:
    fams.setdefault(fam, {"anchor": anc, "extra": [] if extra == "-" else [extra], "loci": []})["loci"].append((sp, loc, role))
def sh(cmd): return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout
def grab(ids, proteome, out, prefix):
    open(f"{out}.ids", "w").write("\n".join(ids) + "\n")
    sh(f"{SK} grep -f {out}.ids {proteome} | {SK} replace -p '^(\\S+).*' -r '{prefix}|$1' >> {out}"); os.remove(f"{out}.ids")
def hits(tsv):
    h = collections.defaultdict(list); seen = set()
    for r in csv.reader(open(tsv), delimiter="\t"):
        if (r[0], r[1]) in seen: continue
        seen.add((r[0], r[1])); ql, qs, qe = int(r[4]), int(r[6]), int(r[7])
        h[r[0]].append(dict(s=r[1], pid=float(r[2]), qcov=100 * (qe - qs + 1) / ql, bits=float(r[11])))
    return h
# collinear partners (eggplant gene -> tomato genes)
part = collections.defaultdict(set)
for sp, f in COLL.items():
    for l in open(f):
        m = re.match(r"\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)", l)
        if m:
            a, b = m.group(1), m.group(2)
            if b.startswith("Solyc") and not a.startswith("Solyc"): part[a].add(b)
            if a.startswith("Solyc") and not b.startswith("Solyc"): part[b].add(a)
for fam, F in fams.items():
    d = f"{R}/{fam}"; os.makedirs(d, exist_ok=True); anc = F["anchor"]
    open(f"{d}/anchor.faa", "w").write(sh(f"{SK} grep -p {anc} {' '.join('-p ' + x for x in F['extra'])} {P}/tomato.faa"))
    sh(f"{D} blastp --very-sensitive -q {d}/anchor.faa -d {P}/tomato --max-target-seqs 200 -e 1e-5 --outfmt 6 {FMT} --quiet -o {d}/anchor_vs_itag4.tsv")
    for sp in SP:
        sh(f"{D} blastp --very-sensitive -q {d}/anchor.faa -d {P}/{sp} --max-target-seqs 25 -e 1e-5 --outfmt 6 {FMT} --quiet -o {d}/fwd_{sp}.tsv")
    open(f"{d}/loci.faa", "w").close()
    for sp in SP:
        ids = [l for s, l, _ in F["loci"] if s == sp]
        if ids: open(f"{d}/loci.faa", "a").write(sh(f"{SK} grep {' '.join('-p ' + i for i in ids)} {P}/{sp}.faa"))
    sh(f"{D} blastp --very-sensitive -q {d}/loci.faa -d {P}/tomato --max-target-seqs 25 -e 1e-5 --outfmt 6 {FMT} --quiet -o {d}/rev_vs_itag4.tsv")
    ah = hits(f"{d}/anchor_vs_itag4.tsv")[anc]; rv = hits(f"{d}/rev_vs_itag4.tsv")
    tom = {anc, *F["extra"]} | {h["s"] for h in ah[:6]} | {h["s"] for q in rv for h in rv[q][:5]}
    egg = {sp: set() for sp in SP}
    for sp in SP:
        egg[sp] |= {h["s"] for h in hits(f"{d}/fwd_{sp}.tsv").get(anc, [])[:10]}
        egg[sp] |= {l for s, l, _ in F["loci"] if s == sp}
    coll = {t for sp in SP for g in egg[sp] for t in part.get(g, ())} - tom
    if coll:   # keep collinear partners homologous to the anchor
        open(f"{d}/_c.faa", "w").write(sh(f"{SK} grep {' '.join('-p ' + t for t in coll)} {P}/tomato.faa"))
        cb = hits_ = sh(f"{D} blastp --very-sensitive -q {d}/_c.faa -d {P}/tomato --max-target-seqs 200 -e 1e-5 --outfmt 6 qseqid sseqid bitscore --quiet")
        keep = {r.split("\t")[0] for r in cb.splitlines() if r.split("\t")[1] == anc and float(r.split("\t")[2]) >= 100}
        os.remove(f"{d}/_c.faa"); tom |= keep
    cand_out = [h for h in ah if h["qcov"] >= 60 and h["s"] not in tom]
    og = (cand_out[-1] if cand_out else ah[-1])["s"]
    open(f"{d}/outgroup.txt", "w").write(og + "\n")
    open(f"{d}/set.faa", "w").close()
    grab(sorted(tom | {og}), f"{P}/tomato.faa", f"{d}/set.faa", "tomato")
    for sp in SP: grab(sorted(egg[sp]), f"{P}/{sp}.faa", f"{d}/set.faa", sp)
    n = sh(f"grep -c '>' {d}/set.faa").strip()
    print(f"{fam}: anchor {anc}, {n} sequences, outgroup {og}")
