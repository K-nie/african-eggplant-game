#!/usr/bin/env python3
"""Step 1d: read the existing MCScanX runs against ITAG4.0 (the chain-C inputs of the label audit; nothing is re-run).
(i) per species, the collinear pairs whose tomato gene lies in the chr7 GAME cluster Solyc07g043410-043500;
(ii) the eggplant genes that sit between the anchors at the GAME17 (043480) and GAME18 (043500) positions,
    with their best ITAG4.0 hit (longest-isoform DIAMOND, this analysis);
(iii) the tomato genes collinear with each candidate GAME17/GAME18 locus and with its 10 flanking genes."""
import re, collections, subprocess, os
OUT = "results/game17_18_orthology/1d_synteny"
COLL = {"aethiopicum": "docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity",
        **{g: f"results/phase1b_pangenome/_label_audit_inputs/mcx_{g}/{g}.collinearity" for g in ("anguivi", "macrocarpon", "torvum")}}
GFF = {"aethiopicum": "data/genomes/aethiopicum/Saethiopicum_genes.gff3", "anguivi": "data/genomes/anguivi/Sanguivi_genes.gff3",
       "macrocarpon": "data/genomes/macrocarpon/Smacrocarpon_genes.gff3", "torvum": "data/genomes/torvum/Storvum_genes.gff3"}
PFX = {"aethiopicum": "Solaet3", "anguivi": "Solang8", "macrocarpon": "Solmac3", "torvum": "Soltor1"}
CAND = {"aethiopicum": ["Solaet3_07g008740", "Solaet3_12g007260"], "anguivi": ["Solang8_07g008430", "Solang8_12g006750"],
        "macrocarpon": ["Solmac3_04g007640", "Solmac3_12g006910", "Solmac3_12g003900"], "torvum": ["Soltor1_04g008260", "Soltor1_04g028260"]}
def strip(g): return re.sub(r"\.\d+(\.\d+)?$", "", g)
def genes(gff, pat):
    out = collections.defaultdict(list)
    for l in open(gff):
        f = l.split("\t")
        if len(f) > 8 and f[2] == "gene":
            m = re.search(pat, f[8]);
            if m: out[f[0]].append((int(f[3]), int(f[4]), f[6], strip(m.group(1))))
    pos = {}
    for c, L in out.items():
        L.sort()
        for i, (s, e, st, g) in enumerate(L): pos[g] = (c, i, s, e, st)
    return out, pos
tom, tpos = genes("data/genomes/tomato_ITAG4.0/ITAG4.0_gene_models.gff", r"ID=gene:([^;]+)")
CLUSTER = [g for (_, _, _, g) in tom["SL4.0ch07"][tpos["Solyc07g043410"][1]:tpos["Solyc07g043500"][1] + 1]]
def coll(path, pfx):
    blocks = collections.defaultdict(list); hdr = {}; cur = None
    for l in open(path):
        m = re.match(r"## Alignment (\d+): (.*)", l)
        if m: cur = int(m.group(1)); hdr[cur] = m.group(2).strip(); continue
        m = re.match(r"\s*(\d+)-\s*\d+:\s+(\S+)\s+(\S+)", l)
        if m and cur is not None:
            a, b = strip(m.group(2)), strip(m.group(3))
            e = a if a.startswith(pfx) else (b if b.startswith(pfx) else None)
            t = a if a.startswith("Solyc") else (b if b.startswith("Solyc") else None)
            if e and t: blocks[cur].append((e, t))
    return blocks, hdr
def besthit(ids, sp):
    fa = f"{OUT}/_q.faa"
    subprocess.run(f"{os.environ.get('SEQKIT','seqkit')} grep -p {' -p '.join(ids)} results/game17_18_orthology/proteomes/{sp}.faa > {fa}", shell=True, check=True, stderr=subprocess.DEVNULL)
    r = subprocess.run(f"{os.environ['DIAMOND']} blastp --very-sensitive -q {fa} -d results/game17_18_orthology/proteomes/tomato --max-target-seqs 1 -e 1e-5 --outfmt 6 qseqid sseqid pident bitscore --quiet", shell=True, capture_output=True, text=True, check=True).stdout
    os.remove(fa); d = {}
    for l in r.splitlines():
        q, s, p, b = l.split("\t"); d.setdefault(q, f"{s} ({p}%, bits {b})")
    return d
o1 = open(f"{OUT}/cluster_collinear_pairs.tsv", "w"); o1.write("species\tblock\tblock_header\ttomato_gene\teggplant_gene\n")
o2 = open(f"{OUT}/cluster_positions.tsv", "w"); o2.write("species\teggplant_chr\teggplant_gene\tindex\tstart\tend\tstrand\tcollinear_tomato_partner\tbest_ITAG4_hit\n")
o3 = open(f"{OUT}/candidate_locus_synteny.tsv", "w"); o3.write("species\tcandidate\tcandidate_chr\tcandidate_collinear_tomato\tflank_blocks(10 genes each side)\tflank_tomato_region\n")
for sp in COLL:
    egenes, epos = genes(GFF[sp], r"ID=(?:gene:)?([^;]+)")
    blocks, hdr = coll(COLL[sp], PFX[sp])
    partner = collections.defaultdict(set)
    for b, pairs in blocks.items():
        for e, t in pairs:
            partner[e].add((t, b))
            if t in CLUSTER: o1.write(f"{sp}\t{b}\t{hdr[b]}\t{t}\t{e}\n")
    # eggplant interval spanned by the cluster anchors, padded by 3 genes
    anch = [e for b, pairs in blocks.items() for e, t in pairs if t in CLUSTER]
    if anch:
        chrs = collections.Counter(epos[e][0] for e in anch if e in epos); ch = chrs.most_common(1)[0][0]
        idx = [epos[e][1] for e in anch if e in epos and epos[e][0] == ch]
        lo, hi = max(0, min(idx) - 3), max(idx) + 3
        span = egenes[ch][lo:hi + 1]
        bh = besthit([g for (_, _, _, g) in span], sp)
        for i, (s, e, st, g) in enumerate(span, lo):
            p = ";".join(sorted(f"{t}[{b}]" for t, b in partner.get(g, ())))
            o2.write(f"{sp}\t{ch}\t{g}\t{i}\t{s}\t{e}\t{st}\t{p or '-'}\t{bh.get(g, 'no hit')}\n")
    else:
        o2.write(f"{sp}\tNA\tno collinear pair with Solyc07g043410-043500\t\t\t\t\t\t\n")
    for c in CAND[sp]:
        ch, i = epos[c][0], epos[c][1]
        fl = [g for (_, _, _, g) in egenes[ch][max(0, i - 10):i + 11]]
        own = ";".join(sorted(f"{t}[{b}]" for t, b in partner.get(c, ()))) or "-"
        fb = collections.Counter(b for g in fl for t, b in partner.get(g, ()))
        tg = sorted({t for g in fl for t, b in partner.get(g, ())}, key=lambda t: (tpos[t][0], tpos[t][1]) if t in tpos else ("z", 0))
        reg = f"{tg[0]}..{tg[-1]} ({len(tg)} tomato genes; chr {sorted({tpos[t][0] for t in tg if t in tpos})})" if tg else "none"
        o3.write(f"{sp}\t{c}\t{ch}\t{own}\t{dict(fb) if fb else 'none'}\t{reg}\n")
