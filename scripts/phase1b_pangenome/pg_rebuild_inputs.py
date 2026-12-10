#!/usr/bin/env python3
"""Rebuild the label-audit inputs that lived in a deleted session scratchpad (2026-12-07).

Writes to results/phase1b_pangenome/_rebuild_inputs/:
  <sp>.longest.faa      longest protein isoform per gene, header = gene id (chr1-12 genes only)
  tomato.longest.faa    ITAG4.0 proteins, header = gene id (Solyc..), chr01-12 only
  <code>_sl.gff         MCScanX gff for genome+tomato (<code>NN / slNN, gene id, start, end)
  <sp>.all.faa          symlink-equivalent copy of the full proteome (all isoforms, original headers),
                        the query used for the A5b genome-vs-tomato DIAMOND search
Codes follow the downstream parsers: ae (aethiopicum), ag (anguivi), mc (macrocarpon), tv (torvum).
The aeth gff is rebuilt the same way and compared to the committed
docs/manuscript/tbtools_inputs/synteny/aeth_tomato.gff to validate the recipe.
"""
import re, pathlib, collections
ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "results/phase1b_pangenome/_rebuild_inputs"; OUT.mkdir(parents=True, exist_ok=True)
SP = {"aethiopicum": ("Saethiopicum", "ae"), "anguivi": ("Sanguivi", "ag"),
      "macrocarpon": ("Smacrocarpon", "mc"), "torvum": ("Storvum", "tv")}

def read_fa(p):
    name, seq = None, []
    for ln in open(p):
        if ln.startswith(">"):
            if name: yield name, "".join(seq)
            name = ln[1:].rstrip("\n"); seq = []
        else:
            seq.append(ln.strip())
    if name: yield name, "".join(seq)

# tomato: chr01-12 genes
tom_gene = {}
for ln in open(ROOT / "data/genomes/tomato_ITAG4.0/ITAG4.0_gene_models.gff"):
    f = ln.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "gene": continue
    m = re.match(r"SL4\.0ch(\d+)$", f[0]); g = re.search(r"ID=gene:([^;]+)", f[8])
    if not m or not g or m.group(1) == "00": continue
    gid = re.sub(r"(\.\d+)+$", "", g.group(1))
    tom_gene[gid] = (f"sl{int(m.group(1)):02d}", int(f[3]), int(f[4]))
tprot = {}
for h, s in read_fa(ROOT / "data/genomes/tomato_ITAG4.0/ITAG4.0_proteins.fasta"):
    gid = re.sub(r"(\.\d+)+$", "", h.split()[0]); s = s.rstrip("*")
    if gid in tom_gene and len(s) > len(tprot.get(gid, "")): tprot[gid] = s
with open(OUT / "tomato.longest.faa", "w") as o:
    for g, s in tprot.items(): o.write(f">{g}\n{s}\n")
print(f"tomato: {len(tom_gene)} chr01-12 genes, {len(tprot)} proteins")

for sp, (pre, code) in SP.items():
    gff = ROOT / f"data/genomes/{sp}/{pre}_genes.gff3"; faa = ROOT / f"data/genomes/{sp}/{pre}_proteins.fasta"
    genes = {}
    for ln in open(gff):
        f = ln.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "gene": continue
        m = re.match(r"chr(\d+)$", f[0]); g = re.search(r"ID=gene:([^;]+)", f[8])
        if not m or not g: continue
        genes[g.group(1)] = (f"{code}{int(m.group(1)):02d}", int(f[3]), int(f[4]))
    prot = {}
    with open(OUT / f"{sp}.all.faa", "w") as allo:
        for h, s in read_fa(faa):
            allo.write(f">{h}\n{s}\n")
            m = re.search(r"gene=gene:(\S+)", h)
            if not m or m.group(1) not in genes: continue
            s2 = s.rstrip("*")
            if len(s2) > len(prot.get(m.group(1), "")): prot[m.group(1)] = s2
    with open(OUT / f"{sp}.longest.faa", "w") as o:
        for g, s in prot.items(): o.write(f">{g}\n{s}\n")
    with open(OUT / f"{code}_sl.gff", "w") as o:
        for g, (c, a, b) in sorted(genes.items(), key=lambda kv: (kv[1][0], kv[1][1])):
            o.write(f"{c}\t{g}\t{a}\t{b}\n")
        for g, (c, a, b) in sorted(tom_gene.items(), key=lambda kv: (kv[1][0], kv[1][1])):
            o.write(f"{c}\t{g}\t{a}\t{b}\n")
    print(f"{sp}: {len(genes)} chr1-12 genes, {len(prot)} longest proteins -> {code}_sl.gff")

# validate the recipe against the committed aeth+tomato MCScanX gff
committed = set(tuple(l.split("\t")) for l in (ROOT / "docs/manuscript/tbtools_inputs/synteny/aeth_tomato.gff").read_text().splitlines())
rebuilt = set(tuple(l.split("\t")) for l in (OUT / "ae_sl.gff").read_text().splitlines())
print(f"aeth gff validation: committed {len(committed)} rows, rebuilt {len(rebuilt)}, "
      f"identical rows {len(committed & rebuilt)}, only-committed {len(committed - rebuilt)}, only-rebuilt {len(rebuilt - committed)}")
