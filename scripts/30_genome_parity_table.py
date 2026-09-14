#!/usr/bin/env python
"""Assemble a four-genome parity table for the NLR partition Methods.

The private-fraction census is only interpretable if the four annotations are of
comparable completeness and provenance -- otherwise a species could look
"private-rich" simply because its annotation caught genes the others missed. This
table pulls together, for aeth/ang/mac/tor: shared provenance (all four are the
Benoit et al. 2025 SolGenomics pangenome, one annotation pipeline), assembly
contiguity (scaffold N50, scaffold count), annotated gene/protein counts, and
BUSCO solanales_odb10 protein-mode completeness. It is the parity statement the
reviewer asked for, in one place, computed from source.
"""
from pathlib import Path
import csv, glob, re

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
TAB = ROOT / "results/tables"
BUSCO = ROOT / "results/busco"

SPP = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]

# ---------- assembly contiguity from seqkit stats ----------
seqkit = {}
fmap = {"Saethiopicum.fasta": "aethiopicum", "Sanguivi.fasta": "anguivi",
        "Smacrocarpon.fasta": "macrocarpon", "Storvum.fasta": "torvum"}
with open(ROOT / "results/source_data/seqkit_genome_stats.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        base = Path(row["file"]).name
        if base in fmap:
            seqkit[fmap[base]] = row

# ---------- gene/protein counts + provenance from Table1 ----------
t1 = {}
with open(ROOT / "results/tables/Table1_genome_annotation_summary.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        if row["Genome"] in SPP:
            t1[row["Genome"]] = row

# ---------- BUSCO completeness (protein mode, solanales_odb10) ----------
def parse_busco(sp):
    hits = glob.glob(str(BUSCO / f"busco_{sp}" / "short_summary*.txt"))
    if not hits:
        return None
    txt = Path(sorted(hits)[-1]).read_text()
    m = re.search(r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)", txt)
    if not m:
        return None
    C, S, D, F, M, n = m.groups()
    return dict(complete=C, single=S, dup=D, frag=F, missing=M, n=n)

busco = {sp: parse_busco(sp) for sp in SPP}

# ---------- write ----------
TAB.mkdir(exist_ok=True)
hdr = ["species", "role", "source", "assembly_size_Mb", "scaffolds",
       "scaffold_N50_Mb", "genes", "proteins_OrthoFinder",
       "BUSCO_complete_pct", "BUSCO_single_pct", "BUSCO_dup_pct",
       "BUSCO_frag_pct", "BUSCO_missing_pct", "BUSCO_n"]
rows = []
for sp in SPP:
    sk = seqkit.get(sp, {})
    t = t1.get(sp, {})
    b = busco.get(sp) or {}
    n50_mb = f"{int(sk['N50'])/1e6:.1f}" if sk.get("N50") else t.get("Scaffold_N50_Mb", "")
    rows.append([
        sp, t.get("Role", ""), t.get("Source", ""),
        t.get("Assembly_size_Mb", ""), sk.get("num_seqs", t.get("Scaffolds", "")),
        n50_mb, t.get("Genes", ""), t.get("Proteins_OrthoFinder", ""),
        b.get("complete", "PENDING"), b.get("single", ""), b.get("dup", ""),
        b.get("frag", ""), b.get("missing", ""), b.get("n", ""),
    ])
dest = TAB / "Table10_genome_parity.tsv"
with open(dest, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(hdr); w.writerows(rows)

print(f"{'species':12} {'sizeMb':>7} {'scaff':>6} {'N50Mb':>6} {'genes':>6} "
      f"{'prot':>6} {'BUSCO_C':>8} {'D':>5} {'M':>5}")
for r in rows:
    print(f"{r[0]:12} {r[3]:>7} {r[4]:>6} {r[5]:>6} {r[6]:>6} {r[7]:>6} "
          f"{r[8]:>8} {r[10]:>5} {r[12]:>5}")
print(f"wrote {dest}")
