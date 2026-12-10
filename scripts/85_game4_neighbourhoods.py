#!/usr/bin/env python3
"""Phase 0 item 0.3 — GAME4 neighbourhoods.

List the 20 genes flanking each GAME4 copy in S. aethiopicum (Solaet3 v1.5):
  chr10  Solaet3_10g021600  (true ortholog, collinear with tomato chr12)
  chr8   Solaet3_08g005700  (intact but unexpressed paralog)
with the tomato (sollyc4.0_ID) and S. melongena (solmel4.1_ID) tags the GFF
carries, so we can see whether a GAME12-region gene sits next to either copy.
GAME4 tomato ortholog = Solyc12g006460; the GAME4-GAME12 cluster in tomato/eggplant
chr12 means a GAME12 copy would tag to the adjacent Solyc12g0064xx region.
"""
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
GFF = ROOT / "data/genomes/aethiopicum/Saethiopicum_genes.gff3"
OUT = ROOT / "results/tables/Table_P0_game4_neighbourhoods.tsv"
FOCAL = {"chr10": "Solaet3_10g021600", "chr8": "Solaet3_08g005700"}
WIN = 20

def attr(s, key):
    m = re.search(rf"{key}=([^;]+)", s)
    return m.group(1) if m else ""

# collect gene records per chromosome, in order
genes = {}  # chrom -> list of (start, id, end, strand, sollyc, solmel, note)
for line in GFF.open():
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "gene":
        continue
    chrom = f[0]
    a = f[8]
    gid = attr(a, "Name") or attr(a, "ID").replace("gene:", "")
    genes.setdefault(chrom, []).append(
        (int(f[3]), gid, int(f[4]), f[6],
         attr(a, "sollyc4.0_ID"), attr(a, "solmel4.1_ID"), attr(a, "Note")))

rows = []
for chrom, focal in FOCAL.items():
    recs = sorted(genes.get(chrom, []))
    ids = [r[1] for r in recs]
    if focal not in ids:
        rows.append(("NOTE", chrom, focal, "", "", "", "FOCAL GENE NOT FOUND", ""))
        continue
    i = ids.index(focal)
    lo, hi = max(0, i - WIN), min(len(recs), i + WIN + 1)
    for j in range(lo, hi):
        start, gid, end, strand, sollyc, solmel, note = recs[j]
        offset = j - i
        tag = "<<< GAME4" if offset == 0 else ""
        # flag any neighbour whose tomato tag is in the chr12 GAME4/GAME12 cluster region
        if offset != 0 and re.match(r"Solyc12g0064", sollyc):
            tag = "chr12 cluster region (GAME4/GAME12?)"
        rows.append((f"{chrom}:{focal}", f"{offset:+d}", gid, sollyc, solmel,
                     strand, note[:60], tag))

OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open("w") as fh:
    fh.write("# Table_P0_game4_neighbourhoods — Phase 0 item 0.3\n")
    fh.write("# Contents: +/-20 genes flanking each GAME4 copy in S. aethiopicum Solaet3 v1.5.\n")
    fh.write("# Source: data/genomes/aethiopicum/Saethiopicum_genes.gff3 (gene features; sollyc4.0_ID / solmel4.1_ID attrs).\n")
    fh.write("# Columns:\n")
    fh.write("#   focus_copy — which GAME4 copy's neighbourhood (chrom:Solaet3_id)\n")
    fh.write("#   offset — gene rank relative to the GAME4 copy (0 = GAME4 itself)\n")
    fh.write("#   solaet3_id — S. aethiopicum gene ID\n")
    fh.write("#   sollyc4.0_ID — tomato ITAG4.0 ortholog tag from the annotation ('' if none)\n")
    fh.write("#   solmel4.1_ID — S. melongena SMEL4.1 ortholog tag from the annotation ('' if none)\n")
    fh.write("#   strand — gene strand\n")
    fh.write("#   note — AHRD functional annotation (truncated)\n")
    fh.write("#   flag — GAME4 itself, or neighbour in the tomato chr12 GAME4/GAME12 cluster region\n")
    fh.write("focus_copy\toffset\tsolaet3_id\tsollyc4.0_ID\tsolmel4.1_ID\tstrand\tnote\tflag\n")
    for r in rows:
        fh.write("\t".join(str(x) for x in r) + "\n")

# console summary
print(f"wrote {OUT.relative_to(ROOT)}  ({len(rows)} rows)")
for chrom, focal in FOCAL.items():
    nb = [r for r in rows if r[0] == f"{chrom}:{focal}"]
    flagged = [r for r in nb if r[7] and "GAME4 itself" not in r[7] and r[1] != "+0"]
    print(f"\n{chrom} {focal}: {len(nb)} neighbourhood genes")
    # show tomato chr12-cluster neighbours (GAME12 candidates) + nearest 6 tomato tags
    for r in nb:
        if r[7] and r[1] != "+0":
            print(f"   {r[1]:>4} {r[2]}  tomato={r[3]}  melongena={r[4]}  <= {r[7]}")
    tags = [f"{r[1]}:{r[3]}" for r in nb if abs(int(r[1])) <= 4 and r[3]]
    print("   nearest tomato tags (offset:Solyc):", ", ".join(tags))
