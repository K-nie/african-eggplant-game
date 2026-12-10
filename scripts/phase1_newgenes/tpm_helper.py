#!/usr/bin/env python3
"""Pull max pangenome TPM (across all pangenome samples) and, for aethiopicum
copies, max atlas TPM (across the 10 atlas organ runs) for a list of gene IDs.
Used to pick the main expressed copy per species for the array genes."""
import csv, glob, os, sys

BASE = "."
PANGENOME = {
    "aeth": f"{BASE}/data/pangenome_expression/Saet3_TPM_counts.csv",
    "ang":  f"{BASE}/data/pangenome_expression/Sang8_TPM_counts.csv",
    "mac":  f"{BASE}/data/pangenome_expression/Smac3_TPM_counts.csv",
    "tor":  f"{BASE}/data/pangenome_expression/Stor1_TPM_counts.csv",
}
ATLAS = sorted(glob.glob(f"{BASE}/results/rnaseq_gilo/quant/*/quant.sf"))

def load_pangenome(path):
    d = {}
    with open(path) as fh:
        r = csv.reader(fh)
        next(r)  # header = sample names
        for row in r:
            if not row:
                continue
            gid = row[0]
            vals = [float(x) for x in row[1:] if x != ""]
            d[gid] = max(vals) if vals else 0.0
    return d

def load_atlas():
    # max TPM per gene across the 10 runs; strip 'mRNA:' and trailing .N isoform
    best = {}
    for q in ATLAS:
        with open(q) as fh:
            next(fh)
            for line in fh:
                name, length, efflen, tpm, nreads = line.rstrip("\n").split("\t")
                name = name[5:] if name.startswith("mRNA:") else name
                gid = name.rsplit(".", 1)[0]  # Solaet3_06g020000.1 -> Solaet3_06g020000
                tpm = float(tpm)
                if gid not in best or tpm > best[gid]:
                    best[gid] = tpm
    return best

def strip_iso(g):
    # Solaet3_06g020000.1 -> Solaet3_06g020000
    return g.rsplit(".", 1)[0] if "." in g.split("_")[-1] else g

if __name__ == "__main__":
    # args: species gene1 gene2 ...  (gene IDs with or without .isoform)
    species = sys.argv[1]
    genes = [strip_iso(g) for g in sys.argv[2:]]
    pg = load_pangenome(PANGENOME[species])
    atlas = load_atlas() if species == "aeth" else {}
    print(f"# {species}  (pangenome max TPM | atlas max TPM)")
    for g in genes:
        pgt = pg.get(g, None)
        at = atlas.get(g, None) if species == "aeth" else None
        pgs = f"{pgt:.2f}" if pgt is not None else "NA"
        ats = f"{at:.2f}" if at is not None else ("0/NA" if species == "aeth" else "-")
        print(f"{g}\tpangenome={pgs}\tatlas={ats}")
