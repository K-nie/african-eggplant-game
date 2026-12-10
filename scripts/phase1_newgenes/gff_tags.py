#!/usr/bin/env python3
"""Extract sollyc4.0_ID / solmel4.1_ID synteny tags + chr/coords for a list of
gene IDs from the four study GFF3s. Used for the outgroup audit of array members."""
import re, sys

BASE = "."
GFF = {
    "aeth": f"{BASE}/data/genomes/aethiopicum/Saethiopicum_genes.gff3",
    "ang":  f"{BASE}/data/genomes/anguivi/Sanguivi_genes.gff3",
    "mac":  f"{BASE}/data/genomes/macrocarpon/Smacrocarpon_genes.gff3",
    "tor":  f"{BASE}/data/genomes/torvum/Storvum_genes.gff3",
}

def extract(species, gene_ids):
    want = set(gene_ids)
    found = {}
    with open(GFF[species]) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attr = f[8]
            m = re.search(r"ID=gene:([^;]+)", attr) or re.search(r"ID=([^;]+)", attr)
            if not m:
                continue
            gid = m.group(1).replace("gene:", "")
            base = gid.split(".")[0]
            if base in want or gid in want:
                lyc = re.search(r"sollyc4\.0_ID=([^;]+)", attr)
                mel = re.search(r"solmel4\.1_ID=([^;]+)", attr)
                found[base] = {
                    "chr": f[0], "start": f[3], "end": f[4], "strand": f[6],
                    "sollyc4.0": lyc.group(1).strip() if lyc else "NONE",
                    "solmel4.1": (mel.group(1).strip()[:60] if mel else "NONE"),
                }
    return found

if __name__ == "__main__":
    species = sys.argv[1]
    genes = [g.split(".")[0] for g in sys.argv[2:]]
    res = extract(species, genes)
    print(f"# {species}")
    for g in genes:
        if g in res:
            r = res[g]
            print(f"{g}\t{r['chr']}:{r['start']}-{r['end']}({r['strand']})\tsollyc4.0={r['sollyc4.0']}\tsolmel4.1={r['solmel4.1']}")
        else:
            print(f"{g}\tNOT_FOUND")
