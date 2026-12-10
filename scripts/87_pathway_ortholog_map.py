#!/usr/bin/env python3
"""Phase 1 — synteny-anchored ortholog + cluster map across the four study genomes.

For each VERIFIED tomato (ITAG4.0) pathway-gene ID, reverse-map to each study genome via
the GFF `sollyc4.0_ID` tags (never a DIAMOND best hit), report copy number + coordinates,
and flag GAME4-GAME12 cluster adjacency (same chromosome, within ADJ genes) per genome.

Only genes whose tomato ID is VERIFIED + present in local ITAG4.0 are included; the rest
are added once resolved (do not substitute a best hit — the GAME4 cautionary case).
"""
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/tables/Table_PG1_pathway_ortholog_map.tsv"
GENOMES = {
    "aethiopicum":  ROOT / "data/genomes/aethiopicum/Saethiopicum_genes.gff3",
    "anguivi":      ROOT / "data/genomes/anguivi/Sanguivi_genes.gff3",
    "macrocarpon":  ROOT / "data/genomes/macrocarpon/Smacrocarpon_genes.gff3",
    "torvum":       ROOT / "data/genomes/torvum/Storvum_genes.gff3",
}
# Resolved set: gene -> (list of verified tomato ITAG4.0 IDs, class). Extend as IDs resolve.
# Paralog-pair genes (GAME7, GAME17) carry two tomato IDs; GAME11 has no single tomato tag (NA).
GENES = {
    "GAME1":     (["Solyc07g043490"], "core"),
    "GAME2":     (["Solyc07g043410"], "core"),
    "GAME4":     (["Solyc12g006460"], "core"),
    "GAME6":     (["Solyc07g043460"], "core"),
    "GAME7":     (["Solyc07g062510"], "core"),  # 062510 = GAME7 (syntenic block 597, TPM 165);
    # Solyc07g062520 is a distinct, non-expressed adjacent CYP72 paralog (see misanchoring note), not GAME7.
    "GAME17":    (["Solyc07g043450", "Solyc07g043480"], "decorating_GT"),
    "GAME18":    (["Solyc02g065670"], "decorating_GT"),
    "SGT1":      (["Solyc06g007980"], "sterol_GT"),
    "SGT2":      (["Solyc09g061860"], "sterol_GT"),
    "SGT3":      (["Solyc04g071540"], "sterol_GT"),
    "GAME12":    (["Solyc12g006450"], "core"),
    "GAME9_ERF": (["Solyc01g090340"], "regulator"),
    "GAME15":    (["Solyc07g043390"], "scaffold"),
    # GAME11 (no tomato tag); E8, GAME31, GAME8 (DIAMOND-locate + gene-tree, in 2-ODD/CYP arrays);
    # GAME25 (tomato ID UNRESOLVED — Solyc01g073640 refuted) — all added once anchored.
}
CLASS = {g: v[1] for g, v in GENES.items()}
GENE_IDS = {g: v[0] for g, v in GENES.items()}
ADJ = 5  # "clustered" if two genes are within this many gene ranks on one chromosome

def load_genes(gff):
    recs = {}  # chrom -> ordered list of (start, gid, end, sollyc_base)
    for line in open(gff):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "gene":
            continue
        name = re.search(r"Name=([^;]+)", f[8])
        tag = re.search(r"sollyc4\.0_ID=([^;]+)", f[8])
        recs.setdefault(f[0], []).append(
            (int(f[3]), name.group(1) if name else "?", int(f[4]),
             tag.group(1).split(".")[0] if tag else ""))
    for c in recs:
        recs[c].sort()
    return recs

rows = []
cluster_rows = []
for sp, gff in GENOMES.items():
    recs = load_genes(gff)
    # position index per gene id, per chrom
    hits = {g: [] for g in GENES}
    for chrom, lst in recs.items():
        for rank, (start, gid, end, base) in enumerate(lst):
            for g, tids in GENE_IDS.items():
                if base in tids:
                    hits[g].append((chrom, rank, gid, start, end))
    for g, hs in hits.items():
        tid = "/".join(GENE_IDS[g])
        for (chrom, rank, gid, start, end) in hs:
            rows.append((sp, g, CLASS[g], tid, str(len(hs)), gid, chrom, f"{start}-{end}"))
        if not hs:
            rows.append((sp, g, CLASS[g], tid, "0", "ABSENT (no tag)", "-", "-"))
    # GAME4-GAME12 adjacency per genome
    for (c4, r4, id4, *_1) in hits["GAME4"]:
        near = [ (c12,r12,id12) for (c12,r12,id12,*_2) in hits["GAME12"]
                 if c12 == c4 and abs(r12 - r4) <= ADJ ]
        if near:
            c12, r12, id12 = near[0]
            cluster_rows.append((sp, c4, id4, id12, str(abs(r12-r4)), "CLUSTERED"))
        else:
            cluster_rows.append((sp, c4, id4, "-", "-", "GAME4 alone (no GAME12 within window)"))

OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open("w") as fh:
    fh.write("# Table_PG1_pathway_ortholog_map — PLOS Genetics upgrade, Phase 1\n")
    fh.write("# Contents: synteny-anchored (sollyc4.0_ID tag) orthologs of the VERIFIED pathway genes\n")
    fh.write("#   across the four study genomes, with copy number and GAME4-GAME12 cluster adjacency.\n")
    fh.write("# Source: */genes.gff3 gene features (sollyc4.0_ID tags); scripts/87. Tomato IDs cross-checked\n")
    fh.write("#   vs local ITAG4.0 proteome. Genes with unverified tomato IDs are added as they resolve.\n")
    fh.write("# Columns: genome, gene, class, tomato_id, copy_number, ortholog_id, chrom, coords\n")
    fh.write("genome\tgene\tclass\ttomato_id\tcopy_number\tortholog_id\tchrom\tcoords\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")
    fh.write("#\n# --- GAME4-GAME12 cluster adjacency (within %d gene ranks) ---\n" % ADJ)
    fh.write("# genome\tchrom\tGAME4_id\tGAME12_id\trank_gap\tcall\n")
    for r in cluster_rows:
        fh.write("#CLUSTER\t" + "\t".join(r) + "\n")

print(f"wrote {OUT.relative_to(ROOT)}")
print("\n=== copy number (aeth/ang/mac/tor) by gene ===")
genes_order = list(GENES)
for g in genes_order:
    cn = []
    for sp in GENOMES:
        c = sum(1 for r in rows if r[0]==sp and r[1]==g and r[5]!="ABSENT (no tag)")
        cn.append(str(c))
    print(f"  {g:<10} {CLASS[g]:<14} tomato={'/'.join(GENE_IDS[g])}   copies(aeth/ang/mac/tor)={'/'.join(cn)}")
print("\n=== GAME4-GAME12 cluster adjacency ===")
for r in cluster_rows:
    print(f"  {r[0]:<12} {r[1]} GAME4={r[2]} GAME12={r[3]} gap={r[4]} -> {r[5]}")
