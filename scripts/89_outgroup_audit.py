#!/usr/bin/env python3
"""Outgroup/ortholog audit of the 11 Paper-1 GAME/SGT families.

For each family, list the exact gene ID used for every species in the family alignment
(results/cluster_pull/game/family/<FAM>/<FAM>.aln.faa), resolve each member's tomato tag
from its genome GFF, and flag any non-S.-aethiopicum member whose tag does NOT match the
family's expected tomato ortholog (the GAME7-type misanchoring check). The S. torvum member
is the one that polarises Fitch/substitutions, so it is called out specifically.
Change nothing; report only.
"""
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
FAMDIR = ROOT / "results/cluster_pull/game/family"
OUT = ROOT / "results/tables/Table_PG1_outgroup_audit.tsv"

GFF = {
    "aethiopicum": ROOT/"data/genomes/aethiopicum/Saethiopicum_genes.gff3",
    "anguivi":     ROOT/"data/genomes/anguivi/Sanguivi_genes.gff3",
    "macrocarpon": ROOT/"data/genomes/macrocarpon/Smacrocarpon_genes.gff3",
    "torvum":      ROOT/"data/genomes/torvum/Storvum_genes.gff3",
}
# expected tomato ortholog(s) per family (from Table 3 / the REF_ sequence)
EXPECT = {
    "GAME1": {"Solyc07g043490"}, "GAME2": {"Solyc07g043410"}, "GAME4": {"Solyc12g006460"},
    "GAME6": {"Solyc07g043460"}, "GAME7": {"Solyc07g062510"}, "GAME11": set(),  # no single tag
    "GAME17": {"Solyc07g043450", "Solyc07g043480"}, "GAME18": {"Solyc02g065670"},
    "SGT1": {"Solyc06g007980"}, "SGT2": {"Solyc09g061860"}, "SGT3": {"Solyc04g071540"},
}

def tag_lookup(gff):
    d = {}
    for line in open(gff):
        if line.startswith("#"): continue
        f = line.rstrip().split("\t")
        if len(f) < 9 or f[2] != "gene": continue
        name = re.search(r"Name=([^;]+)", f[8])
        tag = re.search(r"sollyc4\.0_ID=([^;]+)", f[8])
        if name:
            bases = {b.split(".")[0] for b in tag.group(1).split(",")} if tag else set()
            d[name.group(1)] = (f[0], bases)
    return d

LUT = {sp: tag_lookup(g) for sp, g in GFF.items()}

rows = []
for fam in sorted(EXPECT):
    aln = FAMDIR / fam / f"{fam}.aln.faa"
    if not aln.exists():
        rows.append((fam, "-", "ALIGNMENT MISSING", "-", "-", "-")); continue
    exp = EXPECT[fam]
    for h in [l[1:].strip() for l in aln.read_text().splitlines() if l.startswith(">")]:
        if h.startswith("REF_"):
            continue
        sp, gid = h.split("__", 1)
        gid_base = gid.split(".")[0]
        chrom, tags = LUT.get(sp, {}).get(gid_base, ("?", set()))
        tagstr = ",".join(sorted(tags)) or "(none)"
        if not exp:
            call = "family has no single tomato tag (GAME11)"
        elif tags & exp:
            call = "OK (syntenic tag matches)"
        elif not tags:
            call = "no tag — check by synteny/tree"
        else:
            call = f"*** MISMATCH: tag {tagstr} != expected {'/'.join(sorted(exp))}"
        flag = "FLAG" if call.startswith("***") else ("outgroup" if sp == "torvum" else "")
        rows.append((fam, sp, gid_base, chrom, f"tag={tagstr}; expect={'/'.join(sorted(exp)) or 'NA'}", call + (" ["+flag+"]" if flag else "")))

OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open("w") as fh:
    fh.write("# Table_PG1_outgroup_audit — ortholog/outgroup audit of the 11 Paper-1 families\n")
    fh.write("# For each family member in <FAM>.aln.faa: species, gene ID, chromosome, its tomato tag vs\n")
    fh.write("# the family's expected tomato ortholog, and a syntenic-ortholog call. *** = misanchoring flag.\n")
    fh.write("# Source: scripts/89; family alignments + genome GFF sollyc4.0_ID tags. Change-nothing audit.\n")
    fh.write("family\tspecies\tgene_id\tchrom\ttag_vs_expected\tcall\n")
    for r in rows:
        fh.write("\t".join(str(x) for x in r) + "\n")

print(f"wrote {OUT.relative_to(ROOT)}\n")
# console: flag every mismatch + list the torvum outgroup per family
print("=== FLAGGED mismatches (potential misanchoring, GAME7-type) ===")
flagged = [r for r in rows if "MISMATCH" in r[5]]
for r in flagged:
    print(f"  {r[0]:<7} {r[1]:<12} {r[2]:<22} {r[4]}  -> {r[5]}")
if not flagged: print("  none")
print("\n=== S. torvum outgroup member per family (polarises Fitch) ===")
for fam in sorted(EXPECT):
    tors = [r for r in rows if r[0]==fam and r[1]=="torvum"]
    for r in tors:
        print(f"  {fam:<7} {r[2]:<22} {r[4]}  -> {r[5]}")
    if not tors:
        print(f"  {fam:<7} (no torvum member in alignment)")
