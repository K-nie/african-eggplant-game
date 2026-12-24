#!/usr/bin/env python3
"""Inventory and copy-number tables: GAME17 and GAME18 recorded as 'no ortholog' in all four species with the nearest
homolog named (evidence: results/game17_18_orthology/1e_verdict.tsv), tomato IDs corrected to the ITAG4.0 genes of the
query proteins (GAME17 Solyc07g043480, GAME18 Solyc07g043500). The loci that carried the GAME17/GAME18 labels go to a
separate table, results/tables/Table_P1_mislabeled_best_hits.tsv. Inputs are read from the pre-removal commit."""
import csv, io, subprocess
ROOT = subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
BASE = "cb3a0c0"
def base(rel): return subprocess.run(["git", "-C", ROOT, "show", f"{BASE}:{rel}"], capture_output=True, check=True).stdout.decode()
def eol(rel): return "\r\n" if "\r\n" in base(rel) else "\n"   # keep the committed line terminator
V = {(r["gene"], r["species"]): r for r in csv.DictReader(open(f"{ROOT}/results/game17_18_orthology/1e_verdict.tsv"), delimiter="\t")}
SP = ["aethiopicum", "anguivi", "macrocarpon", "torvum"]
TOM = {"GAME17": "Solyc07g043480", "GAME18": "Solyc07g043500"}
def nearest(g):
    return "; ".join(f"{s} {V[(g, s)]['ortholog_or_nearest_homolog'].split(' (')[0]} ({V[(g, s)]['identity_to_tomato_query_pct']}%)" for s in SP)
NOTE = {g: f"no ortholog in the four genomes (results/game17_18_orthology); nearest homologs: {nearest(g)}; "
           f"former loci listed in Table_P1_mislabeled_best_hits" for g in TOM}
# Table 3 (tsv)
rel = "results/tables/Table3_GAME_inventory.tsv"; rows = list(csv.reader(io.StringIO(base(rel)), delimiter="\t")); h = rows[0]
for r in rows[1:]:
    if r[0] in TOM:
        r[h.index("primary_OG")] = "none"; r[h.index("tomato_sollyc")] = TOM[r[0]]
        for s in SP: r[h.index(s)] = "0"
        while len(r) < len(h): r.append("")
        r[h.index("interpretation")] = NOTE[r[0]]
with open(f"{ROOT}/{rel}", "w", newline="") as fh: csv.writer(fh, delimiter="\t", lineterminator=eol(rel)).writerows(rows)
# Fig 11 / copy-number source data (csv)
rel = "results/source_data/Fig11_game_copynumber.csv"; rows = list(csv.reader(io.StringIO(base(rel)))); h = rows[0]
for r in rows[1:]:
    if r[0] in TOM:
        for s in SP: r[h.index(s)] = "0"
        r[h.index("interpretation")] = "no ortholog in the four genomes; nearest homologs are paralogs (Table_P1_mislabeled_best_hits)"
        r[h.index("og_count_flag")] = "no-ortholog"
with open(f"{ROOT}/{rel}", "w", newline="") as fh: csv.writer(fh, lineterminator=eol(rel)).writerows(rows)
# pathway ortholog map
rel = "results/tables/Table_PG1_pathway_ortholog_map.tsv"; out = []
for l in base(rel).splitlines():
    f = l.split("\t")
    if len(f) >= 8 and not l.startswith("#") and f[1] in TOM:
        v = V[(f[1], f[0])]
        f[3] = TOM[f[1]]; f[4] = "0"; f[5] = f"NO ORTHOLOG (nearest homolog {v['ortholog_or_nearest_homolog'].split(' (')[0]}, {v['identity_to_tomato_query_pct']}%)"; f[6] = f[7] = "-"
        l = "\t".join(f)
    out.append(l)
open(f"{ROOT}/{rel}", "w", newline="").write(eol(rel).join(out) + eol(rel))
# separate table of the mislabeled best hits
coords = {}
for sp, pre in (("aethiopicum", "Saethiopicum"), ("anguivi", "Sanguivi"), ("macrocarpon", "Smacrocarpon"), ("torvum", "Storvum")):
    for l in open(f"{ROOT}/data/genomes/{sp}/{pre}_genes.gff3"):
        f = l.split("\t")
        if len(f) > 8 and f[2] == "gene":
            gid = f[8].split("ID=")[1].split(";")[0].replace("gene:", "").split(".")[0]; coords[gid] = f"{f[0]}:{f[3]}-{f[4]}"
used = {("GAME17", "aethiopicum"): "Solaet3_07g008740", ("GAME17", "anguivi"): "Solang8_07g008430",
        ("GAME17", "macrocarpon"): "Solmac3_04g007640", ("GAME17", "torvum"): "Soltor1_04g008260",
        ("GAME18", "aethiopicum"): "Solaet3_12g007260", ("GAME18", "anguivi"): "Solang8_12g006750",
        ("GAME18", "macrocarpon"): "Solmac3_12g006910", ("GAME18", "torvum"): "Soltor1_04g028260"}
ROLE = {"GAME17": {"aethiopicum": "inventory 1 copy; population contrast locus; partition-null unit", "anguivi": "inventory 1 copy",
                   "macrocarpon": "best hit only (inventory 0; ortholog map listed Solmac3_04g007630)", "torvum": "best hit only (inventory 0)"},
        "GAME18": {"aethiopicum": "inventory 1 copy; population contrast locus; partition-null unit; codon tests (family + GAME18_sub01); Table 6",
                   "anguivi": "inventory 1 copy; codon tests; Table 6", "macrocarpon": "inventory 1 copy; codon tests; Table 6",
                   "torvum": "best hit only (inventory 0)"}}
with open(f"{ROOT}/results/tables/Table_P1_mislabeled_best_hits.tsv", "w") as fh:
    fh.write("# Loci that carried the GAME17 / GAME18 label (best DIAMOND hit to the tomato protein) and are not orthologs.\n")
    fh.write(f"# Tomato GAME17 = {TOM['GAME17']}, GAME18 = {TOM['GAME18']} (ITAG4.0, 100% to XP_004243637.1 / XP_004243636.1).\n")
    fh.write("# Evidence: results/game17_18_orthology (README, 1e_verdict.tsv). Removed from the pathway set 2026-12-22.\n")
    fh.write("label\tspecies\tlocus\tcoordinates\tused_as\tidentity_to_tomato_label_pct\treciprocal_best_hit\ttree_placement\tsynteny\n")
    for (g, s), loc in used.items():
        v = V[(g, s)]
        fh.write(f"{g}\t{s}\t{loc}\t{coords.get(loc, '-')}\t{ROLE[g][s]}\t{v['identity_to_tomato_query_pct']}\t{v['reciprocal_best_hit']}\t"
                 f"{v['tree_placement_support_SHaLRT_UFBoot']}\t{v['synteny']}\n")
print(open(f"{ROOT}/results/tables/Table_P1_mislabeled_best_hits.tsv").read()[:1500])
