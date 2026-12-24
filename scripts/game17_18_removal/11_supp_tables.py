#!/usr/bin/env python3
"""Supplemental datasets (docs/manuscript/PLOS_supporting_datasets) for the 9-locus pathway set, edited in place from
the pre-removal commit (headers kept; scripts/84 is NOT rerun because several S files were edited after it last ran).
  rebuilt bodies : S6 (per-family codon tests), S7 (per-subtree), S16 (class-combined), S17 (partition null by class)
  rows removed   : S3, S5, S9, S10, S18, S19, S20, S21 (pathway per-locus tables; GAME17 / GAME18 rows)
  header note    : S11, S12, S22 (anchoring audits; their GAME17/GAME18 rows are the record of the mismatch, kept)
  new            : S28 = Table_P1_mislabeled_best_hits.tsv
The results/supplementary/paper1 sources of S3, S5, S6, S7 and the results/tables sources of S9, S10, S18-S20 get the
same row removal / body, so that scripts/84 would not regress them."""
import csv, io, re, subprocess
ROOT = subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip()
BASE = "cb3a0c0"; DS = "docs/manuscript/PLOS_supporting_datasets"; SUP = "results/supplementary/paper1"
DROP_IDS = ("GAME17", "GAME18", "Solaet3_07g008740", "Solaet3_12g007260", "Solang8_07g008430", "Solang8_12g006750",
            "Solmac3_12g006910", "Solmac3_04g007640", "Soltor1_04g008260", "Soltor1_04g028260")
def base(rel): return subprocess.run(["git", "-C", ROOT, "show", f"{BASE}:{rel}"], capture_output=True, check=True).stdout.decode()
def write(rel, text): open(f"{ROOT}/{rel}", "w", newline="").write(text)
def split(text):
    lines = text.splitlines(keepends=True); i = 0
    while i < len(lines) and lines[i].startswith("#"): i += 1
    return lines[:i], lines[i:]
def drop_rows(text, keys=DROP_IDS):
    hdr, body = split(text)
    keep = body[:1] + [l for l in body[1:] if not any(f.strip() in keys for f in l.rstrip("\r\n").split("\t"))]
    return "".join(hdr + keep), len(body) - len(keep)
def body_of(path): return "".join(split(open(f"{ROOT}/{path}").read())[1])
log = []
# --- rows removed
for n, src in ((3, f"{SUP}/SupplementaryData_P1S3_game_tree_congruence.tsv"), (5, f"{SUP}/SupplementaryData_P1S5_organ_contrast_per_snp.tsv"),
               (9, "results/tables/Table_P1_within_species_coding.tsv"), (10, "results/tables/Table_P1_within_species_variants.tsv"),
               (18, "results/tables/Table_P1_structural_variant_map.tsv"), (19, "results/tables/Table_P1_structural_superposition_qc.tsv"),
               (20, "results/tables/Table_P1_protein_features.tsv"), (21, None)):
    t, k = drop_rows(base(f"{DS}/S{n}_Dataset.tsv"))
    if n == 10: t = t.replace("; GAME18 gene-model verified;", ";")
    t = t.replace("\n# Columns:", f"\n# GAME17 and GAME18 rows removed 2026-12-22 (no ortholog in the four genomes; S28 Dataset).\n# Columns:", 1)
    write(f"{DS}/S{n}_Dataset.tsv", t); log.append((f"S{n}", f"{k} rows removed"))
    if src:
        ts, ks = drop_rows(base(src)); write(src, ts); log.append((src, f"{ks} rows removed"))
# S5 body must equal the regenerated per-SNP table (scripts/40) -- check
s5 = split(open(f"{ROOT}/{DS}/S5_Dataset.tsv").read())[1]
assert "".join(s5).replace("\r\n", "\n") == open(f"{ROOT}/results/source_data/organ_contrast_per_snp.tsv").read().replace("\r\n", "\n"), "S5 != regenerated per-SNP table"
# --- rebuilt bodies
def rebuild(n, new_body, subs):
    hdr, _ = split(base(f"{DS}/S{n}_Dataset.tsv")); h = "".join(hdr)
    for a, b in subs: assert a in h, (n, a); h = h.replace(a, b)
    write(f"{DS}/S{n}_Dataset.tsv", h + new_body); log.append((f"S{n}", "body rebuilt"))
pf = open(f"{ROOT}/results/game_selection/_pathway/perfamily_selection_summary.tsv").read()
rebuild(6, pf, [("for the ten tested families", "for the nine tested families"),
                ("GAME4, GAME7 and GAME18 tested on three taxa", "GAME4 and GAME7 tested on three taxa"),
                ("across the ten families", "across the nine families (GAME18 removed 2026-12-22: no ortholog)")])
write(f"{SUP}/SupplementaryData_P1S6_selection_perfamily.tsv", pf); log.append((f"{SUP}/P1S6", "= S6 body"))
old7 = {r["subtree"]: r["clade"] for r in csv.DictReader(io.StringIO("".join(split(base(f"{DS}/S7_Dataset.tsv"))[1])), delimiter="\t")}
old7["GAME6_sub01"] = "GAME6 S. macrocarpon chromosome-4 paralog (Solmac3_04g017210), not the ortholog"
old7["GAME6_sub02_chr7ortholog"] = "GAME6 (single-copy ortholog; S. macrocarpon chromosome-7 Solmac3_07g016120)"
rows = list(csv.DictReader(open(f"{ROOT}/results/game_selection/_pathway/subtree_selection_summary.tsv"), delimiter="\t"))
cols = ["subtree", "clade", "busted_p", "relax_p", "relax_k", "absrel_tested", "absrel_positive", "absrel_dom_minp", "absrel_dom_hits"]
b7 = "\t".join(cols) + "\n" + "".join("\t".join(old7[r["subtree"]] if c == "clade" else r[c] for c in cols) + "\n" for r in rows)
rebuild(7, b7, [("GAME7_sub01 tested on three taxa (true ortholog; no S. torvum copy).",
                 "GAME7_sub01 tested on three taxa (true ortholog; no S. torvum copy); every GAME7_sub01 value is from that 3-taxon run.\n"
                 "# 2026-12-22: GAME18_sub01 removed (no ortholog); GAME6_sub02_chr7ortholog added (BUSTED best of 5 seeds x 10 starting points);\n"
                 "#   GAME6_sub01 holds the S. macrocarpon chromosome-4 paralog.")])
write(f"{SUP}/SupplementaryData_P1S7_selection_subtree.tsv", b7); log.append((f"{SUP}/P1S7", "= S7 body"))
sel = body_of("results/tables/Table_P1_selection_by_class.tsv")
rebuild(16, sel, [("and all ten families", "and all nine families"), ("GAME_only / sterol_GT / all_10", "GAME_only / sterol_GT / all_9")])
pn = body_of("results/tables/Table_P1_partition_null_by_class.tsv")
rebuild(17, pn, [("for the GAME loci only (5 GAME units)", "for the GAME loci only (3 GAME units: chr7 cluster GAME1/2/6/11, GAME7, GAME4 chr10)"),
                 ("README Option B.", "README Option B. Draw order fixed by sorting the units (scripts/game17_18_removal/06).")])
# --- header note on the anchoring audits
for n in (11, 12, 22):
    t = base(f"{DS}/S{n}_Dataset.tsv")
    t = t.replace("\n# Columns:", "\n# Note 2026-12-22: GAME17 and GAME18 were removed from the pathway set (no ortholog; S28 Dataset); their rows are kept\n#   here as the record of the anchoring mismatch.\n# Columns:", 1)
    write(f"{DS}/S{n}_Dataset.tsv", t); log.append((f"S{n}", "header note"))
# --- new S28
mb = open(f"{ROOT}/results/tables/Table_P1_mislabeled_best_hits.tsv").read()
hdr, body = split(mb)
s28 = ("# S28 Dataset. Loci that carried the GAME17 or GAME18 label as best DIAMOND hits to the tomato proteins, with the evidence that none is an ortholog.\n"
       "# Source analysis: results/game17_18_orthology (reciprocal best hits, IQ-TREE gene tree, MCScanX synteny against ITAG4.0).\n"
       + "".join(hdr[1:]) +
       "# Columns:\n#   label — pathway label the locus carried\n#   species — genome\n#   locus — gene ID\n#   coordinates — chromosome:start-end (gene feature)\n"
       "#   used_as — where the locus entered the earlier analyses\n#   identity_to_tomato_label_pct — DIAMOND blastp identity to the tomato protein (%)\n"
       "#   reciprocal_best_hit — reverse search against ITAG4.0\n#   tree_placement — gene-tree placement (SH-aLRT/UFBoot)\n#   synteny — MCScanX evidence against ITAG4.0\n")
write(f"{DS}/S28_Dataset.tsv", s28 + "".join(body)); log.append(("S28", "new"))
for a, b in log: print(f"{a}\t{b}")
