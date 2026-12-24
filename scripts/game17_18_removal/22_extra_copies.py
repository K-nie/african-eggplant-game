#!/usr/bin/env python3
"""Copy-number and locus corrections from the ortholog audit (results/pathway_ortholog_audit/audit_table.tsv):
  GAME6 S. macrocarpon Solmac3_04g017210 (chr4) and GAME2 S. torvum Soltor1_10g021360 (chr10) are GAME6/GAME2-lineage
  genes that are not at the syntenic position, so they are not extra copies of the pathway ortholog: copy number
  GAME6 macrocarpon 2 -> 1, GAME2 torvum 2 -> 1.
  S. torvum Soltor1_07g022970 (listed as GAME7 'normal' in the locus table) fails all three tests (reverse best hit and
  tree partner Solyc07g055350): removed from the locus table (inventory already gives S. torvum GAME7 = 0).
  Pathway ortholog map: S. torvum GAME2 -> the syntenic chr7 gene Soltor1_07g014590.
Edits the current files in place, preserving line endings; idempotent."""
import csv, io, re
from pathlib import Path
def rw(path, fn):
    p = Path(path); raw = p.read_bytes().decode(); eol = "\r\n" if "\r\n" in raw else "\n"
    lines = raw.split(eol); out = fn(lines); p.write_bytes(eol.join(out).encode())
NOTE = {"GAME2": "S. torvum: 1 syntenic copy (Soltor1_07g014590); Soltor1_10g021360 (chr10) is a non-syntenic GAME2-lineage gene, not counted (results/pathway_ortholog_audit)",
        "GAME6": "S. macrocarpon: 1 (Solmac3_07g016120); Solmac3_04g017210 (chr4) is a non-syntenic GAME6-lineage paralog fragment, not counted (results/pathway_ortholog_audit)"}
FIX = {("GAME2", "torvum"): "1", ("GAME6", "macrocarpon"): "1"}
def table3(lines):
    h = lines[0].split("\t"); out = [lines[0]]
    for l in lines[1:]:
        f = l.split("\t")
        if f and f[0] in NOTE:
            for (g, sp), v in FIX.items():
                if f[0] == g: f[h.index(sp)] = v
            while len(f) < len(h): f.append("")
            f[h.index("interpretation")] = NOTE[f[0]]
        out.append("\t".join(f))
    return out
rw("results/tables/Table3_GAME_inventory.tsv", table3)
def fig11(lines):
    r = list(csv.reader(lines)); h = r[0]
    for f in r[1:]:
        if f and f[0] in NOTE:
            for (g, sp), v in FIX.items():
                if f[0] == g: f[h.index(sp)] = v
            f[h.index("interpretation")] = NOTE[f[0]]
    s = io.StringIO(); csv.writer(s, lineterminator="\n").writerows(r); return s.getvalue().rstrip("\n").split("\n") + [""]
rw("results/source_data/Fig11_game_copynumber.csv", fig11)
def omap(lines):
    out = []
    for l in lines:
        f = l.split("\t")
        if len(f) >= 8 and f[0] == "torvum" and f[1] == "GAME2" and f[5] == "Soltor1_10g021360":
            f[5], f[6], f[7] = "Soltor1_07g014590", "chr7", "80746123-80747964"
            l = "\t".join(f)
        out.append(l)
    return out
rw("results/tables/Table_PG1_pathway_ortholog_map.tsv", omap)
DROP = {"Solmac3_04g017210", "Soltor1_10g021360", "Soltor1_07g022970"}
for p in ("results/tables/Table_P1_locus_coordinates.tsv", "docs/manuscript/PLOS_supporting_datasets/S21_Dataset.tsv"):
    rw(p, lambda L: [l for l in L if not (len(l.split("\t")) > 2 and l.split("\t")[1] in DROP)])
print("done")
