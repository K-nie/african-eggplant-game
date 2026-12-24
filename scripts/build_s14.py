#!/usr/bin/env python3
"""S14 Dataset (2026-12-08): S. macrocarpon-branch positions of GAME4 (chromosome-10 gene) and GAME7, in two blocks per gene:
'resolved' (the outgroup carries the S. aethiopicum + S. anguivi residue: a change on the S. macrocarpon branch) and
'third_state' (outgroup, S. aethiopicum + S. anguivi and S. macrocarpon all differ: not assigned to a branch).
Source: results/table6_branch_subs/sites.tsv from scripts/table6_branch_substitutions.py (GAME4 outgroups tomato
Solyc12g006460 + potato XM_006351919; GAME7 outgroup tomato Solyc07g062520 since 2026-12-23, was Solyc07g062510). ref_pos = residue number on the
S. aethiopicum protein (GAME4 Solaet3_10g021600, GAME7 Solaet3_07g036450). Notes for positions 76, 220 and 337 are carried
over from the previous S14 (variation in the nine additional S. aethiopicum accessions)."""
import csv, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
S14 = ROOT / "docs/manuscript/PLOS_supporting_datasets/S14_Dataset.tsv"
rows = list(csv.DictReader(open(ROOT / "results/table6_branch_subs/sites.tsv"), delimiter="\t"))
NOTES = {("GAME4", 76): "S. macrocarpon A->S; accession PI 441895 carries A->P at the same site (same variable site, different derived residue)",
         ("GAME4", 220): "L->F also in S. aethiopicum accession PI 441895 (same derived residue)",
         ("GAME4", 337): "N->D also in S. aethiopicum accession PI 441895 (same derived residue)"}
OUT = {"GAME4": ("tomato", "potato"), "GAME7": ("tomato",)}
lines = ["gene\tblock\tref_pos\taethiopicum\tanguivi\tmacrocarpon\ttomato\tpotato\tchange\tnote"]
counts = {}
for gene in ("GAME4", "GAME7"):
    for block, cls in (("resolved", "S. macrocarpon branch"), ("third_state", "third state")):
        sub = sorted((r for r in rows if r["family"] == gene and r["class"] == cls), key=lambda r: int(r["aeth_residue"]))
        counts[(gene, block)] = len(sub)
        for r in sub:
            og = r["outgroup"].split(","); t = og[0]; p = og[1] if len(og) > 1 else "-"
            pos = int(r["aeth_residue"]); a, m = r["aethiopicum"], r["macrocarpon"]
            change = f"{a}->{m} (S. macrocarpon)" if block == "resolved" else f"aeth/anguivi {a}, S. macrocarpon {m}, outgroup {t}"
            lines.append("\t".join([gene, block, str(pos), a, r["anguivi"], m, t, p, change, NOTES.get((gene, pos), "")]))
hdr = f"""# S14 Dataset. S. macrocarpon-branch amino-acid positions of GAME4 (chromosome-10 gene) and GAME7, polarised with tomato (GAME4: tomato + potato). For each gene, the 'resolved' block lists positions where the outgroup carries the S. aethiopicum + S. anguivi residue (a change on the S. macrocarpon branch); the 'third_state' block lists positions where the outgroup, S. aethiopicum + S. anguivi and S. macrocarpon all carry different residues, which are not assigned to a branch. GAME4: {counts[('GAME4','resolved')]} resolved, {counts[('GAME4','third_state')]} third-state; GAME7: {counts[('GAME7','resolved')]} resolved, {counts[('GAME7','third_state')]} third-state.
# Columns:
#   gene — GAME4 (reference S. aethiopicum Solaet3_10g021600) or GAME7 (reference Solaet3_07g036450)
#   block — resolved / third_state
#   ref_pos — residue position on the S. aethiopicum reference protein (1-based)
#   aethiopicum / anguivi / macrocarpon — residue in each taxon
#   tomato / potato — outgroup residue (GAME4: tomato Solyc12g006460, potato XM_006351919; GAME7: tomato Solyc07g062520; '-' = not used)
#   change — inferred S. macrocarpon-branch change (resolved) or the three residues (third_state)
#   note — variation at the site among nine additional S. aethiopicum accessions, where recorded
"""
S14.write_text(hdr + "\n".join(lines) + "\n")
print({f"{g} {b}": n for (g, b), n in counts.items()})
