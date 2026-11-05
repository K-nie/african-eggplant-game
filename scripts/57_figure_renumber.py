#!/usr/bin/env python
"""Paper 1 — 17->10 main-figure consolidation by reclassification (no nesting).
Ten figures stay in main text and are renumbered 1-10; seven move to Supplementary
(S8-S14). Transforms a manuscript body: drops moved figure blocks, renumbers kept
blocks, and remaps every in-text cross-reference (kept -> new number, moved ->
"Supplementary Figure S#"). Run on the working and submission body copies.
"""
import re
import sys
from pathlib import Path

# old main number -> new main number (KEPT in main text)
KEPT = {1: 1, 2: 2, 5: 3, 7: 4, 8: 5, 10: 6, 11: 7, 14: 8, 15: 9, 16: 10}
# old main number -> supplementary number (MOVED to SI)
MOVED = {3: 8, 4: 9, 6: 10, 9: 11, 12: 12, 13: 13, 17: 14}

# image basename -> old main number (to identify embed lines)
PATH_OLD = {
    "Fig1_genome_annotation_summary": 1,
    "Fig3_species_tree": 2,
    "Fig8_gcf_concordance": 3,
    "Fig2_orthogroup_summary": 4, "Fig2c_orthogroup_upset": 4,
    "Fig4_game_inventory": 5,
    "Fig11_game_copynumber": 6,
    "Fig_P1_mechanism_C_chemistry": 7,
    "Fig6_SGT1_tandem_array": 8,
    "Fig7_GAME4_cyp72_neighbourhood": 9,
    "Fig10_game_selection_summary": 10,
    "Fig_P1_organ_contrast_composite": 11,
    "Fig_P1_lead_enzyme_variants": 12,
    "Fig_P1_lead_enzyme_ddg": 13,
    "Fig_P1_mechanism_D_structure": 14,
    "Fig_P1_convergence_composite": 15,
    "Fig_P1_mechanism_composite": 16,
    "Fig_P1_game_copynumber_phylo": 17,
}

XREF = re.compile(r"Fig(?:ure|\.)?\s*(\d+)([a-z]?)")


def remap_xref(text):
    def sub(m):
        old = int(m.group(1)); letter = m.group(2)
        if old in KEPT:
            return f"Figure {KEPT[old]}{letter}"
        if old in MOVED:
            return f"Supplementary Figure S{MOVED[old]}"
        return m.group(0)
    return XREF.sub(sub, text)


def embed_oldnum(line):
    for base, old in PATH_OLD.items():
        if f"/{base}.png" in line:
            return old
    return None


def transform(text):
    lines = text.split("\n")
    out = []
    skip_moved_caption = False
    for line in lines:
        # inside a moved caption paragraph: drop until blank line
        if skip_moved_caption:
            if line.strip() == "":
                skip_moved_caption = False
                out.append("")      # keep a single separator; collapsed later
            continue

        if line.startswith("![Figure"):
            old = embed_oldnum(line)
            if old in MOVED:
                continue                       # drop moved embed
            if old in KEPT:
                new = KEPT[old]
                line = re.sub(r"!\[Figure\s*\d+[a-z]?\]",
                              f"![Figure {new}]", line)
                out.append(line)
                continue
            out.append(line); continue

        if line.startswith("**Figure"):
            m = re.match(r"\*\*Figure\s*(\d+)", line)
            old = int(m.group(1)) if m else None
            if old in MOVED:
                skip_moved_caption = True       # drop lead + continuation
                continue
            if old in KEPT:
                new = KEPT[old]
                lead, rest = line.split("**", 2)[1], line.split("**", 2)[2]
                # lead like: 'Figure 5 [`Fig4_game_inventory`].' or 'Figure 5.'
                lead = re.sub(r"^Figure\s*\d+", f"Figure {new}", lead)
                rest = remap_xref(rest)
                out.append(f"**{lead}**{rest}")
                continue
            out.append(line); continue

        out.append(remap_xref(line))

    # collapse 3+ blank runs to a single blank
    result = "\n".join(out)
    result = re.sub(r"\n{3,}", "\n\n", result)
    return result


if __name__ == "__main__":
    for p in sys.argv[1:]:
        path = Path(p)
        path.write_text(transform(path.read_text()))
        print(f"transformed {p}")
