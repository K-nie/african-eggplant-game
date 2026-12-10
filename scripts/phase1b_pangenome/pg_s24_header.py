#!/usr/bin/env python3
"""Final S24 header (2026-12-07): replace the comment block of S24_Dataset.tsv with a self-contained column
description (no internal document or script references; counts read from the table itself). Data rows are not
touched. Runs after reconcile_supp_tables_2026-12-03.py in the label-audit chain.
Usage: pg_s24_header.py [S24_Dataset.tsv]"""
import sys, csv, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[2]
P = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "docs/manuscript/PLOS_supporting_datasets/S24_Dataset.tsv"
lines = P.read_text().splitlines(keepends=True)
body = [l for l in lines if not l.startswith("#")]
rows = list(csv.DictReader(body, delimiter="\t"))
mm = [r for r in rows if r["best!=syntenic"] == "True"]
orth = sum(1 for r in mm if r["syn_block_class"] == "ORTHOLOGOUS")
hdr = f"""# S24 Dataset. Label-choice test. For each tomato identifier (sollyc4.0_ID) carried by two or more S. aethiopicum genes, exactly one of which is syntenic with the tomato gene, the DIAMOND best-hit copy compared with the syntenic copy ({len(rows)} identifiers; best hit is not the syntenic copy for {len(mm)}).
# Columns:
#   label — tomato identifier (sollyc4.0_ID, version suffix removed); a gene whose sollyc4.0_ID lists several identifiers counts as a copy of each
#   copies — S. aethiopicum genes carrying the identifier
#   syntenic_copy — the copy whose MCScanX syntenic tomato partner is the identifier
#   best_hit_copy — the copy with the highest DIAMOND bitscore to the identifier's tomato protein
#   bit_syntenic / bit_best — DIAMOND bitscores
#   margin_pct — 100*(bit_best-bit_syntenic)/bit_best at full precision; the margin statistics in the text are computed from this column
#   best!=syntenic — True if the best hit is not the syntenic copy
#   best_maxTPM / syn_maxTPM — maximum TPM of each copy across the S. aethiopicum SolPanGenomics libraries
#   best_fulllen / syn_fulllen — full-length copy: protein length >=0.8x the tomato protein and a Pfam-A domain (hmmsearch --cut_ga) covering >=80% of its HMM
#   syn_block_class — ORTHOLOGOUS / PARALOGOUS / NA: the MCScanX S. aethiopicum-tomato block carrying the syntenic copy, classed by its median Ks against the cutoff Ks = 0.367 (S25); NA = syntenic copy not in such a block. {orth} of the {len(mm)} mismatches lie in ORTHOLOGOUS blocks (the S27 rows).
"""
P.write_text(hdr + "".join(body))
print(f"S24 header rewritten: {len(rows)} identifiers, {len(mm)} mismatches, {orth} orthologous")
