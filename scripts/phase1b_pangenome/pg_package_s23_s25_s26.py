#!/usr/bin/env python3
"""Package S23, S25 and S26 Datasets from the label-audit outputs (added 2026-12-07; previously assembled by hand).

S23 = Table_A5_label_audit.tsv with the dataset header; S25 = Table_A5d_block_ks.tsv with the dataset header;
S26 = per-genome rates from a5b_label_choice.json (aethiopicum, all blocks), a5c_margins.json (other genomes,
all blocks) and a5d_block_ks.json (orthologous blocks only).
Usage: pg_package_s23_s25_s26.py [RES_DIR] [OUT_DIR]   (defaults: results/phase1b_pangenome, PLOS_supporting_datasets)
"""
import json, sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[2]
RES = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "results/phase1b_pangenome"
OUT = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "docs/manuscript/PLOS_supporting_datasets"

S23_HEAD = """# S23 Dataset. Genome-wide audit of annotation-transferred orthology: every S. aethiopicum gene with a sollyc4.0_ID label, classified against MCScanX synteny to tomato ITAG4.0.
# Columns:
#   gene — Solaet3 gene id
#   label — sollyc4.0_ID (tomato best-hit transfer); all identifiers listed, comma-separated, version suffixes stripped
#   class — CONCORDANT if any listed identifier is a syntenic tomato partner; DISCORDANT if the gene has syntenic partners but none is listed; UNRESOLVED if no syntenic partner
#   block — MCScanX collinear block id
#   syn_tomato_partner — syntenic tomato gene (the matched identifier when CONCORDANT)
#   pfam — Pfam domains
#   specialised — Y if Pfam p450(PF00067) or UDPGT(PF00201)
#   tandem_flag — 'multilabel' if any listed identifier is on >1 aeth gene
#   max_tpm — max TPM across the S. aethiopicum SolPanGenomics libraries (organ-agnostic)
#   gilo_shum_fst — Bhatia/Hudson ratio-of-sums gene FST (gene body +/-2kb)
"""
S25_HEAD = """# S25 Dataset. MCScanX collinear-block Ks (S. aethiopicum vs tomato ITAG4.0, Yang-Nielsen method) and orthologous/paralogous classification (cutoff Ks=0.367 from a 2-component Gaussian mixture on log10 Ks).
# Columns:
#   block — MCScanX block id
#   n_anchors — anchor pairs in the block
#   median_Ks — median Ks of the block's anchors (YN)
#   class — ORTHOLOGOUS (Ks<0.367) / PARALOGOUS
"""
S26_HEAD = """# S26 Dataset. Per-genome label-audit summary: two-copy sollyc4.0_ID labels with exactly one syntenic copy, DIAMOND best-hit != syntenic rate, all blocks vs orthologous blocks only.
# Columns:
#   genome — Solanum species
#   n_labels_all / n_mismatch_all / P_all / CI_all — all MCScanX blocks
#   n_labels_orth / n_mismatch_orth / P_orth / CI_orth — orthologous blocks only (Ks<0.367)
"""

def body(p):
    return "".join(l for l in open(p) if not l.startswith("#"))

(OUT / "S23_Dataset.tsv").write_text(S23_HEAD + body(RES / "Table_A5_label_audit.tsv"))
(OUT / "S25_Dataset.tsv").write_text(S25_HEAD + body(RES / "Table_A5d_block_ks.tsv"))

b = json.load(open(RES / "a5b_label_choice.json"))["b_label_choice_aethiopicum"]
c = json.load(open(RES / "a5c_margins.json"))["e_per_genome"]
d = json.load(open(RES / "a5d_block_ks.json"))["c_P_best_ne_syntenic_orthologonly"]
rows = ["genome\tn_labels_all\tn_mismatch_all\tP_all\tCI_all\tn_labels_orth\tn_mismatch_orth\tP_orth\tCI_orth"]
for g in ("aethiopicum", "anguivi", "macrocarpon", "torvum"):
    a = dict(n=b["n_labels"], m=b["n_mismatch"], P=b["P_best_ne_syntenic"], CI=b["CI95"]) if g == "aethiopicum" else \
        dict(n=c[g]["n_labels"], m=c[g]["n_mismatch"], P=c[g]["P_best_ne_syntenic"], CI=c[g]["CI95"])
    o = d[g]
    rows.append(f"{g}\t{a['n']}\t{a['m']}\t{a['P']}\t{a['CI'][0]}-{a['CI'][1]}\t"
                f"{o['n_labels']}\t{o['n_mismatch']}\t{o['P']}\t{o['CI'][0]}-{o['CI'][1]}")
(OUT / "S26_Dataset.tsv").write_text(S26_HEAD + "\n".join(rows) + "\n")
print("wrote S23, S25, S26 to", OUT)
