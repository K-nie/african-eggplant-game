#!/usr/bin/env python3
"""Reconcile supplementary tables against their source scripts (2026-12-03).

Four reporting discrepancies were found when the manuscript numbers were recomputed.
This regenerates the two STALE tables so they agree with the authoritative source outputs.
It reads only committed source artifacts (no scratchpad); it changes no manuscript text.

Item 1  S24 bitscore margin: the manuscript's "18.8% below 1%, median 11.6%" came from
        pg_a5c_margins.py (a5c_margins.json: frac_lt1pct 0.188, median 0.1159), using
        margin=(bit_best-bit_syntenic)/bit_best at FULL precision. S24 publishes bitscores
        rounded to 1 dp, so recomputing from S24 gives 19.1% (one boundary row). Fix: add a
        full-precision margin_pct column to S24 (from Table_A5c_margins.tsv) so 18.8% (72/382)
        reproduces from the published table.

Item 2  S24 syn_block_class: the stored column (364 ORTHOLOGOUS over the 382 mismatches) is a
        STALE A5d classification; reproducing A6's ORTH(syntenic) rule from the CURRENT
        Table_A5d_block_ks.tsv + collinearity gives 358, matching S26 (n_mismatch_orth) and S27
        (358 rows). Fix: recompute syn_block_class for every S24 row from the current A5d.

Item 4  S3 GAME7 row: S3_Dataset.tsv and P1S3 are stale (GAME7 5 taxa / 520 / 512), predating the
        GAME7 correction (S. torvum copy dropped, 3 eggplant taxa polarised with tomato). The
        authoritative results/tables/Table5_GAME_tree_congruence.tsv already has the corrected
        GAME7 (4 / 519 / 518, RF_max 2). Fix: re-derive S3_Dataset.tsv + P1S3 from Table5.
        (Every other S3 row is already identical to Table5.)

Item 3 is a Methods-text fix only (no table changes); see the report.
"""
import re, csv, collections, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
RES = ROOT / "results/phase1b_pangenome"
PLOS = ROOT / "docs/manuscript/PLOS_supporting_datasets"
strip = lambda s: re.sub(r"\.\d+$", "", s)

# ---------- shared: current A5d block classification (A6 ORTH logic) ----------
bcls = {}
for l in open(RES / "Table_A5d_block_ks.tsv"):
    if l.startswith(("#", "block\t")): continue
    f = l.rstrip("\n").split("\t"); bcls[f[0]] = f[3].strip()
g2b = {}; cur = None; cross = False
for line in open(ROOT / "docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity"):
    m = re.match(r"## Alignment (\d+):.* (\w+)&(\w+)", line)
    if m:
        cur = m.group(1)
        cross = (m.group(2).startswith("ae") and m.group(3).startswith("sl")) or \
                (m.group(3).startswith("ae") and m.group(2).startswith("sl"))
        continue
    if not cross: continue
    am = re.match(r"\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)", line)
    if am:
        for g in (am.group(1), am.group(2)):
            if g.startswith("Solaet3"): g2b[g] = cur
def block_class(gene):
    blk = g2b.get(gene)
    if blk is None: return "NA"
    return bcls.get(blk, "NA")

# ---------- a5c full-precision margins (item 1) ----------
Ac = {}
Hc = "label syntenic best_hit bit_best bit_syn margin mismatch LOCAL_DISTANT margin_bin best_silent syn_silent same_orthogroup".split()
ic = {c: k for k, c in enumerate(Hc)}
for l in open(RES / "Table_A5c_margins.tsv"):
    if l.startswith(("#", "label\t")): continue
    r = l.rstrip("\n").split("\t")
    Ac[(r[ic["label"]], r[ic["syntenic"]], r[ic["best_hit"]])] = float(r[ic["margin"]])

# ================= S24 rebuild =================
src = [l.rstrip("\n") for l in open(PLOS / "S24_Dataset.tsv")]
comments = [l for l in src if l.startswith("#")]
body = [l for l in src if not l.startswith("#")]
h = body[0].split("\t"); i = {c: k for k, c in enumerate(h)}
new_hdr = h[:i["bit_best"] + 1] + ["margin_pct"] + h[i["bit_best"] + 1:]
# margin_pct description + updated syn_block_class note
newcom = []
for c in comments:
    if c.startswith("#   bit_syntenic / bit_best"):
        newcom.append(c)
        newcom.append("#   margin_pct — 100*(bit_best-bit_syntenic)/bit_best at full precision (pg_a5c_margins.py); "
                      "the manuscript's margin statistics are computed from this column.\n".rstrip("\n"))
    elif c.startswith("#   syn_block_class"):
        newcom.append("#   syn_block_class — ORTHOLOGOUS / PARALOGOUS / NA: the MCScanX ae<->tomato block carrying the "
                      "syntenic copy, classed by its median Ks against the A5d cutoff (Ks=0.367); NA = syntenic copy not "
                      "in an ae<->tomato block. Recomputed from the current Table_A5d_block_ks.tsv so it matches S26/S27 "
                      "(358 ORTHOLOGOUS over the 382 mismatches).")
    else:
        newcom.append(c)
out_rows = []
orth_mis = mis = 0; lt1 = 0
for line in body[1:]:
    r = line.split("\t")
    key = (r[i["label"]], r[i["syntenic_copy"]], r[i["best_hit_copy"]])
    margin_pct = round(Ac[key] * 100, 2)
    r[i["syn_block_class"]] = block_class(r[i["syntenic_copy"]])
    nr = r[:i["bit_best"] + 1] + [f"{margin_pct:.2f}"] + r[i["bit_best"] + 1:]
    out_rows.append(nr)
    if r[i["best!=syntenic"]] == "True":
        mis += 1
        if r[i["syn_block_class"]] == "ORTHOLOGOUS": orth_mis += 1
        if margin_pct < 1.0: lt1 += 1
with open(PLOS / "S24_Dataset.tsv", "w") as f:
    f.write("\n".join(newcom) + "\n")
    f.write("\t".join(new_hdr) + "\n")
    for nr in out_rows: f.write("\t".join(nr) + "\n")
print(f"[S24] mismatches={mis}  ORTHOLOGOUS(syn_block_class)={orth_mis}  margin_pct<1%={lt1} ({100*lt1/mis:.2f}%)")

# ================= S3 / P1S3 rebuild from Table5 =================
t5 = [l.rstrip("\n").split("\t") for l in open(ROOT / "results/tables/Table5_GAME_tree_congruence.tsv")]
th = t5[0]; ti = {c: k for k, c in enumerate(th)}
S3COLS = ["gene", "n_taxa", "aln_cols", "trim_cols", "iqtree_model", "mean_UFBoot",
          "mean_RAxML_BS", "RF_raxml_iqtree", "RF_max", "normRF",
          "cophenetic_pearson_r", "cophenetic_spearman_r"]
def s3_rows():
    for r in t5[1:]:
        yield [r[ti[c]] for c in S3COLS]
# P1S3 (plain 12-col, no header comment) -- preserve existing format
for path in [ROOT / "results/supplementary/paper1/SupplementaryData_P1S3_game_tree_congruence.tsv",
             ROOT / "docs/manuscript/upload_v2/supplementary_data/SupplementaryData_P1S3_game_tree_congruence.tsv",
             ROOT / "submission/paper1/supplementary/data/SupplementaryData_P1S3_game_tree_congruence.tsv"]:
    if path.exists():
        with open(path, "w") as f:
            f.write("\t".join(S3COLS) + "\n")
            for row in s3_rows(): f.write("\t".join(row) + "\n")
        print(f"[P1S3] rewrote {path.relative_to(ROOT)}")
# S3_Dataset.tsv (keep its header comment block, update GAME4 note stays; refresh rows)
s3src = [l.rstrip("\n") for l in open(PLOS / "S3_Dataset.tsv")]
s3com = [l for l in s3src if l.startswith("#")]
with open(PLOS / "S3_Dataset.tsv", "w") as f:
    if s3com: f.write("\n".join(s3com) + "\n")
    f.write("\t".join(S3COLS) + "\n")
    for row in s3_rows(): f.write("\t".join(row) + "\n")
g7 = next(row for row in s3_rows() if row[0] == "GAME7")
print(f"[S3] GAME7 row now: {g7}")
