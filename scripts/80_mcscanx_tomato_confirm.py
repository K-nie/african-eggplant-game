#!/usr/bin/env python
"""Paper 1 (#2 confirmation) — formal MCScanX collinearity of the GAME/SGT loci against tomato ITAG4.0,
to confirm the flanking-window synteny calls.

Inputs (scratch mcscanx/aeth_tomato/): at.gff (ae##/sl## + gene id), at.blast (DIAMOND aeth+tomato
all-vs-all), produced upstream; MCScanX run here with defaults (-s 5 -m 25). For each of the 11 GAME/SGT
loci + the chr8 GAME4 copy, reports: in a collinear block with tomato (yes/no), block ID, number of
anchors (N), and the tomato chromosome of the block; then compares with the flanking-window call.

Output: results/tables/Table_P1_mcscanx_tomato_confirm.tsv ; updates block IDs into
results/tables/Table_P1_synteny_duplication.tsv (part A).
"""
import re, subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
D = Path("/private/tmp/claude-501/-Users-black-einstein-Desktop-Other-Projects-AFRICAN-EGGPLANT/"
         "a334bdc4-187c-4173-820a-b8a8f92c1526/scratchpad/mcscanx/aeth_tomato")
MCSX = "MCScanX"
OUT = ROOT / "results/tables/Table_P1_mcscanx_tomato_confirm.tsv"
SYN = ROOT / "results/tables/Table_P1_synteny_duplication.tsv"

LOCI = [("GAME4 (chr10)","Solaet3_10g021600","12"),("GAME4 chr8 copy","Solaet3_08g005700","08"),
        ("GAME1","Solaet3_07g025830","07"),("GAME2","Solaet3_07g025770","07"),
        ("GAME6","Solaet3_07g025820","07"),("GAME11","Solaet3_07g025790","07"),
        ("GAME7","Solaet3_07g036450","07"),("GAME17","Solaet3_07g008740","04"),
        ("GAME18","Solaet3_12g007260","05"),("SGT1","Solaet3_06g003210","06"),
        ("SGT2","Solaet3_09g014820","09"),("SGT3","Solaet3_11g011340","04")]
# the "flank_nbhd" tomato chr above = dominant tomato chr of the +/-15 window (from Table_P1_synteny_duplication)


def tomato_chr_of_gene():
    """gene_id -> tomato chr (sl##) from at.gff (tomato rows only)."""
    d = {}
    for ln in (D / "at.gff").read_text().splitlines():
        f = ln.split("\t")
        if f[0].startswith("sl"):
            d[f[1]] = f[0][2:]  # '07'
    return d


def main():
    if not (D / "at.collinearity").exists():
        print("running MCScanX (-s 5 -m 25) ...")
        subprocess.run([MCSX, "-s", "5", "-m", "25", str(D / "at")],
                       cwd=str(D), capture_output=True, text=True)
    tchr = tomato_chr_of_gene()
    # parse collinearity: blocks of aeth<->tomato gene pairs
    gene_blocks = {}      # aeth_gene -> list of (block_id, N, set(tomato_chrs in block))
    cur_id = None; cur_N = 0; cur_tomchr = []
    block_pairs = {}      # block_id -> list of (geneA, geneB)
    for ln in (D / "at.collinearity").read_text().splitlines():
        if ln.startswith("## Alignment"):
            m = re.search(r"Alignment (\d+):.*N=(\d+)", ln)
            cur_id = m.group(1); cur_N = int(m.group(2)); block_pairs[cur_id] = []
        elif ln.strip() and not ln.startswith("#"):
            # "  0-  0:  geneA  geneB  evalue"
            parts = ln.split()
            # format: <blk>-<idx>:  geneA  geneB  evalue
            toks = [t for t in parts if t not in (":",)]
            # geneA, geneB are the two gene ids
            genes = [t for t in toks if t.startswith(("Solaet3_", "Solyc"))]
            if len(genes) == 2:
                block_pairs[cur_id].append(tuple(genes))
    # for each block, which aeth genes + which tomato chrs
    for bid, pairs in block_pairs.items():
        tomchrs = set()
        aeth_in = set()
        for a, b in pairs:
            for g in (a, b):
                if g.startswith("Solyc"):
                    tomchrs.add(tchr.get(g, "?"))
                elif g.startswith("Solaet3_"):
                    aeth_in.add(g)
        N = len(pairs)
        for ag in aeth_in:
            gene_blocks.setdefault(ag, []).append((bid, N, tomchrs))

    rows = []
    for lab, gid, flank in LOCI:
        blks = gene_blocks.get(gid, [])
        # prefer the block that actually links to tomato (has a tomato chr)
        tom_blks = [(bid, N, tc) for bid, N, tc in blks if tc and tc != {"?"}]
        if tom_blks:
            bid, N, tc = max(tom_blks, key=lambda x: x[1])  # largest-anchor block
            tomchr = ",".join(sorted(c for c in tc if c != "?"))
            incoll = "yes"
        elif blks:
            bid, N, tc = max(blks, key=lambda x: x[1]); tomchr = "none(intra-aeth block only)"; incoll = "no(tomato)"
        else:
            bid, N, tomchr, incoll = "NA", 0, "NA", "no"
        agree = "AGREE" if (tomchr == f"{flank}" or (incoll != "yes")) else \
                ("AGREE" if tomchr == flank else f"CHECK (mcscanx tom{tomchr} vs flank tom{flank})")
        # cleaner agreement: compare mcscanx tomato chr to flank-window chr
        if incoll == "yes":
            agree = "AGREE" if tomchr == flank else f"DISAGREE (mcscanx {tomchr} vs flank {flank})"
        else:
            agree = f"no tomato block (flank said tom{flank})"
        rows.append((lab, gid, incoll, bid, N, tomchr, flank, agree))

    with OUT.open("w") as fh:
        fh.write("# MCScanX collinearity vs tomato ITAG4.0 (DIAMOND aeth+tomato all-vs-all --more-sensitive -e 1e-10 --max-target-seqs 5; MCScanX -s 5 -m 25).\n")
        fh.write("# flank_window_tom_chr = dominant tomato chr of the +/-15 neighbourhood (Table_P1_synteny_duplication part A).\n")
        fh.write("locus\tgene_id\tin_tomato_collinear_block\tblock_id\tn_anchors\tmcscanx_tomato_chr\tflank_window_tom_chr\tagreement\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    print(f"{'locus':16s} {'in_block':10s} {'blk':>5s} {'N':>3s} {'mcsx_tom':9s} {'flank':5s} {'agreement'}")
    for lab, gid, inc, bid, N, tomchr, flank, agree in rows:
        print(f"{lab:16s} {inc:10s} {str(bid):>5s} {N:>3d} {tomchr:9s} {flank:5s} {agree}")
    print(f"\nwrote {OUT.name}")


if __name__ == "__main__":
    main()
