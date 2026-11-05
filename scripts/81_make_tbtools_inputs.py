#!/usr/bin/env python
"""Paper 1 — prepare TBtools-II input files so Benjamin can draw S13 Fig (chromosome map) and S9 Fig
(aeth-vs-tomato dual synteny) in the TBtools-II GUI. This script only PREPARES files; it draws nothing.

Outputs under docs/manuscript/tbtools_inputs/:
  chromosome_map/<sp>.chrlen.txt        chromosome\tlength (chr1-12)
  chromosome_map/<sp>.genes.gff3        gene-only GFF3 (chr1-12)
  chromosome_map/<sp>.highlight.txt     gene_id\tdisplay_label\tclass  (the loci to mark)
  chromosome_map/class_colors.txt       class\thex_colour (GAME vs sterol GT)
  synteny/aeth_tomato.collinearity      MCScanX collinearity (copied)
  synteny/aeth_tomato.gff               combined MCScanX gff (ae##/sl## + gene id) (copied)
  synteny/aethiopicum.chrlen.txt, synteny/tomato.chrlen.txt
  synteny/highlight_links.txt           aeth locus + named + syntenic tomato partner + class
"""
import shutil, re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GEN = ROOT / "data/genomes"
OUT = ROOT / "docs/manuscript/tbtools_inputs"
SCR = Path("/private/tmp/claude-501/-Users-black-einstein-Desktop-Other-Projects-AFRICAN-EGGPLANT/"
           "a334bdc4-187c-4173-820a-b8a8f92c1526/scratchpad/mcscanx/aeth_tomato")
LOCI = ROOT / "results/tables/Table_P1_locus_coordinates.tsv"
CMAP = OUT / "chromosome_map"; SYN = OUT / "synteny"
for d in (CMAP, SYN):
    d.mkdir(parents=True, exist_ok=True)

SP = {"aethiopicum":"Saethiopicum","anguivi":"Sanguivi","macrocarpon":"Smacrocarpon","torvum":"Storvum"}
CHROMS = [f"chr{i}" for i in range(1, 13)]
C_GAME, C_STER = "#0072B2", "#E69F00"
KIND_LABEL = {"normal":"", "chr8copy":" (chr8 silent copy)", "arraydup":" (SGT1 array)", "extradup":" (extra copy)"}


def chrlen(prefix, chroms_prefix="chr"):
    out = []
    for ln in (GEN / prefix.split("/")[0] / f"{prefix.split('/')[-1]}.fasta.fai").read_text().splitlines():
        f = ln.split("\t")
        if f[0] in CHROMS:
            out.append((f[0], f[1]))
    out.sort(key=lambda x: int(x[0][3:]))
    return out


def gene_only_gff(sp, prefix, dest):
    with dest.open("w") as o:
        for ln in (GEN / sp / f"{prefix}_genes.gff3").read_text().splitlines():
            if ln.startswith("#"):
                continue
            f = ln.split("\t")
            if len(f) > 3 and f[2] == "gene" and re.match(r"^chr\d{1,2}$", f[0]):
                o.write(ln + "\n")


def main():
    # ---- chromosome map, per genome ----
    loci_rows = [l.split("\t") for l in LOCI.read_text().splitlines() if l and not l.startswith("#")]
    hdr = loci_rows[0]; loci_rows = loci_rows[1:]
    ci = {c: i for i, c in enumerate(hdr)}
    for sp, prefix in SP.items():
        cl = chrlen(f"{sp}/{prefix}")
        (CMAP / f"{sp}.chrlen.txt").write_text("Chr\tLength\n" + "\n".join(f"{c}\t{L}" for c, L in cl) + "\n")
        gene_only_gff(sp, prefix, CMAP / f"{sp}.genes.gff3")
        with (CMAP / f"{sp}.highlight.txt").open("w") as o:
            o.write("gene_id\tdisplay_label\tclass\n")
            for r in loci_rows:
                if r[ci["species"]] != sp:
                    continue
                fam, cls, kind = r[ci["family"]], r[ci["class"]], r[ci["kind"]]
                label = fam + KIND_LABEL.get(kind, "")
                o.write(f"{r[ci['gene_id']]}\t{label}\t{'GAME' if cls=='GAME' else 'sterol_GT'}\n")
    (CMAP / "class_colors.txt").write_text(f"class\thex_colour\nGAME\t{C_GAME}\nsterol_GT\t{C_STER}\n")

    # ---- synteny: copy MCScanX files + chrlen + highlight links ----
    shutil.copy(SCR / "at.collinearity", SYN / "aeth_tomato.collinearity")
    shutil.copy(SCR / "at.gff", SYN / "aeth_tomato.gff")
    cl = chrlen("aethiopicum/Saethiopicum")
    (SYN / "aethiopicum.chrlen.txt").write_text("Chr\tLength\n" + "\n".join(f"{c}\t{L}" for c, L in cl) + "\n")
    tl = [("SL4.0ch01","90863682"),("SL4.0ch02","53473368"),("SL4.0ch03","65298490"),("SL4.0ch04","64459972"),
          ("SL4.0ch05","65269487"),("SL4.0ch06","47258699"),("SL4.0ch07","67883646"),("SL4.0ch08","63995357"),
          ("SL4.0ch09","68513564"),("SL4.0ch10","64792705"),("SL4.0ch11","54379777"),("SL4.0ch12","66688036")]
    (SYN / "tomato.chrlen.txt").write_text("Chr\tLength\n" + "\n".join(f"{c}\t{L}" for c, L in tl) + "\n")

    # aeth locus, label, class, named tomato (chr), syntenic tomato (chr)
    links = [
     ("Solaet3_10g021600","GAME4 (chr10)","GAME","Solyc12g006460","12","Solyc12g006460","12"),
     ("Solaet3_08g005700","GAME4 chr8 copy","GAME","Solyc12g006460","12","Solyc08g013750","08"),
     ("Solaet3_07g025830","GAME1","GAME","Solyc07g043490","07","Solyc07g043490","07"),
     ("Solaet3_07g025770","GAME2","GAME","Solyc07g043410","07","Solyc07g043410","07"),
     ("Solaet3_07g025820","GAME6","GAME","Solyc07g043460","07","Solyc07g043460","07"),
     ("Solaet3_07g025790","GAME11","GAME","NA","NA","Solyc07g043420","07"),
     ("Solaet3_07g036450","GAME7","GAME","Solyc07g062510","07","Solyc07g062510","07"),
     ("Solaet3_07g008740","GAME17","GAME","Solyc07g043450","07","Solyc04g008530","04"),
     ("Solaet3_12g007260","GAME18","GAME","Solyc02g065670","02","Solyc05g055343","05"),
     ("Solaet3_06g003210","SGT1","sterol_GT","Solyc06g007980","06","Solyc06g008490","06"),
     ("Solaet3_09g014820","SGT2","sterol_GT","Solyc09g061860","09","Solyc09g061860","09"),
     ("Solaet3_11g011340","SGT3","sterol_GT","Solyc04g071540","04","Solyc04g071540","04"),
    ]
    with (SYN / "highlight_links.txt").open("w") as o:
        o.write("# aeth locus + tomato partners to draw in colour over grey background blocks.\n")
        o.write("# named_tomato = best-hit ortholog (sollyc4.0_ID); syntenic_tomato = partner in the MCScanX collinear block.\n")
        o.write("# They differ for GAME4 chr8 copy (named chr12 vs syntenic chr8), GAME17 (chr7 vs chr4), GAME18 (chr2 vs chr5).\n")
        o.write("aeth_gene\tlabel\tclass\tcolour\tnamed_tomato\tnamed_chr\tsyntenic_tomato\tsyntenic_chr\n")
        for g, lab, cls, nt, nc, st, sc in links:
            col = C_GAME if cls == "GAME" else C_STER
            o.write(f"{g}\t{lab}\t{cls}\t{col}\t{nt}\t{nc}\t{st}\t{sc}\n")

    print("wrote TBtools inputs:")
    for p in sorted(OUT.rglob("*")):
        if p.is_file():
            print(f"  {p.relative_to(OUT)}  ({p.stat().st_size} b)")


if __name__ == "__main__":
    main()
