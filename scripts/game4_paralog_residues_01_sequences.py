#!/usr/bin/env python3
"""GAME4 paralog residue comparison -- step 1: build the sequence set.

Collects the two S. aethiopicum GAME4-labelled copies (chr10 syntenic/expressed
and chr8 silent paralog), their matching copies in S. anguivi and S. macrocarpon,
tomato GAME4 (Solyc12g006460 / NP_001352903.1), potato GAME4 (XP_006351981.1),
and the nearest tomato chr8 cytochrome-P450 (Solyc08g007050) as a stand-in for the
"tomato chr8 block gene" comparison -- see note below.

NOTE on the tomato chr8 collinear block (MCScanX block 659, aeth-chr8 <-> tomato-chr8):
screening all 75 tomato genes in block 659 with Pfam PF00067 (p450, --cut_ga and E<=1)
returns NO cytochrome P450. The eggplant chr8 copy (Solaet3_08g005700) is not itself a
collinearity anchor (it is a transposed GAME4 paralog inserted into a P450-free chr8
block). Its best tomato chr8 BLAST hit, Solyc08g007050 (CYP72-like, PF00067 244.6 bits),
lies OUTSIDE block 659. It is included here, explicitly flagged, so the identity matrix
can contrast "chr8 copy vs GAME4" against "chr8 copy vs nearest tomato chr8 P450".

Writes: results/game4_paralogs/game4_set.faa, results/game4_paralogs/sequences.tsv
"""
import sys, os
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # repo root (analysis/)

OUT = "results/game4_paralogs"
os.makedirs(OUT, exist_ok=True)

def read_fasta(path):
    d, name, seq = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name: d[name] = "".join(seq)
            name = line[1:].split()[0]; seq = []
        else:
            seq.append(line.strip())
    if name: d[name] = "".join(seq)
    return d

# (label, source_id, proteome_path, raw_header_id, source_description, role)
MEMBERS = [
    ("SlGAME4_Solyc12g006460", "NP_001352903.1",
     "results/game4_identity/refs/tomato_GAME4.faa", "NP_001352903.1",
     "tomato GAME4 RefSeq (== ITAG Solyc12g006460.2.1, 487/487 id over overlap)", "reference_GAME4"),
    ("StGAME4_XP006351981", "XP_006351981.1",
     "results/game4_identity/refs/potato_GAME4.faa", "XP_006351981.1",
     "potato GAME4 (beta-amyrin 11-oxidase-like) RefSeq, from repo refs/", "reference_GAME4"),
    ("Saet_chr10_Solaet3_10g021600", "Solaet3_10g021600.1",
     "data/proteomes/aethiopicum.fa", "Solaet3_10g021600.1",
     "S. aethiopicum chr10 GAME4 (tomato-chr12 syntenic, fruit-expressed 11.8x)", "chr10_expressed"),
    ("Saet_chr8_Solaet3_08g005700", "Solaet3_08g005700.1",
     "data/proteomes/aethiopicum.fa", "Solaet3_08g005700.1",
     "S. aethiopicum chr8 copy (silent paralog, 0 RNA-seq reads; MCScanX block 659)", "chr8_silent"),
    ("Sang_chr10_Solang8_10g021550", "Solang8_10g021550.1",
     "data/proteomes/anguivi.fa", "Solang8_10g021550.1",
     "S. anguivi chr10 GAME4 ortholog", "chr10_expressed"),
    ("Sang_chr8_Solang8_08g006260", "Solang8_08g006260.1",
     "data/proteomes/anguivi.fa", "Solang8_08g006260.1",
     "S. anguivi chr8 copy", "chr8_silent"),
    ("Smac_chr10_Solmac3_10g020950", "Solmac3_10g020950.1",
     "data/proteomes/macrocarpon.fa", "Solmac3_10g020950.1",
     "S. macrocarpon chr10 GAME4 ortholog", "chr10_expressed"),
    ("Smac_chr8_Solmac3_08g005930", "Solmac3_08g005930.1",
     "data/proteomes/macrocarpon.fa", "Solmac3_08g005930.1",
     "S. macrocarpon chr8 copy", "chr8_silent"),
    ("Sl_chr8CYP_Solyc08g007050", "Solyc08g007050.2.1",
     "results/game4_paralogs/_work/Solyc08g007050.faa", "Solyc08g007050",
     "tomato chr8 nearest CYP72-like P450 (NOT in collinear block 659; block 659 has NO P450)", "tomato_chr8_P450_outside_block"),
]

cache = {}
def get_seq(path, rid):
    if path not in cache:
        cache[path] = read_fasta(path)
    d = cache[path]
    if rid in d:
        return d[rid]
    # fall back: match by gene prefix (handles |-joined or versioned headers)
    for k, v in d.items():
        if k.split("|")[0].split(".")[0] == rid.split(".")[0] or k == rid or k.startswith(rid):
            return v
    raise KeyError(f"{rid} not found in {path}")

faa = open(f"{OUT}/game4_set.faa", "w")
tsv = open(f"{OUT}/sequences.tsv", "w")
tsv.write("label\tsource_id\tsource_file\tprotein_length\trole\tsource_description\n")
for label, sid, path, rid, desc, role in MEMBERS:
    s = get_seq(path, rid).replace("*", "")
    faa.write(f">{label}\n{s}\n")
    tsv.write(f"{label}\t{sid}\t{path}\t{len(s)}\t{role}\t{desc}\n")
faa.close(); tsv.close()
print(f"Wrote {OUT}/game4_set.faa ({len(MEMBERS)} sequences) and sequences.tsv")
for label, sid, path, rid, desc, role in MEMBERS:
    print(f"  {label:32s} len={len(get_seq(path, rid).replace('*',''))}")
