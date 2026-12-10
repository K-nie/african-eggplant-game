#!/usr/bin/env python3
"""GAME4 paralog residue comparison -- step 2 (integrity + motifs) final table.

Motifs are anchored on tomato GAME4 (NP_001352903.1) alignment columns and read off
every copy, so a difference can be judged against the functional GAME4-clade members
(chr10 expressed copies + potato GAME4), not an abstract consensus.

tomato GAME4 landmarks (1-based residue numbering, matching pocket_residues.tsv):
  heme-binding  Cys435  decapeptide 'FSMGPKSCPG' (res 428-437; FxxGxRxCxG scaffold; CYP72 R->K)
  K-helix ExxR  'ETLR' res 358-361
  I-helix       canonical (A/G)GxxT is ABSENT in GAME4 and all CYP72A-clan members here;
                the I-helix oxygen-groove region (res 294-303) is reported by alignment position.

Writes: results/game4_paralogs/motif_check.tsv
"""
import os, re
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from Bio.Seq import Seq

OUT = "results/game4_paralogs"
TOM = "SlGAME4_Solyc12g006460"
TOM_LEN = 487

def read_fasta(path):
    d, name, seq = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name: d[name] = "".join(seq)
            name = line[1:].split()[0]; seq = []
        else: seq.append(line.strip())
    if name: d[name] = "".join(seq)
    return d

aln = read_fasta(f"{OUT}/game4_set.aln.faa")
L = len(next(iter(aln.values())))
ref_aln = aln[TOM]
# map ungapped ref residue index -> alignment column
col_of = [c for c, ch in enumerate(ref_aln) if ch != "-"]

def cols_for_ref_span(start, end):          # ref residues [start,end) -> alignment columns
    return [col_of[i] for i in range(start, end)]

def read_copy(label, cols):
    return "".join(aln[label][c] for c in cols)

# ---- motif reference spans on GAME4 (0-based) ----
HEME = (427, 437)   # FSMGPKSCPG (Cys at ref 434)
KHELIX = (357, 361) # ETLR
IHELIX = (293, 303) # I-helix oxygen-groove region incl. AGFE@296 (non-canonical, no Thr)

ref_heme = aln[TOM].replace("-", "")[HEME[0]:HEME[1]]
ref_kh   = aln[TOM].replace("-", "")[KHELIX[0]:KHELIX[1]]
ref_ih   = aln[TOM].replace("-", "")[IHELIX[0]:IHELIX[1]]

heme_cols = cols_for_ref_span(*HEME)
kh_cols   = cols_for_ref_span(*KHELIX)
ih_cols   = cols_for_ref_span(*IHELIX)

# "intact" rules (judged against the canonical P450 requirements):
#   heme  : Phe at pos0, Gly at pos3, invariant Cys at pos7, Gly at pos9 (R/K tolerated at pos5)
#   K-helix: matches E..R
#   I-helix: matches GAME4-clade pattern (CYP72A non-canonical); flagged as reference-relative
def heme_intact(s):
    s = s.replace("-", "")
    return len(s) == 10 and s[0] == "F" and s[3] == "G" and s[7] == "C" and s[9] == "G"
def kh_intact(s):
    s = s.replace("-", "")
    return bool(re.fullmatch(r"E..R", s))
def ih_same_as_ref(s):
    return s.replace("-", "") == ref_ih

# ---- integrity (CDS) ----
CDS_SOURCES = {
    "Saet_chr10_Solaet3_10g021600": ("data/genomes/aethiopicum/Saethiopicum_cds.fasta", "Solaet3_10g021600.1"),
    "Saet_chr8_Solaet3_08g005700":  ("data/genomes/aethiopicum/Saethiopicum_cds.fasta", "Solaet3_08g005700.1"),
    "Sang_chr10_Solang8_10g021550": ("data/genomes/anguivi/Sanguivi_cds.fasta", "Solang8_10g021550.1"),
    "Sang_chr8_Solang8_08g006260":  ("data/genomes/anguivi/Sanguivi_cds.fasta", "Solang8_08g006260.1"),
    "Smac_chr10_Solmac3_10g020950": ("data/genomes/macrocarpon/Smacrocarpon_cds.fasta", "Solmac3_10g020950.1"),
    "Smac_chr8_Solmac3_08g005930":  ("data/genomes/macrocarpon/Smacrocarpon_cds.fasta", "Solmac3_08g005930.1"),
    "SlGAME4_Solyc12g006460":       ("results/game4_identity/refs/tomato_GAME4.cds.fna", "NP_001352903.1"),
}
cache = {}
def get_cds(path, gid):
    if path not in cache: cache[path] = read_fasta(path)
    for k, v in cache[path].items():
        if gid in k: return v
    raise KeyError(gid)

def integrity(path, gid):
    nt = get_cds(path, gid).upper().replace("U", "T")
    mod3 = len(nt) % 3
    aa = str(Seq(nt[:len(nt)-mod3]).translate(table=1))
    term = aa.endswith("*")
    core = aa[:-1] if term else aa
    return dict(cds_nt=len(nt), mod3=mod3, prot_len=len(core.replace("*","")),
                internal_stops=core.count("*"), terminal_stop=term)

ORDER = ["SlGAME4_Solyc12g006460",
         "Saet_chr10_Solaet3_10g021600", "Saet_chr8_Solaet3_08g005700",
         "Sang_chr10_Solang8_10g021550", "Sang_chr8_Solang8_08g006260",
         "Smac_chr10_Solmac3_10g020950", "Smac_chr8_Solmac3_08g005930"]

with open(f"{OUT}/motif_check.tsv", "w") as f:
    f.write("# motif reference (tomato GAME4, 1-based numbering = pocket_residues.tsv): "
            "heme=FSMGPKSCPG (res 428-437, Cys435, FxxGxRxCxG with CYP72 R->K); "
            "K-helix ExxR=ETLR (res 358-361); I-helix region=AGFE (res 297-300) "
            "(canonical (A/G)GxxT ABSENT in GAME4-clade/CYP72A).\n")
    f.write("# heme_intact: F,G(+3),C(+7),G(+9) present. kh_intact: matches E..R. ihelix_same_as_GAME4: residues equal to GAME4.\n")
    f.write("label\tcds_nt\tcds_mod3\tprot_len\tlen_vs_GAME4\tinternal_stops\tterminal_stop"
            "\theme_residues\theme_intact\tkhelix_residues\tkhelix_intact\tihelix_residues\tihelix_same_as_GAME4\n")
    for lab in ORDER:
        heme = read_copy(lab, heme_cols); kh = read_copy(lab, kh_cols); ih = read_copy(lab, ih_cols)
        if lab in CDS_SOURCES:
            ig = integrity(*CDS_SOURCES[lab])
            cds_nt, mod3, pl, ist, term = ig["cds_nt"], ig["mod3"], ig["prot_len"], ig["internal_stops"], ig["terminal_stop"]
        else:
            cds_nt = mod3 = ist = ""; pl = len(aln[lab].replace("-","")); term = ""
        f.write(f"{lab}\t{cds_nt}\t{mod3}\t{pl}\t{pl-TOM_LEN}\t{ist}\t{term}"
                f"\t{heme}\t{heme_intact(heme)}\t{kh}\t{kh_intact(kh)}\t{ih}\t{ih_same_as_ref(ih)}\n")

print("Wrote motif_check.tsv\nref heme=", ref_heme, " kh=", ref_kh, " ih=", ref_ih)
os.system(f"column -t -s$'\\t' {OUT}/motif_check.tsv | grep -v '^#'")
