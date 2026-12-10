#!/usr/bin/env python3
"""GAME4 paralog residue comparison -- step 4: active-site pocket.

The AlphaFold tomato GAME4 model (AF-A0A3Q7J325-F1 v6) has no heme. We superpose the
plant P450 crystal 6A15 (CYP90B1, Arabidopsis thaliana, X-ray 1.79 A, bound HEM) onto
the GAME4 model by its conserved P450 core (CA atoms of aligned residues), transfer the
crystal HEM into the GAME4 coordinate frame, and define pocket residues as GAME4 residues
with ANY atom within 5.0 A of ANY heme atom. Each pocket residue is mapped to its column
in the MAFFT alignment.

Writes: results/game4_paralogs/pocket_residues.tsv  and  _work/GAME4_with_heme.pdb
"""
import os, warnings
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.Align import PairwiseAligner, substitution_matrices
warnings.filterwarnings("ignore")

OUT = "results/game4_paralogs"; W = f"{OUT}/_work"
CUTOFF = 5.0
AA3 = {  # 3->1
 'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H',
 'ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W',
 'TYR':'Y','VAL':'V'}

p = PDBParser(QUIET=True)
game4 = p.get_structure("g4", f"{W}/AF-A0A3Q7J325-F1-v6.pdb")[0]["A"]
cryst = p.get_structure("6a15", f"{W}/6A15.pdb")[0]["A"]

def chain_res(chain):
    res = [r for r in chain if r.id[0] == " " and r.resname in AA3 and "CA" in r]
    seq = "".join(AA3[r.resname] for r in res)
    return res, seq

g4_res, g4_seq = chain_res(game4)
cr_res, cr_seq = chain_res(cryst)

# pairwise global alignment GAME4 vs 6A15 (BLOSUM62) to match CA atoms
aligner = PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = -11; aligner.extend_gap_score = -1
aln = aligner.align(g4_seq, cr_seq)[0]
gi = ci = 0
fixed, moving = [], []   # fixed = GAME4 CA, moving = 6A15 CA
a_g, a_c = aln[0], aln[1]
for xg, xc in zip(a_g, a_c):
    if xg != "-" and xc != "-":
        fixed.append(g4_res[gi]["CA"]); moving.append(cr_res[ci]["CA"])
    if xg != "-": gi += 1
    if xc != "-": ci += 1
print(f"GAME4 {len(g4_seq)} aa, 6A15 {len(cr_seq)} aa; matched CA pairs: {len(fixed)}")

sup = Superimposer()
sup.set_atoms(fixed, moving)                 # rotates 6A15 (moving) onto GAME4 (fixed)
print(f"superposition RMSD over {len(fixed)} CA: {sup.rms:.2f} A")

# transfer HEM atoms into GAME4 frame
rot, tran = sup.rotran
hem_atoms = [a for r in cryst if r.resname == "HEM" for a in r]
hem_xyz = np.array([a.coord for a in hem_atoms]) @ rot + tran
print(f"HEM atoms transferred: {len(hem_xyz)}")

# write a combined PDB (GAME4 + transferred heme) for the figure
from Bio.PDB import PDBIO, StructureBuilder
io_lines = open(f"{W}/AF-A0A3Q7J325-F1-v6.pdb").read().splitlines()
with open(f"{W}/GAME4_with_heme.pdb", "w") as out:
    for l in io_lines:
        if l.startswith(("ATOM", "TER", "HEADER")): out.write(l + "\n")
    for i, (a, xyz) in enumerate(zip(hem_atoms, hem_xyz), 1):
        nm = a.get_name()
        out.write(f"HETATM{i:5d} {nm:<4s}HEM Z 500    "
                  f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {a.element:>2s}\n")
    out.write("END\n")

# pocket residues: GAME4 residue with any atom within CUTOFF of any heme atom
pocket = []
for r in g4_res:
    mind = min(np.linalg.norm(np.array(at.coord) - hem_xyz, axis=1).min() for at in r)
    if mind <= CUTOFF:
        pocket.append((r.id[1], AA3[r.resname], round(float(mind), 2)))
pocket.sort()
print(f"pocket residues (<= {CUTOFF} A of heme): {len(pocket)}")

# map GAME4 residue index -> MAFFT alignment column
def read_fasta(path):
    d, n, s = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if n: d[n] = "".join(s)
            n = line[1:].split()[0]; s = []
        else: s.append(line.strip())
    if n: d[n] = "".join(s)
    return d
ALN = read_fasta(f"{OUT}/game4_set.aln.faa")
TOM = "SlGAME4_Solyc12g006460"
col_of = [c for c, ch in enumerate(ALN[TOM]) if ch != "-"]   # ungapped resi(0-based) -> column

with open(f"{OUT}/pocket_residues.tsv", "w") as f:
    f.write("# Pocket = tomato GAME4 (AF-A0A3Q7J325 v6) residues with any atom <=5.0 A of heme,\n")
    f.write("# heme placed by superposing plant P450 crystal 6A15 (CYP90B1, A. thaliana, 1.79 A). "
            f"superposition CA-RMSD={sup.rms:.2f} A over {len(fixed)} residues.\n")
    f.write("game4_resnum\tgame4_aa\tmin_dist_to_heme\talignment_column\t"
            "chr10_aa(Saet_10g021600)\tchr8_aa(Saet_08g005700)\n")
    for resnum, aa, d in pocket:
        col = col_of[resnum - 1]            # resnum is 1-based (author numbering matches seq here)
        c10 = ALN["Saet_chr10_Solaet3_10g021600"][col]
        c8  = ALN["Saet_chr8_Solaet3_08g005700"][col]
        f.write(f"{resnum}\t{aa}\t{d}\t{col}\t{c10}\t{c8}\n")
print("Wrote pocket_residues.tsv")
