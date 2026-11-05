#!/usr/bin/env python
"""Paper 1 (item 19) — structural mapping of the verified GAME/SGT coding variants.

Descriptive only. Asks where the (little) amino-acid variation falls on the AlphaFold models:
surface vs buried, inside/near a functional motif, and distance to the active-site landmark.
NO ddG, NO docking, NO activity claims. Every model is the verified ortholog (GAME4 =
Solaet3_10g021600, chr10, confirmed 482-aa sequence match).

Functional-site landmark per class:
  P450 (GAME4, GAME6, GAME7): the heme-ligating cysteine in the F..G..{C}.G motif (proximal heme).
  UGT (GAME1, GAME2, GAME17, GAME18, SGT1, SGT2, SGT3): the PSPG sugar-donor box (C-terminal ~44 aa).
Measures: relative solvent accessibility (Shrake-Rupley SASA / Tien 2013 max-ASA; surface if RSA>0.25),
per-residue pLDDT (model B-factor), CA-CA distance to the landmark residue(s).

Outputs:
  results/tables/Table_P1_structural_variant_map.tsv   one row per variant
"""
import re, glob, csv
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

ROOT = Path(__file__).resolve().parents[1]
FOLD = ROOT / "results/source_data/leadenz/fold"
OUT = ROOT / "results/tables/Table_P1_structural_variant_map.tsv"

MAXASA = {  # Tien et al. 2013 theoretical
 'A':129,'R':274,'N':195,'D':193,'C':167,'E':223,'Q':225,'G':104,'H':224,'I':197,
 'L':201,'K':236,'M':224,'F':240,'P':159,'S':155,'T':172,'W':285,'Y':263,'V':174}
AA3 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLU':'E','GLN':'Q','GLY':'G','HIS':'H',
 'ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

P450 = {"GAME4", "GAME6", "GAME7"}
MODELS = {
 "GAME4": "GAME4_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb",
 "GAME6": "GAME6/GAME6_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb",
 "GAME7": "GAME7_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb",
 "GAME1": "GAME1_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb",
 "GAME2": "GAME2_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb",
 "GAME17": None,  # no model built in the leadenz set; handled if present
 "GAME18": "GAME18/GAME18_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb",
 "SGT1": "SGT1/SGT1_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_5_seed_000.pdb",
 "SGT2": "SGT2/SGT2_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_5_seed_000.pdb",
 "SGT3": "SGT3/SGT3_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_5_seed_000.pdb",
}

# Verified variant set (grouped). residue positions are 1-based on the aethiopicum protein.
VARIANTS = []
def add(gene, group, changes):
    for ch in changes:
        m = re.match(r"([A-Z])(\d+)([A-Z])", ch)
        VARIANTS.append((gene, group, int(m.group(2)), m.group(1), m.group(3)))
add("SGT2", "within_species", ["E306K", "Q499R"])            # also the aethiopicum-branch change (306)
add("GAME4", "within_species", ["I18M","N67D","A76P","S151F","Q209K","L220F","N337D"])
add("GAME7", "within_species", ["S121L","M187T"])
add("GAME18", "within_species", ["R19H","E21D","I23N"])
add("GAME4", "segregating_organ", ["Q209K","N337D"])          # residues 209,337 from organ contrast
add("GAME4", "macrocarpon_branch", ["C13F","A76S","T94S","Y112S","H136R","P143S","L149F",
                                     "T171M","H182Y","D196G","V198I","L220F","N336D"])


def load_model(path):
    p = PDBParser(QUIET=True)
    s = p.get_structure("m", path)
    model = s[0]; chain = list(model.get_chains())[0]
    seq = {}; plddt = {}; ca = {}
    for res in chain:
        if res.id[0] != " ":
            continue
        rn = res.id[1]
        if "CA" not in res:
            continue
        seq[rn] = AA3.get(res.get_resname(), "X")
        plddt[rn] = res["CA"].get_bfactor()
        ca[rn] = res["CA"].coord
    ShrakeRupley().compute(s, level="R")
    rsa = {}
    for res in chain:
        if res.id[0] != " " or "CA" not in res:
            continue
        aa = AA3.get(res.get_resname(), "X")
        rsa[res.id[1]] = res.sasa / MAXASA.get(aa, 200)
    return seq, plddt, ca, rsa


def find_landmark(gene, seq):
    """Return (name, list of residue numbers) of the active-site landmark."""
    s = "".join(seq[i] for i in sorted(seq))
    off = sorted(seq)[0]
    if gene in P450:
        # heme-ligating Cys: F..G..C.G motif, cysteine in the C-terminal third
        for m in re.finditer(r"F..G[A-Z]{1,4}C.G", s):
            cpos = m.start() + m.group().index("C") + off
            if cpos > len(s) * 0.55:
                return ("heme-Cys", [cpos])
        # fallback: the conserved Cys nearest the canonical ~pos 440 region
        cys = [i for i in sorted(seq) if seq[i] == "C" and i > len(s) * 0.7]
        return ("heme-Cys(fallback)", cys[:1] if cys else [])
    # UGT: PSPG box ~44 aa near C-terminus; anchor on the W-x-x-Q and the terminal SGG..T
    m = re.search(r"W[A-Z]PQ[A-Z]{2}[VIL]", s)
    if m:
        start = m.start() + off
        return ("PSPG-box", list(range(start, min(start + 44, max(seq) + 1))))
    # fallback: last 44 residues
    last = sorted(seq)[-44:]
    return ("PSPG(fallback)", last)


def main():
    rows = []
    cache = {}
    for gene, group, pos, wt, mt in VARIANTS:
        pdb = MODELS.get(gene)
        if not pdb:
            rows.append((gene, group, f"{wt}{pos}{mt}", "NO MODEL", "", "", "", "", ""))
            continue
        if gene not in cache:
            cache[gene] = load_model(FOLD / pdb)
        seq, plddt, ca, rsa = cache[gene]
        lname, lres = find_landmark(gene, seq)
        if pos not in seq:
            rows.append((gene, group, f"{wt}{pos}{mt}", "pos out of model", "", "", "", lname, ""))
            continue
        obs = seq[pos]
        rsa_v = rsa.get(pos, float("nan"))
        pl = plddt.get(pos, float("nan"))
        if lres:
            d = min(np.linalg.norm(ca[pos] - ca[r]) for r in lres if r in ca)
        else:
            d = float("nan")
        inmotif = any(abs(pos - r) <= 5 for r in lres) if lres else False
        exposure = "surface" if rsa_v > 0.25 else "buried"
        rows.append((gene, group, f"{wt}{pos}{mt}", f"ref_in_model={obs}",
                     f"{rsa_v:.2f}", exposure, f"{pl:.0f}",
                     f"{lname}:{d:.1f}A" if d == d else lname,
                     "IN-MOTIF(<=5)" if inmotif else ("near(<10A)" if d == d and d < 10 else "away")))
    with OUT.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["# Structural mapping of verified GAME/SGT variants onto AlphaFold models (descriptive; item 19).",])
        w.writerow(["# RSA: Shrake-Rupley/Tien2013, surface>0.25. dist = CA-CA to active-site landmark. No ddG/docking.",])
        w.writerow(["gene","group","variant","check","RSA","exposure","pLDDT","dist_to_active_site","call"])
        for r in rows:
            w.writerow(r)
    # summary
    print(f"{'gene':7s} {'group':18s} {'variant':8s} {'RSA':>5s} {'exp':7s} {'pLDDT':>5s} {'dist':>14s} {'call':14s}")
    for r in rows:
        print(f"{r[0]:7s} {r[1]:18s} {r[2]:8s} {r[4]:>5s} {r[5]:7s} {r[6]:>5s} {str(r[7]):>14s} {r[8]:14s}")
    # counts
    inm = sum(1 for r in rows if r[8] == "IN-MOTIF(<=5)")
    near = sum(1 for r in rows if r[8] == "near(<10A)")
    away = sum(1 for r in rows if r[8] == "away")
    surf = sum(1 for r in rows if r[5] == "surface")
    print(f"\nSUMMARY ({len(rows)} variants): surface={surf}, in-motif={inm}, near(<10A)={near}, away={away}")
    print(f"wrote {OUT.name}")


if __name__ == "__main__":
    main()
