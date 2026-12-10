#!/usr/bin/env python
"""Paper 1 (item 19, v2) — structural mapping of verified GAME/SGT variants, REVISED per review.

Revisions over v1 (scripts/69 + the scratchpad 6A15/2C1Z pass):
  1. Distances are the MINIMUM HEAVY-ATOM distance (full side chain) from the variant residue
     to the superposed catalytic feature -- NOT Ca-Ca. Features:
       P450 (GAME4,6,7): heme iron (HEM FE) and cholesterol substrate (CLR), template 6A15.
       family-1 UGT (GAME1,2,18): UDP-sugar donor (U2F) and acceptor (KMP), template 2C1Z.
  2. Per-superposition RMSD and TM-score (TM-align via tmtools) reported for every model.
  3. GAME4 macrocarpon 'N336D' corrected to N337D (off-by-one vs the reference; reference has
     S335/S336/N337). It is the SAME residue as the within-species N337D (shared standing variation).
  4. SGT1/SGT2/SGT3 are UGT80-family STEROL 3-beta-glucosyltransferases (SlSGT1/2/3;
     Solyc06g007980 / Solyc09g061860 / Solyc04g071540; 624/624/670 aa), NOT family-1 solanidine
     UGTs. The 2C1Z (UGT71G1, family-1) template is the WRONG family for them, so their
     active-site distances are NOT interpretable -- flagged, excluded from the pocket summary.
  5. Summary counts DISTINCT residues per group and EXCLUDES positions with pLDDT < 50.

Templates are superposed template-onto-model (CA + sequence) with tmtools.tm_align; the returned
(u,t) is applied to the template ligand heavy atoms to bring them into the model frame. Substrate /
heme / donor / acceptor positions therefore carry the superposition error (report RMSD/TM-score);
the paper wording is 'within about N A of the modelled substrate/donor position', not 'in the pocket'.
NO ddG, NO docking, NO activity claims.

Outputs:
  results/tables/Table_P1_structural_variant_map.tsv       (per variant, revised)
  results/tables/Table_P1_structural_superposition_qc.tsv  (per model superposition QC)
"""
import numpy as np
from pathlib import Path
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from tmtools import tm_align

ROOT = Path(__file__).resolve().parents[1]
FOLD = ROOT / "results/source_data/leadenz/fold"
SP   = ROOT / "results/source_data/leadenz/struct/templates"   # tracked templates (RCSB 6A15, 2C1Z), 2026-11-14
T_P450 = SP / "6A15.pdb"   # CYP90B1 + HEM + cholesterol (CLR)
T_UGT  = SP / "2C1Z.pdb"   # UGT71G1 + UDP-2F-Glc (U2F) + kaempferol acceptor (KMP)
OUT  = ROOT / "results/tables/Table_P1_structural_variant_map.tsv"
QC   = ROOT / "results/tables/Table_P1_structural_superposition_qc.tsv"

MAXASA = {'A':129,'R':274,'N':195,'D':193,'C':167,'E':223,'Q':225,'G':104,'H':224,'I':197,
 'L':201,'K':236,'M':224,'F':240,'P':159,'S':155,'T':172,'W':285,'Y':263,'V':174}
AA3 = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLU':'E','GLN':'Q','GLY':'G','HIS':'H',
 'ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

P450   = {"GAME4","GAME6","GAME7"}
UGT1   = {"GAME1","GAME2","GAME18"}          # family-1 UGTs: 2C1Z is the right family
UGT80  = {"SGT1","SGT2","SGT3"}              # UGT80 sterol GTs: 2C1Z is the WRONG family

MODELS = {
 "GAME4":"GAME4_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb",
 "GAME6":"GAME6/GAME6_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb",
 "GAME7":"GAME7_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb",
 "GAME1":"GAME1_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb",
 "GAME2":"GAME2_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb",
 "GAME18":"GAME18/GAME18_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb",
 "SGT1":"SGT1/SGT1_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_5_seed_000.pdb",
 "SGT2":"SGT2/SGT2_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_5_seed_000.pdb",
 "SGT3":"SGT3/SGT3_aethiopicum_WT_relaxed_rank_001_alphafold2_ptm_model_5_seed_000.pdb",
 "GAME17": None,   # model not yet built (job 148520)
 "GAME11": None,   # 2-oxoglutarate dioxygenase: different enzyme class, reported unmapped
}

# verified variant set. GAME4 macro 'N336D' CORRECTED to N337D (off-by-one; = within-species residue).
VARIANTS = []
def add(gene, group, changes):
    for ch in changes:
        VARIANTS.append((gene, group, ch[0], int(ch[1:-1]), ch[-1]))
add("SGT2","within_species",["E306K","Q499R"])
add("GAME4","within_species",["I18M","N67D","A76P","S151F","Q209K","L220F","N337D"])
add("GAME7","within_species",["S121L","M187T"])
add("GAME18","within_species",["R19H","E21D","I23N"])
add("GAME4","segregating_organ",["Q209K","N337D"])
add("GAME4","macrocarpon_branch",["C13F","A76S","T94S","Y112S","H136R","P143S","L149F",
                                   "T171M","H182Y","D196G","V198I","L220F","N337D"])  # was N336D
add("GAME7","macrocarpon_branch",["K66R","S69Y","A136E","M187T"])  # V393I dropped: paralog artifact (old torvum outgroup Soltor1_07g022970 was a distant CYP72 paralog); GAME7 polarised with tomato (Solyc07g062510), 3-taxon ingroup, torvum has no GAME7 ortholog
add("GAME1","macrocarpon_branch",["P44T","T125S","A204G","P283R","E514S","C515H"])
add("GAME2","macrocarpon_branch",["L296V","P324S","G339D","N499D"])
add("GAME6","macrocarpon_branch",["G186D","M258I","N262D"])  # added: 3 mac-branch subs (aeth-ref; P450, 6A15 template) — matches Table 6 GAME6 mac=3
add("GAME18","macrocarpon_branch",["I110L","V151I","A188D","V305I","K423T"])  # V151I, V305I added for the settled 5-variant set (doc 35/37)
add("SGT1","macrocarpon_branch",["L154F"])
add("SGT3","macrocarpon_branch",["M59T","M133V","V195A"])

LIG = {"P450":("HEM","CLR"), "UGT":("U2F","KMP")}  # (feature A, feature B)
FEATLBL = {"P450":("heme_Fe","cholesterol"), "UGT":("UDP_sugar","acceptor")}


def parse_model(path):
    """Return dict res_num -> (aa, ca_coord, {atom->coord}, plddt) plus ordered CA list/seq."""
    s = PDBParser(QUIET=True).get_structure("m", path)
    chain = list(s[0].get_chains())[0]
    res = {}
    ca_coords, seq = [], []
    for r in chain:
        if r.id[0] != " " or "CA" not in r:
            continue
        aa = AA3.get(r.get_resname(), "X")
        atoms = {a.get_name(): a.coord for a in r if a.element != "H"}
        res[r.id[1]] = (aa, r["CA"].coord, atoms, r["CA"].get_bfactor())
        ca_coords.append(r["CA"].coord); seq.append(aa)
    # SASA
    ShrakeRupley().compute(s, level="R")
    rsa = {}
    for r in chain:
        if r.id[0] == " " and "CA" in r:
            aa = AA3.get(r.get_resname(), "X")
            rsa[r.id[1]] = r.sasa / MAXASA.get(aa, 200)
    return res, np.array(ca_coords, float), "".join(seq), rsa


def parse_template(path, lig_resns):
    """Return (ca_coords, seq) of the chain carrying the ligands, and ligand heavy-atom coords per resn."""
    s = PDBParser(QUIET=True).get_structure("t", path)
    model = s[0]
    # pick the chain that contains the ligands
    best = None
    for chain in model.get_chains():
        has = {r.get_resname() for r in chain if r.id[0] != " "}
        if any(l in has for l in lig_resns):
            best = chain; break
    if best is None:
        best = list(model.get_chains())[0]
    ca, seq = [], []
    for r in best:
        if r.id[0] == " " and "CA" in r:
            ca.append(r["CA"].coord); seq.append(AA3.get(r.get_resname(), "X"))
    ligs = {ln: [] for ln in lig_resns}
    for chain in model.get_chains():
        for r in chain:
            if r.get_resname() in lig_resns:
                for a in r:
                    if a.element != "H":
                        ligs[r.get_resname()].append((a.get_name(), a.coord))
    return np.array(ca, float), "".join(seq), ligs


def superpose_ligand(tmpl_ca, tmpl_seq, mdl_ca, mdl_seq, ligs):
    """TM-align template onto model; apply (u,t) to ligand coords -> model frame. Returns transformed
    ligand coords, rmsd, tm_norm_model, tm_norm_template."""
    r = tm_align(tmpl_ca, mdl_ca, tmpl_seq, mdl_seq)   # chain1=template onto chain2=model
    u, t = r.u, r.t
    out = {}
    for ln, atoms in ligs.items():
        if not atoms:
            out[ln] = (None, np.zeros((0, 3)))
            continue
        names = [a[0] for a in atoms]
        xyz = np.array([a[1] for a in atoms], float)
        xyz_m = xyz @ u.T + t
        out[ln] = (names, xyz_m)
    return out, float(r.rmsd), float(r.tm_norm_chain2), float(r.tm_norm_chain1)


def main():
    # load templates once
    t450_ca, t450_seq, t450_lig = parse_template(T_P450, LIG["P450"])
    tugt_ca, tugt_seq, tugt_lig = parse_template(T_UGT, LIG["UGT"])

    cache = {}   # gene -> (res, rsa, feat_coords dict, rmsd, tm_m, tm_t, cls, family_ok)
    qc_rows = []
    for gene, pdb in MODELS.items():
        if pdb is None:
            continue
        res, mdl_ca, mdl_seq, rsa = parse_model(FOLD / pdb)
        if gene in P450:
            cls, lig = "P450", t450_lig
            ligxf, rmsd, tm_m, tm_t = superpose_ligand(t450_ca, t450_seq, mdl_ca, mdl_seq, lig)
            family_ok = True
        else:
            cls, lig = "UGT", tugt_lig
            ligxf, rmsd, tm_m, tm_t = superpose_ligand(tugt_ca, tugt_seq, mdl_ca, mdl_seq, lig)
            family_ok = gene not in UGT80
        cache[gene] = (res, rsa, ligxf, rmsd, tm_m, tm_t, cls, family_ok)
        enzclass = "P450" if gene in P450 else ("UGT80_sterol_GT" if gene in UGT80 else "UGT_family1")
        qc_rows.append((gene, enzclass, "6A15" if cls=="P450" else "2C1Z",
                        f"{rmsd:.2f}", f"{tm_m:.3f}", f"{tm_t:.3f}", len(mdl_seq),
                        "appropriate" if family_ok else "WRONG_FAMILY(UGT80 vs family-1 template)"))

    def feat_min(res_atoms, feat_coords, fe_only=False):
        """min heavy-atom distance from a residue's atoms to a feature's atoms."""
        names, xyz = feat_coords
        if names is None or len(xyz) == 0:
            return float("nan")
        if fe_only:
            idx = [i for i, n in enumerate(names) if n == "FE"]
            xyz = xyz[idx] if idx else xyz
        ra = np.array(list(res_atoms.values()), float)
        d = np.sqrt(((ra[:, None, :] - xyz[None, :, :]) ** 2).sum(-1))
        return float(d.min())

    rows = []
    for gene, group, wt, pos, mt in VARIANTS:
        if MODELS.get(gene) is None:
            rows.append([gene, group, f"{wt}{pos}{mt}", "GAME17/GAME11", "", "", "", "", "", "", "", "",
                         "NO MODEL", "model pending" if gene=="GAME17" else "dioxygenase, different class"])
            continue
        res, rsa, ligxf, rmsd, tm_m, tm_t, cls, family_ok = cache[gene]
        if pos not in res:
            rows.append([gene, group, f"{wt}{pos}{mt}", cls, "", "", "", "", "", "", "", "",
                         "pos out of model", ""])
            continue
        aa, ca, atoms, pl = res[pos]
        rsa_v = rsa.get(pos, float("nan"))
        a, b = LIG[cls]
        if cls == "P450":
            d_sub = feat_min(atoms, ligxf["CLR"])          # substrate (cholesterol)
            d_fe  = feat_min(atoms, ligxf["HEM"], fe_only=True)  # heme iron
            dA, dB = d_sub, d_fe
            la, lb = "cholesterol", "heme_Fe"
        else:
            d_don = feat_min(atoms, ligxf["U2F"])          # UDP-sugar donor
            d_acc = feat_min(atoms, ligxf["KMP"])          # acceptor
            dA, dB = d_don, d_acc
            la, lb = "UDP_sugar", "acceptor"
        nearest = np.nanmin([dA, dB])
        enzclass = "P450" if gene in P450 else ("UGT80_sterol_GT" if gene in UGT80 else "UGT_family1")
        plok = "Y" if pl >= 50 else "N"
        if not family_ok:
            call = "not_interpretable(wrong-family template)"
        elif pl < 50:
            call = f"excluded(pLDDT<50) [{nearest:.1f}A]"
        elif nearest < 6:
            call = "in-core(<6A)"
        elif nearest <= 10:
            call = "near(6-10A)"
        else:
            call = "away(>10A)"
        exposure = "surf" if rsa_v > 0.25 else "bur"
        note = ""
        if gene == "GAME4" and pos == 337 and group == "macrocarpon_branch":
            note = "corrected from N336D (off-by-one); same residue as within-species N337D (shared standing var.)"
        if gene == "GAME4" and pos in (220, 337) and group != "macrocarpon_branch":
            note = "derived allele also on macrocarpon branch -> shared standing variation (see Table_P1_game4_shared_sites)"
        rows.append([gene, group, f"{wt}{pos}{mt}", enzclass,
                     f"{rmsd:.2f}", f"{tm_m:.3f}", f"{dA:.1f}", f"{dB:.1f}", la, lb,
                     f"{rsa_v:.2f}", exposure, f"{pl:.0f}", plok, call, note])

    with OUT.open("w") as fh:
        fh.write("# Structural mapping v2 (item 19, revised). Min HEAVY-ATOM distance (side chain incl.) to superposed features.\n")
        fh.write("# P450 features: cholesterol (CLR) + heme Fe, template 6A15 (CYP90B1). UGT features: UDP-sugar (U2F) + acceptor (KMP), template 2C1Z (UGT71G1).\n")
        fh.write("# Feature positions are superposed (carry RMSD; see superposition_qc) -> distances approximate to a few A. 'in-core' = <6A of substrate/donor. No ddG/docking.\n")
        fh.write("# SGT1/SGT2/SGT3 = UGT80 sterol 3-beta-GTs: 2C1Z is the WRONG family -> distances NOT interpretable.\n")
        fh.write("\t".join(["gene","group","variant","enzyme_class","super_rmsd_A","super_tmscore_model",
                            "d_substrate/donor_A","d_heme/acceptor_A","featA","featB",
                            "RSA","exposure","pLDDT","pLDDT>=50","call","note"]) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    with QC.open("w") as fh:
        fh.write("# Per-model template superposition QC (TM-align via tmtools). tmscore_model normalised by the model length.\n")
        fh.write("\t".join(["gene","enzyme_class","template","rmsd_A","tmscore_model","tmscore_template","model_len","family_fit"]) + "\n")
        for r in qc_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    # ---- console summary ----
    print("=== superposition QC ===")
    print(f"{'gene':7s} {'class':16s} {'tmpl':5s} {'rmsd':>5s} {'tm_m':>5s} {'fit'}")
    for r in qc_rows:
        print(f"{r[0]:7s} {r[1]:16s} {r[2]:5s} {r[3]:>5s} {r[4]:>5s} {r[7]}")

    print("\n=== per-variant (interpretable only; heavy-atom distances) ===")
    print(f"{'gene':6s} {'group':16s} {'var':7s} {'dA':>5s} {'dB':>5s} {'RSA':>4s} {'exp':3s} {'pL':>3s} {'call'}")
    near_list, incore = [], []
    seen = {}   # (group) -> set of (gene,pos) distinct residues, pLDDT>=50, interpretable
    for r in rows:
        gene, group, var, enz = r[0], r[1], r[2], r[3]
        if len(r) < 15 or r[3] in ("GAME17/GAME11",):
            continue
        call = r[14]
        if "not_interpretable" in call or "excluded" in call or "NO MODEL" in call or "out of model" in call:
            pass
        else:
            pos = int(var[1:-1])
            seen.setdefault(group, set()).add((gene, pos))
            if call.startswith("near"):
                near_list.append((gene, group, var, r[6], r[7], r[8], r[9]))
            if call.startswith("in-core"):
                incore.append((gene, group, var, r[6], r[7]))
        print(f"{gene:6s} {group:16s} {var:7s} {r[6]:>5s} {r[7]:>5s} {r[10]:>4s} {r[11]:3s} {r[12]:>3s} {call}")

    print("\n=== DISTINCT-residue counts per group (pLDDT>=50, interpretable only) ===")
    for group in ("within_species","segregating_organ","macrocarpon_branch"):
        s = seen.get(group, set())
        print(f"  {group:20s}: {len(s)} distinct residues  {sorted(s)}")
    print(f"\n  in-core (<6A substrate/donor): {len(incore)}  {incore}")
    print(f"  near (6-10A): {len(near_list)}")
    for n in near_list:
        print(f"     {n[0]} {n[2]} ({n[1]}): {n[5]}={n[3]}A  {n[6]}={n[4]}A")
    print(f"\nwrote {OUT.name} and {QC.name}")


if __name__ == "__main__":
    main()
