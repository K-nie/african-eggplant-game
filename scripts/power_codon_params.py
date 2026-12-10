#!/usr/bin/env python3
"""Job 4a, step 1: extract per-family simulation parameters from the REAL per-family RELAX fits
(Table 6 runs): topology, MG94xREV branch lengths, Reference-set background omega, nucleotide GTR
exchangeabilities, 61-codon equilibrium frequencies and the real codon count.
Sources: results/game_selection/_pathway/<FAM>/<FAM>.RELAX.json (+ .tree.nwk, .relax.nwk);
GAME7 = corrected 3-taxon rerun (_pathway/GAME7_rerun_tomato3taxon/relax.json, game7_main.nwk).
Writes results/power_analysis/family_params.json"""
import json, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
P = ROOT / "results/game_selection/_pathway"
FAMS = ["GAME1","GAME2","GAME4","GAME6","GAME7","GAME11","GAME18","SGT1","SGT2","SGT3"]
GTR_KEYS = {("A","C"):"Substitution rate from nucleotide A to nucleotide C",
            ("A","G"):"Substitution rate from nucleotide A to nucleotide G",
            ("A","T"):"Substitution rate from nucleotide A to nucleotide T",
            ("C","G"):"Substitution rate from nucleotide C to nucleotide G",
            ("C","T"):"Substitution rate from nucleotide C to nucleotide T",
            ("G","T"):"Substitution rate from nucleotide G to nucleotide T"}
out = {}
for f in FAMS:
    if f == "GAME7":
        d = json.load(open(P/"GAME7_rerun_tomato3taxon/relax.json"))
        aln = P/"GAME7_rerun_tomato3taxon/ingroup.codon.fasta"
        relax_nwk = (P/"GAME7_rerun_tomato3taxon/game7_main.nwk").read_text().strip()
        busted_nwk = relax_nwk.replace("{Test}", "")
    else:
        d = json.load(open(P/f/f"{f}.RELAX.json"))
        aln = P/f/f"{f}.codon.fasta"
        relax_nwk = (P/f/f"{f}.relax.nwk").read_text().strip()
        busted_nwk = (P/f/f"{f}.tree.nwk").read_text().strip()
    mg = d["fits"]["MG94xREV with separate rates for branch sets"]
    rd = mg["Rate Distributions"]
    w_ref = rd["non-synonymous/synonymous rate ratio for *Reference*"][0][0]
    w_test = rd["non-synonymous/synonymous rate ratio for *Test*"][0][0]
    gtr = d["fits"]["Nucleotide GTR"]["Rate Distributions"]
    ba = d["branch attributes"]["0"]
    bl = {b: v["MG94xREV with separate rates for branch sets"] for b, v in ba.items()}
    out[f] = dict(n_codons=d["input"]["number of sites"], n_seq=d["input"]["number of sequences"],
                  omega_reference=w_ref, omega_test=w_test,
                  gtr={f"{a}{b}": gtr[k] for (a, b), k in GTR_KEYS.items()},
                  codon_freqs=[x[0] for x in mg["Equilibrium frequencies"]],
                  branch_lengths=bl, relax_tree=relax_nwk, busted_tree=busted_nwk,
                  real_relax_p=d["test results"]["p-value"], real_relax_k=d["test results"]["relaxation or intensification parameter"],
                  source=str(aln.relative_to(ROOT)))
json.dump(out, open(ROOT/"results/power_analysis/family_params.json","w"), indent=1)
for f,v in out.items():
    print(f"{f:7s} codons={v['n_codons']:4d} seqs={v['n_seq']} w_ref={v['omega_reference']:.3f} "
          + " ".join(f"{b}={l:.4f}" for b,l in v['branch_lengths'].items()) + f"  relaxtree={v['relax_tree']}")
