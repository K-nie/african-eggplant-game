#!/usr/bin/env python
"""Paper 1 (reviewer follow-up) — resolve the GAME4 variant-numbering offset and read the
shared-site residues across taxa.

Context: the structural variant table listed GAME4 positions that recur across the
within-species (Gilo PI441895) and S. macrocarpon-branch sets: A76S/A76P, L220F/L220F,
N336D/N337D. The last pair (same N->D, one residue apart) flagged a possible numbering
offset between the two sets. Direct check against the aethiopicum reference protein
(Solaet3_10g021600, = AlphaFold model, 482 aa) shows:
    - every within-species WT letter matches the reference at its stated position;
    - every macrocarpon WT letter matches EXCEPT N336D: reference has S336, N337
      (a 335-S/336-S double serine then 337-N), so the macrocarpon call is an off-by-one
      and is really N337D -- the same residue as the within-species N337D.
So after renumbering on the single reference, positions 76, 220 and 337 are the same residues
in both sets. This script reads those (and the full macro set) across the chr10 GAME4
orthologs of aeth / anguivi / macrocarpon, the tomato + potato GAME4 references, and the
S. torvum chr8 paralog (torvum has NO chr10 GAME4), to report the ancestral/derived states.

Inputs : results/game4_identity/og0000319.faa   (OG members; chr10 copies + torvum chr8 paralog)
         results/game4_identity/refs/tomato_GAME4.faa  (NP_001352903.1)
         results/game4_identity/refs/potato_GAME4.faa  (XP_006351981.1)
Method : MAFFT L-INS-i (--maxiterate 1000 --localpair) on the orthologs + 2 refs + torvum paralog,
         map aethiopicum reference positions to alignment columns, read each taxon's residue.
Output : results/tables/Table_P1_game4_shared_sites.tsv
"""
import subprocess, tempfile, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OG   = ROOT / "results/game4_identity/og0000319.faa"
TOM  = ROOT / "results/game4_identity/refs/tomato_GAME4.faa"
POT  = ROOT / "results/game4_identity/refs/potato_GAME4.faa"
OUT  = ROOT / "results/tables/Table_P1_game4_shared_sites.tsv"
MAFFT = "mafft"

# which OG members are the chr10 (true GAME4) orthologs, plus the torvum chr8 paralog
WANT = {
    "aet_Solaet3_10g021600.1": "aethiopicum(chr10,GAME4,ref)",
    "ang_Solang8_10g021550.1": "anguivi(chr10,GAME4)",
    "mac_Solmac3_10g020950.1": "macrocarpon(chr10,GAME4)",
    "tor_Soltor1_08g005850.1": "torvum(chr8 paralog; NO chr10 GAME4)",
}
REF = "aet_Solaet3_10g021600.1"

# aethiopicum-reference positions to read out
# the three shared-concern sites + the full macrocarpon-branch set, renumbered on the reference
SITES = {
    76:  "76  (macro A->S / Gilo A->P : same variable site, different derived alleles)",
    220: "220 (L->F in BOTH macro and Gilo : same derived allele)",
    337: "337 (N->D in BOTH; macro was mislabelled 336 -> off-by-one)",
    13:  "13  (macro C->F)", 94: "94 (macro T->S)", 112: "112 (macro Y->S)",
    136: "136 (macro H->R)", 143: "143 (macro P->S)", 149: "149 (macro L->F)",
    171: "171 (macro T->M)", 182: "182 (macro H->Y)", 196: "196 (macro D->G)", 198: "198 (macro V->I)",
}


def read_faa(path):
    d, name = {}, None
    for ln in Path(path).read_text().splitlines():
        if ln.startswith(">"):
            name = ln[1:].split()[0]; d[name] = []
        elif name:
            d[name].append(ln.strip())
    return {k: "".join(v) for k, v in d.items()}


def main():
    og = read_faa(OG)
    tom = read_faa(TOM); pot = read_faa(POT)
    seqs = {}
    for acc, lab in WANT.items():
        if acc not in og:
            sys.exit(f"missing {acc} in {OG}")
        seqs[lab] = og[acc]
    seqs["tomato(NP_001352903)"] = list(tom.values())[0]
    seqs["potato(XP_006351981)"] = list(pot.values())[0]

    # write, align with MAFFT L-INS-i
    with tempfile.NamedTemporaryFile("w", suffix=".faa", delete=False) as tf:
        for lab, s in seqs.items():
            tf.write(f">{lab.replace(' ','_')}\n{s}\n")
        inp = tf.name
    aln_txt = subprocess.run([MAFFT, "--maxiterate", "1000", "--localpair", "--quiet", inp],
                             capture_output=True, text=True, check=True).stdout
    aln = {}
    name = None
    for ln in aln_txt.splitlines():
        if ln.startswith(">"):
            name = ln[1:].strip(); aln[name] = []
        elif name:
            aln[name].append(ln.strip())
    aln = {k: "".join(v) for k, v in aln.items()}

    reflab = WANT[REF].replace(" ", "_")
    refaln = aln[reflab]
    # map reference residue number -> alignment column
    col_of = {}
    rn = 0
    for c, ch in enumerate(refaln):
        if ch != "-":
            rn += 1
            col_of[rn] = c

    labels = [WANT[REF].replace(" ", "_"),
              WANT["ang_Solang8_10g021550.1"].replace(" ", "_"),
              WANT["mac_Solmac3_10g020950.1"].replace(" ", "_"),
              "tomato(NP_001352903)", "potato(XP_006351981)",
              WANT["tor_Soltor1_08g005850.1"].replace(" ", "_")]

    rows = []
    for pos in sorted(SITES):
        c = col_of.get(pos)
        rec = {"ref_pos": pos, "desc": SITES[pos]}
        for lab in labels:
            rec[lab] = aln[lab][c] if c is not None else "?"
        rows.append(rec)

    with OUT.open("w") as fh:
        fh.write("# GAME4 (chr10 Solaet3_10g021600) shared-site readout across taxa; reference-renumbered.\n")
        fh.write("# aethiopicum reference = AlphaFold model; MAFFT L-INS-i alignment of chr10 orthologs + tomato/potato GAME4 + torvum chr8 paralog.\n")
        fh.write("# '-' = gap (residue absent in that taxon at the aligned column). torvum has NO chr10 GAME4 (chr8 paralog shown with caveat).\n")
        hdr = ["ref_pos"] + labels + ["note"]
        fh.write("\t".join(hdr) + "\n")
        for r in rows:
            fh.write("\t".join([str(r["ref_pos"])] + [r[l] for l in labels] + [r["desc"]]) + "\n")

    # console
    print(f"alignment length = {len(refaln)}; reference '{reflab}' length = {sum(1 for x in refaln if x!='-')}")
    print(f"\n{'pos':>4s} " + " ".join(f"{l.split('(')[0][:9]:>9s}" for l in labels))
    for r in rows:
        print(f"{r['ref_pos']:>4d} " + " ".join(f"{r[l]:>9s}" for l in labels) + f"   {r['desc']}")
    # explicit confirmation of the 336/337 offset against the reference
    print("\n-- off-by-one confirmation (reference residues around 334-339):")
    for p in range(334, 340):
        c = col_of.get(p)
        print(f"   ref {p} = {refaln[c] if c is not None else '?'}")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
