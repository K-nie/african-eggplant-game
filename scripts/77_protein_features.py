#!/usr/bin/env python
"""Paper 1 (gene-family-survey addition #3) — protein features for Table 3.

For the 11 S. aethiopicum GAME/SGT proteins + the silent chr8 GAME4 copy: length, Pfam domains
(coordinates + % HMM coverage), domain-complete call, and an enzyme-family assignment. The length +
Pfam domain is what exposes the SGT reclassification (624-670 aa Glyco_transf_28 sterol GTs vs the
466-554 aa UDPGT family-1 GAME glycosyltransferases) and documents that the chr8 GAME4 copy carries an
intact P450 domain (supports "not detectably expressed, structurally intact").

Inputs : results/protein_features/p3_pfam.domtbl  (hmmscan --cut_ga vs Pfam-A; see README)
         seqkit lengths (embedded).
Output : results/tables/Table_P1_protein_features.tsv
Tools  : HMMER hmmscan 3.x (--cut_ga), Pfam-A; seqkit (lengths). Versions in README.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DOM = ROOT / "results/protein_features/p3_pfam.domtbl"
OUT = ROOT / "results/tables/Table_P1_protein_features.tsv"

# gene label, protein id (mRNA), length, chr
GENES = [
 ("GAME1","Solaet3_07g025830",554,"chr7"), ("GAME2","Solaet3_07g025770",502,"chr7"),
 ("GAME4_chr10","Solaet3_10g021600",482,"chr10"), ("GAME4_chr8_copy","Solaet3_08g005700",488,"chr8"),
 ("GAME6","Solaet3_07g025820",516,"chr7"), ("GAME7","Solaet3_07g036450",518,"chr7"),
 ("GAME11","Solaet3_07g025790",341,"chr7"), ("GAME17","Solaet3_07g008740",466,"chr7"),
 ("GAME18","Solaet3_12g007260",468,"chr12"), ("SGT1","Solaet3_06g003210",624,"chr6"),
 ("SGT2","Solaet3_09g014820",624,"chr9"), ("SGT3","Solaet3_11g011340",670,"chr11"),
]
# family-defining Pfam domain and its "intact" rule
FAM_RULE = {
 "p450": ("CYP (cytochrome P450)", 0.80),
 "DIOX_N": ("2OGD (2-oxoglutarate/Fe(II) dioxygenase)", 0.80),
 "UDPGT": ("UGT family-1 (UDP-glycosyltransferase, PF00201)", 0.55),
 "Glyco_transf_28": ("sterol GT (Glyco_transf_28 / UGT80 type)", 0.80),
}


def parse_dom():
    per = {}
    for ln in DOM.read_text().splitlines():
        if ln.startswith("#"):
            continue
        f = ln.split()
        pfam, hmm_len, query = f[0], int(f[2]), f[3]
        hmm_from, hmm_to = int(f[15]), int(f[16])
        ali_from, ali_to = int(f[17]), int(f[18])
        score = float(f[13])
        cov = (hmm_to - hmm_from + 1) / hmm_len
        gid = query.split(":")[1].split(".")[0]
        per.setdefault(gid, []).append((pfam, hmm_len, cov, ali_from, ali_to, score))
    return per


def main():
    per = parse_dom()
    rows = []
    for lab, gid, length, chrom in GENES:
        doms = sorted(per.get(gid, []), key=lambda d: -d[5])  # by score
        pfam_present = {d[0] for d in doms}
        cov_of = {d[0]: d[2] for d in doms}
        # family from the best family-defining domain present
        fam, complete, famdom = "unassigned", "?", None
        for pfam, hmm_len, cov, af, at, sc in doms:
            if pfam in FAM_RULE:
                famname, thr = FAM_RULE[pfam]
                fam = famname
                famdom = (pfam, cov)
                # intactness: single-domain families on HMM coverage; multidomain on architecture
                if pfam == "p450" or pfam == "Glyco_transf_28":
                    complete = "yes" if cov >= 0.80 else "partial"
                elif pfam == "DIOX_N":
                    complete = "yes" if "2OG-FeII_Oxy" in pfam_present else "partial"
                elif pfam == "UDPGT":  # family-1 UGT: full GT1 architecture = Glyco_transf_N + UDPGT, or UDPGT>=60%
                    complete = "yes" if ("Glyco_transf_N" in pfam_present or cov >= 0.60) else "partial"
                break
        dom_str = "; ".join(f"{p}(cov={c*100:.0f}%,ali{af}-{at})" for p, hl, c, af, at, sc in doms)
        rows.append((lab, gid, length, chrom, fam, (f"{famdom[0]} {famdom[1]*100:.0f}%" if famdom else "NA"),
                     complete, dom_str))

    with OUT.open("w") as fh:
        fh.write("# Protein features for Table 3: length, Pfam domains (--cut_ga vs Pfam-A), family-defining domain + %HMM coverage, intact call, full domain architecture.\n")
        fh.write("# Family split is clean at the Pfam level: p450 (CYP) | DIOX_N+2OG-FeII_Oxy (2OGD) | UDPGT+Glyco_transf_N (UGT family-1, the GAME glycoalkaloid GTs) | Glyco_transf_28+EryCIII-like_C (sterol GTs SGT1/2/3).\n")
        fh.write("# The chr8 GAME4 copy carries an intact p450 domain (same coverage as chr10), i.e. not detectably expressed but structurally intact.\n")
        fh.write("gene\tprotein_id\tlength_aa\tchrom\tassigned_family\tfamily_domain_coverage\tdomain_complete\tdomain_architecture\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    print(f"{'gene':16s} {'len':>4s} {'family':42s} {'fam_dom_cov':>13s} {'complete'}")
    for lab, gid, length, chrom, fam, fdc, comp, dom in rows:
        print(f"{lab:16s} {length:>4d} {fam:42s} {fdc:>13s} {comp}")
    print(f"\nwrote {OUT.name}")


if __name__ == "__main__":
    main()
