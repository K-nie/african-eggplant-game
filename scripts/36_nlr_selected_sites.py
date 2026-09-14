#!/usr/bin/env python
"""Parse MEME + FUBAR JSON into a per-site selected-codon table for RQ5.

Stage A4. The cluster job (cluster/nlr_selection.sh) writes, per clade,
<clade>.MEME.json and <clade>.FUBAR.json under results/nlr_selection/<clade>/.
Both report one row per codon column of the trimmed codon alignment. Here we
flatten those into a tidy table of sites and flag the ones under diversifying
selection, which Stage C then maps onto the AlphaFold LRR surface.

Site calls (HyPhy-standard thresholds):
  MEME  episodic diversifying : p-value  < P_MEME   (default 0.05)
  FUBAR pervasive diversifying: Prob[a<b] > POST_FUBAR (default 0.9)
A site is "selected" if either test flags it; "concordant" if both do.

JSON layout (verified against a real HyPhy 2.5 run, clade smoke-test 2026-09-11):
  MEME  MLE.content["0"][i] -> [alpha, beta1, p1, beta+, p+, LRT, p-value,
                               #branches, TotalBL, MEME_LogL, FEL_LogL,
                               FEL_alpha, FEL_beta]   ; p-value at index 6
  FUBAR MLE.content["0"][i] -> [alpha, beta, beta-alpha, Prob[a>b], Prob[a<b],
                               BayesFactor]           ; Prob[a<b] at index 4
The i-th row is codon column i+1 (1-based) of that clade's trimmed alignment;
this is an alignment coordinate, not a residue index in any one gene -- Stage C
resolves it to the AlphaFold representative's residues.

Outputs:
  results/nlr_selection/selected_sites.tsv   one row per (clade, site) that is
                                             MEME- or FUBAR-selected
  results/nlr_selection/clade_selection_summary.tsv  per-clade counts
"""
from __future__ import annotations
import argparse, csv, json, sys
from pathlib import Path

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
SELDIR = ROOT / "results/nlr_selection"
SITES_OUT = SELDIR / "selected_sites.tsv"
SUMMARY_OUT = SELDIR / "clade_selection_summary.tsv"
MEME_PVAL_IDX = 6
FUBAR_POST_IDX = 4


def load_mle(path):
    """Return the list of per-site rows from a HyPhy MLE JSON, or None."""
    if not path.exists():
        return None
    with open(path) as fh:
        d = json.load(fh)
    return d["MLE"]["content"]["0"]


def find_json(cdir, clade, tag):
    """Locate a HyPhy JSON for a clade. HyPhy names the FUBAR output after the
    input alignment (<clade>.codon.fasta.FUBAR.json) while MEME uses the plain
    <clade>.MEME.json; accept either the plain name or the infixed one."""
    plain = cdir / f"{clade}.{tag}.json"
    if plain.exists():
        return plain
    hits = sorted(cdir.glob(f"{clade}*.{tag}.json"))
    return hits[0] if hits else plain


def main():
    ap = argparse.ArgumentParser(description="Flatten MEME/FUBAR JSON to site table")
    ap.add_argument("--p-meme", type=float, default=0.05,
                    help="MEME p-value threshold for episodic selection (default 0.05)")
    ap.add_argument("--post-fubar", type=float, default=0.9,
                    help="FUBAR Prob[a<b] threshold for pervasive selection (default 0.9)")
    ap.add_argument("--clades", default=str(SELDIR / "clades.txt"),
                    help="clade manifest (one clade id per line)")
    a = ap.parse_args()

    clade_ids = [ln.strip() for ln in open(a.clades) if ln.strip()]
    site_rows, summary_rows = [], []
    missing = []

    for clade in clade_ids:
        d = SELDIR / clade
        meme = load_mle(find_json(d, clade, "MEME"))
        fubar = load_mle(find_json(d, clade, "FUBAR"))
        if meme is None or fubar is None:
            missing.append(clade)
            continue
        if len(meme) != len(fubar):
            print(f"[WARN] {clade}: MEME sites={len(meme)} != FUBAR sites={len(fubar)}; "
                  "trimmed-alignment length disagrees, skipping", file=sys.stderr)
            missing.append(clade)
            continue

        n_sites = len(meme)
        n_meme = n_fubar = n_either = n_both = 0
        for i in range(n_sites):
            p_meme = meme[i][MEME_PVAL_IDX]
            post = fubar[i][FUBAR_POST_IDX]
            is_meme = p_meme < a.p_meme
            is_fubar = post > a.post_fubar
            if is_meme:
                n_meme += 1
            if is_fubar:
                n_fubar += 1
            if is_meme or is_fubar:
                n_either += 1
                if is_meme and is_fubar:
                    n_both += 1
                site_rows.append(dict(
                    clade=clade, aln_site=i + 1,
                    meme_pvalue=round(p_meme, 5), fubar_post=round(post, 5),
                    meme_sel=int(is_meme), fubar_sel=int(is_fubar),
                    concordant=int(is_meme and is_fubar)))
        summary_rows.append(dict(
            clade=clade, n_sites=n_sites, n_meme=n_meme, n_fubar=n_fubar,
            n_either=n_either, n_concordant=n_both,
            frac_selected=round(n_either / n_sites, 5) if n_sites else 0.0))

    SELDIR.mkdir(parents=True, exist_ok=True)
    with open(SITES_OUT, "w", newline="") as fh:
        cols = ["clade", "aln_site", "meme_pvalue", "fubar_post",
                "meme_sel", "fubar_sel", "concordant"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(site_rows)
    with open(SUMMARY_OUT, "w", newline="") as fh:
        cols = ["clade", "n_sites", "n_meme", "n_fubar", "n_either",
                "n_concordant", "frac_selected"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    scanned = len(summary_rows)
    tot_sites = sum(r["n_sites"] for r in summary_rows)
    tot_sel = sum(r["n_either"] for r in summary_rows)
    tot_conc = sum(r["n_concordant"] for r in summary_rows)
    print(f"clades scanned={scanned}/{len(clade_ids)}  missing_json={len(missing)}")
    if missing:
        print(f"  missing/skipped: {','.join(missing)}")
    print(f"codon sites total={tot_sites}  selected(MEME|FUBAR)={tot_sel}  "
          f"concordant(both)={tot_conc}")
    print(f"wrote {SITES_OUT}")
    print(f"wrote {SUMMARY_OUT}")


if __name__ == "__main__":
    main()
