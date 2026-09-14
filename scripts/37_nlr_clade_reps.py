#!/usr/bin/env python
"""Pick one AlphaFold representative per NLR clade and emit its folding FASTA.

Stage B prep. RQ5 maps the MEME/FUBAR selected codons onto the 3-D LRR
recognition surface. Folding all ~1,250 clade members is wasteful; one
representative structure per clade is enough to place that clade's selected
sites on a surface, because clade members are homologous and alignable (that is
the whole reason script 34 cut alignable clades). So we fold one rep per clade
and project every member's selected alignment-columns onto the rep via the
clade codon alignment (Stage C).

Representative choice: among "reasonably complete" members (protein length
>= COMPLETE_FRAC of the clade's longest member, so a fragment is never folded
as a scaffold when a full-length homolog exists in the same clade), in order:
  1. Prefer S. aethiopicum -- it is the focal, in-repo annotated genome
     (Solaet3 v1.5), the coordinate system for RQ4, and the natural anchor for a
     Paper 2 figure.
  2. Else fall back to anguivi > torvum > macrocarpon (ingroup before the
     macrocarpon divergence outgroup).
  3. Within the chosen species, take the LONGEST such protein -- the most
     complete NLR gives the fullest LRR to fold and the best surface coverage.
If no member clears the completeness bar (degenerate), take the globally longest.
Completeness gates species preference because the rep is a structural scaffold:
folding a truncated fragment defeats the surface mapping even if it belongs to
the preferred anchor species.

Inputs : results/nlr_selection/<clade>/<clade>.pep.faa  (QC-passed proteins,
         records named species__gene), results/nlr_selection/clades.txt.
Outputs: config/nlr_clade_reps.tsv                 (clade, rep tip, species,
                                                     gene, aa_len, rep_source)
         results/nlr_selection/alphafold/<clade>.fasta  (single-seq folding
                                                     input, header = rep tip)
"""
from __future__ import annotations
import csv
from pathlib import Path
from Bio import SeqIO

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
SELDIR = ROOT / "results/nlr_selection"
AFDIR = SELDIR / "alphafold"
REPS_OUT = ROOT / "config/nlr_clade_reps.tsv"
PREF = ("aethiopicum", "anguivi", "torvum", "macrocarpon")
COMPLETE_FRAC = 0.6  # a rep must be >= this fraction of the clade's longest member


def species_of(tip):
    return tip.split("__", 1)[0]


def pick_rep(records):
    """records: list of (tip, seq). Return the chosen (tip, seq): among members
    that clear the completeness bar, species preference then longest; else the
    globally longest."""
    max_len = max(len(seq) for _, seq in records)
    complete = [(t, s) for t, s in records if len(s) >= COMPLETE_FRAC * max_len]
    pool = complete if complete else records
    by_pref = {}
    for tip, seq in pool:
        by_pref.setdefault(species_of(tip), []).append((tip, seq))
    for sp in PREF:
        if sp in by_pref:
            # longest protein; tie-break on tip label for determinism
            return max(by_pref[sp], key=lambda ts: (len(ts[1]), ts[0]))
    # species not in PREF (shouldn't happen) -> global longest
    return max(pool, key=lambda ts: (len(ts[1]), ts[0]))


def main():
    clade_ids = [ln.strip() for ln in open(SELDIR / "clades.txt") if ln.strip()]
    AFDIR.mkdir(parents=True, exist_ok=True)
    rows = []
    for clade in clade_ids:
        pep = SELDIR / clade / f"{clade}.pep.faa"
        recs = [(r.id, str(r.seq)) for r in SeqIO.parse(str(pep), "fasta")]
        tip, seq = pick_rep(recs)
        with open(AFDIR / f"{clade}.fasta", "w") as fh:
            fh.write(f">{tip}\n{seq}\n")
        rows.append(dict(
            clade=clade, rep_tip=tip, species=species_of(tip),
            gene=tip.split("__", 1)[1], aa_len=len(seq),
            rep_source=("aethiopicum" if species_of(tip) == "aethiopicum"
                        else "fallback")))

    REPS_OUT.parent.mkdir(parents=True, exist_ok=True)
    cols = ["clade", "rep_tip", "species", "gene", "aa_len", "rep_source"]
    with open(REPS_OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    n_aeth = sum(1 for r in rows if r["species"] == "aethiopicum")
    from collections import Counter
    spc = Counter(r["species"] for r in rows)
    lens = sorted(r["aa_len"] for r in rows)
    print(f"clades={len(rows)}  aethiopicum reps={n_aeth}  fallback={len(rows)-n_aeth}")
    print(f"fallback species: {dict((s, spc[s]) for s in PREF if s != 'aethiopicum' and spc[s])}")
    print(f"rep protein length aa: min={lens[0]} median={lens[len(lens)//2]} max={lens[-1]}")
    print(f"wrote {REPS_OUT}")
    print(f"folding FASTAs -> {AFDIR}/<clade>.fasta")


if __name__ == "__main__":
    main()
