#!/usr/bin/env python
"""Extract full-length protein + CDS per NLR clade for the RQ5 selection scan.

Stage A2 of RQ5. Script 34 cut the NB-ARC gene tree into subfamily clades
(config/nlr_clades.tsv, one row per clade, `members` = comma-separated
species__gene tip labels). Here we pull, for every clade member, the full-length
protein and the coding sequence from that species' proteome/CDS FASTA and write
one unaligned pair per clade:

    results/nlr_selection/<clade>/<clade>.pep.faa   (protein, unaligned)
    results/nlr_selection/<clade>/<clade>.cds.fna   (CDS, unaligned)

Records are renamed to the tip label (species__gene) so they stay keyed to the
gene tree and to each other -- pal2nal on the cluster (Stage A3) needs the
protein-alignment names and the CDS names to line up.

Why full-length, not the NB-ARC slice: MEME/FUBAR ask whether diversifying
selection concentrates on the LRR recognition surface, so the codon alignment
must span the LRR -- the NB-ARC-only alignment that built the tree cannot see it.
The NB-ARC tree is used only to define homologous, alignable clades; the sites
scan runs on the full-length codon alignment within each clade.

QC: pal2nal refuses to back-translate a protein whose ungapped residues do not
match the CDS translation. So we translate each CDS (standard table) and compare
to the stored protein; members that disagree (mis-annotated CDS/protein pair,
internal stop, non-triplet length) are dropped and logged, not silently emitted.
A clade that falls below MIN_KEEP (4, the HyPhy floor) after drops is skipped.

Output QC table: results/nlr_selection/clade_seq_qc.tsv.
"""
from __future__ import annotations
import argparse, csv, sys
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path("/Users/black_einstein/Desktop/Other_Projects/AFRICAN_EGGPLANT/analysis")
CLADES = ROOT / "config/nlr_clades.tsv"
META = ROOT / "results/cluster_pull/nlr/tree/nlr_tip_meta.tsv"
OUTDIR = ROOT / "results/nlr_selection"
QC = OUTDIR / "clade_seq_qc.tsv"

# species -> (proteins.fasta, cds.fasta) under data/genomes/<species>/
GENOMES = {
    "aethiopicum": ("Saethiopicum_proteins.fasta", "Saethiopicum_cds.fasta"),
    "anguivi": ("Sanguivi_proteins.fasta", "Sanguivi_cds.fasta"),
    "torvum": ("Storvum_proteins.fasta", "Storvum_cds.fasta"),
    "macrocarpon": ("Smacrocarpon_proteins.fasta", "Smacrocarpon_cds.fasta"),
}
MIN_KEEP = 4  # HyPhy site-model floor after QC drops


def gene_from_header(rec_id):
    """FASTA record id is 'mRNA:<gene>' (rest of header is gene=/name=/...)."""
    return rec_id[5:] if rec_id.startswith("mRNA:") else rec_id


def index_fasta(path):
    """gene_id -> sequence string, keyed on the mRNA:<gene> first token."""
    idx = {}
    for rec in SeqIO.parse(str(path), "fasta"):
        idx[gene_from_header(rec.id)] = str(rec.seq)
    return idx


def load_meta(path):
    """tip_label -> (species, gene). No header; cols tip, species, gene, class."""
    m = {}
    with open(path) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 3:
                m[f[0]] = (f[1], f[2])
    return m


def translate_matches(cds, prot):
    """True if the CDS translates to the stored protein. Tolerant of a trailing
    stop codon and of the annotation storing (or not) a terminal '*'. pal2nal is
    stricter than this, but a residue-identical match is the necessary condition;
    length-mod-3 and internal-stop failures are what actually break it."""
    if len(cds) % 3 != 0:
        return False
    tr = str(Seq(cds).translate(table=1))
    tr = tr.rstrip("*")
    p = prot.rstrip("*")
    if "*" in tr:            # internal stop -> not a clean CDS
        return False
    if tr == p:
        return True
    # some annotations trim/extend the terminal residue by one; allow that only
    n = min(len(tr), len(p))
    return n > 0 and tr[:n] == p[:n] and abs(len(tr) - len(p)) <= 1


def main():
    ap = argparse.ArgumentParser(description="Extract per-clade NLR protein+CDS")
    ap.add_argument("--min-keep", type=int, default=MIN_KEEP,
                    help=f"min members after QC to emit a clade (default {MIN_KEEP})")
    a = ap.parse_args()

    meta = load_meta(META)
    prot_idx, cds_idx = {}, {}
    for sp, (pf, cf) in GENOMES.items():
        prot_idx[sp] = index_fasta(ROOT / "data/genomes" / sp / pf)
        cds_idx[sp] = index_fasta(ROOT / "data/genomes" / sp / cf)

    OUTDIR.mkdir(parents=True, exist_ok=True)
    qc_rows = []
    n_emitted = 0
    with open(CLADES) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            clade = row["clade"]
            members = [m for m in row["members"].split(",") if m]
            kept, dropped = [], []
            for tip in members:
                if tip not in meta:
                    dropped.append((tip, "no_meta"))
                    continue
                sp, gene = meta[tip]
                prot = prot_idx.get(sp, {}).get(gene)
                cds = cds_idx.get(sp, {}).get(gene)
                if prot is None or cds is None:
                    dropped.append((tip, "no_seq"))
                    continue
                if not translate_matches(cds, prot):
                    dropped.append((tip, "cds_prot_mismatch"))
                    continue
                kept.append((tip, prot.rstrip("*"), cds))

            emit = len(kept) >= a.min_keep
            if emit:
                d = OUTDIR / clade
                d.mkdir(parents=True, exist_ok=True)
                with open(d / f"{clade}.pep.faa", "w") as pf:
                    for tip, prot, _ in kept:
                        pf.write(f">{tip}\n{prot}\n")
                with open(d / f"{clade}.cds.fna", "w") as cf:
                    for tip, _, cds in kept:
                        cf.write(f">{tip}\n{cds}\n")
                n_emitted += 1
            qc_rows.append(dict(
                clade=clade, n_members=len(members), n_kept=len(kept),
                n_dropped=len(dropped), emitted=("yes" if emit else "no"),
                drop_reasons=";".join(f"{t}:{why}" for t, why in dropped) or "-"))

    with open(QC, "w", newline="") as fh:
        cols = ["clade", "n_members", "n_kept", "n_dropped", "emitted", "drop_reasons"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(qc_rows)

    total_m = sum(x["n_members"] for x in qc_rows)
    total_k = sum(x["n_kept"] for x in qc_rows)
    total_d = sum(x["n_dropped"] for x in qc_rows)
    skipped = sum(1 for x in qc_rows if x["emitted"] == "no")
    print(f"clades={len(qc_rows)}  emitted={n_emitted}  "
          f"skipped(<{a.min_keep} after QC)={skipped}")
    print(f"members={total_m}  kept={total_k}  dropped(QC)={total_d}")
    print(f"seqs -> {OUTDIR}/<clade>/<clade>.pep.faa + .cds.fna")
    print(f"QC table -> {QC}")


if __name__ == "__main__":
    main()
