#!/usr/bin/env python3
"""
GAME4 identity resolution (reviewer item 1).

Question: the Gilo RNA-seq atlas reports the S. aethiopicum GAME4 anchor
Solaet3_08g005700 at 0 TPM in every tissue. Is that anchor the true 1:1 tomato
GAME4 (Solyc12g006460.2) ortholog, or is the real GAME4 a different copy in the
same orthogroup (OG0000319)? Salmon's EM can zero a transcript whose reads map
better to a paralog, and the GFF tags both the chr8 anchor AND the chr10 paralog
(Solaet3_10g021600) with the same tomato ID, so the annotation is ambiguous.

Three independent pillars resolve which aethiopicum copy is GAME4:
  P2  protein phylogeny of all OG0000319 members across the four eggplant-clade
      genomes + tomato and potato GAME4 -> which aeth copy is sister to the
      tomato/potato GAME4 clade (the 1:1 ortholog).
  P3  GFF synteny: for a gene-window flanking each candidate locus, which tomato
      (sollyc4.0) and eggplant (solmel4.1) chromosome dominates. Tomato GAME4 is
      on chr12; the orthologous block should be tomato-chr12 / melongena-chr12.
  P1  genome-mapped RNA-seq coverage (minimap2, HISAT2 substitute): map one leaf
      and one fruit library to the genome and measure MAPQ-split read depth over
      each candidate locus, to see which copy the reads actually come from.

Outputs land in results/game4_identity/. A reproducibility README is written to
docs/analyses/ by hand after the verdict.
"""
import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "game4_identity"
OUT.mkdir(parents=True, exist_ok=True)
REFS = OUT / "refs"
LOG = OUT / "run.log"

THREADS = str(os.cpu_count() or 4)

# OG0000319 members per genome (from Orthogroups.tsv, verified this session).
MEMBERS = {
    "aethiopicum": ["Solaet3_06g020090.1", "Solaet3_08g005700.1",
                    "Solaet3_08g021040.1", "Solaet3_08g021050.1",
                    "Solaet3_10g021600.1"],
    "anguivi": ["Solang8_06g020290.1", "Solang8_08g006260.1",
                "Solang8_08g022140.1", "Solang8_10g021550.1"],
    "macrocarpon": ["Solmac3_06g018450.1", "Solmac3_08g005930.1",
                    "Solmac3_08g019900.1", "Solmac3_08g019910.1",
                    "Solmac3_10g020950.1"],
    "torvum": ["Soltor1_08g005850.1"],
}
PROT_FASTA = {
    "aethiopicum": ROOT / "data/genomes/aethiopicum/Saethiopicum_proteins.fasta",
    "anguivi": ROOT / "data/genomes/anguivi/Sanguivi_proteins.fasta",
    "macrocarpon": ROOT / "data/genomes/macrocarpon/Smacrocarpon_proteins.fasta",
    "torvum": ROOT / "data/genomes/torvum/Storvum_proteins.fasta",
}
GENOME = ROOT / "data/genomes/aethiopicum/Saethiopicum.fasta"
GFF = ROOT / "data/genomes/aethiopicum/Saethiopicum_genes.gff3"

# The GAME4 anchor and its candidate paralogs (1-based genomic coords from GFF).
LOCI = {
    "Solaet3_06g020090": ("chr6", 82369146, 82372390),
    "Solaet3_08g005700": ("chr8", 9906982, 9915887),    # current GAME4 anchor
    "Solaet3_08g021040": ("chr8", 81339823, 81341120),
    "Solaet3_08g021050": ("chr8", 81341247, 81342089),
    "Solaet3_10g021600": ("chr10", 77052248, 77058843),  # fruit-expressed paralog
}

# RNA-seq libraries: one high-mapping leaf, one fruit (where the chr10 copy fires).
LIBS = {
    "leaf_SRR8640119": ("SRR8640119_1.fastq.gz", "SRR8640119_2.fastq.gz"),
    "fruit_SRR8640171": ("SRR8640171_1.fastq.gz", "SRR8640171_2.fastq.gz"),
}
FASTQ_DIR = ROOT / "data/transcriptomes/gilo_rnaseq"


def log(msg):
    line = f"[game4] {msg}"
    print(line, flush=True)
    with open(LOG, "a") as fh:
        fh.write(line + "\n")


def run(cmd, **kw):
    log("$ " + (cmd if isinstance(cmd, str) else " ".join(map(str, cmd))))
    return subprocess.run(cmd, check=True, shell=isinstance(cmd, str), **kw)


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name = ln[1:].split()[0]
                buf = []
            else:
                buf.append(ln.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


# ---------------------------------------------------------------- Pillar 2
def pillar2_phylogeny():
    log("=== Pillar 2: OG0000319 protein phylogeny ===")
    aa = OUT / "og0000319.faa"
    records = []
    for sp, mems in MEMBERS.items():
        seqs = read_fasta(PROT_FASTA[sp])
        # protein headers are 'mRNA:<member>'
        index = {k.replace("mRNA:", ""): v for k, v in seqs.items()}
        for m in mems:
            if m not in index:
                log(f"  WARN missing protein for {m}")
                continue
            tag = f"{sp[:3]}_{m}"
            records.append((tag, index[m].replace("*", "")))
    # external GAME4 refs
    for label, fp in [("TOMATO_GAME4_NP001352903", REFS / "tomato_GAME4.faa"),
                      ("POTATO_GAME4_XP006351981", REFS / "potato_GAME4.faa")]:
        if fp.exists():
            s = "".join(l.strip() for l in open(fp) if not l.startswith(">"))
            records.append((label, s.replace("*", "")))
        else:
            log(f"  WARN external ref missing: {fp}")
    with open(aa, "w") as fh:
        for tag, seq in records:
            fh.write(f">{tag}\n{seq}\n")
    log(f"  wrote {len(records)} sequences -> {aa}")

    aln = OUT / "og0000319.aln.faa"
    run(f"mafft --auto --thread {THREADS} {aa} > {aln}",
        stderr=open(OUT / "mafft.err", "w"))
    # IQ-TREE ML, 1000 UFBoot, outgroup = tomato/potato clade is defined by data;
    # let IQ-TREE root arbitrarily, we read the tree topology.
    pref = OUT / "og0000319"
    for old in OUT.glob("og0000319.treefile"):
        old.unlink()
    run(["iqtree", "-s", str(aln), "-m", "MFP", "-bb", "1000", "-nt", "AUTO",
         "-pre", str(pref), "-redo"],
        stdout=open(OUT / "iqtree.out", "w"), stderr=subprocess.STDOUT)
    tree = (OUT / "og0000319.treefile").read_text().strip()
    log("  treefile: " + tree)
    return tree


# ---------------------------------------------------------------- Pillar 3
def parse_gff_genes():
    """Ordered gene records per chromosome with tomato/eggplant chrom tags."""
    genes = []
    rx_id = re.compile(r"ID=gene:([^;]+)")
    rx_sollyc = re.compile(r"sollyc4\.0_ID=Solyc(\d+)g")
    rx_solmel = re.compile(r"solmel4\.1_ID=SMEL4\.1_(\d+)g")
    with open(GFF) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attr = f[8]
            m = rx_id.search(attr)
            if not m:
                continue
            sl = rx_sollyc.search(attr)
            sm = rx_solmel.search(attr)
            genes.append({
                "id": m.group(1),
                "chrom": f[0],
                "start": int(f[3]),
                "sollyc_chr": int(sl.group(1)) if sl else None,
                "solmel_chr": int(sm.group(1)) if sm else None,
            })
    genes.sort(key=lambda g: (g["chrom"], g["start"]))
    return genes


def pillar3_synteny(window=15):
    log("=== Pillar 3: GFF synteny windows ===")
    genes = parse_gff_genes()
    by_chrom = {}
    for g in genes:
        by_chrom.setdefault(g["chrom"], []).append(g)

    results = {}
    for gid, (chrom, start, end) in LOCI.items():
        chrom_genes = by_chrom[chrom]
        idx = next((i for i, g in enumerate(chrom_genes) if g["id"] == gid), None)
        if idx is None:
            log(f"  WARN {gid} not found on {chrom}")
            continue
        lo, hi = max(0, idx - window), min(len(chrom_genes), idx + window + 1)
        win = chrom_genes[lo:hi]
        sollyc = [g["sollyc_chr"] for g in win if g["sollyc_chr"]]
        solmel = [g["solmel_chr"] for g in win if g["solmel_chr"]]

        def dom(vals):
            if not vals:
                return (None, 0, 0)
            counts = {}
            for v in vals:
                counts[v] = counts.get(v, 0) + 1
            top = max(counts, key=counts.get)
            return (top, counts[top], len(vals))

        sly_top, sly_n, sly_tot = dom(sollyc)
        smel_top, smel_n, smel_tot = dom(solmel)
        self_tag = next(g for g in win if g["id"] == gid)
        results[gid] = {
            "chrom": chrom,
            "self_sollyc_chr": self_tag["sollyc_chr"],
            "self_solmel_chr": self_tag["solmel_chr"],
            "window_sollyc_dom": f"chr{sly_top} ({sly_n}/{sly_tot})" if sly_top else "NA",
            "window_solmel_dom": f"chr{smel_top} ({smel_n}/{smel_tot})" if smel_top else "NA",
            "tomato_chr12_syntenic": sly_top == 12,
            "melon_chr12_syntenic": smel_top == 12,
        }
        log(f"  {gid} ({chrom}): self sollyc=chr{self_tag['sollyc_chr']} "
            f"solmel=chr{self_tag['solmel_chr']} | window sollyc-dom="
            f"{results[gid]['window_sollyc_dom']} solmel-dom={results[gid]['window_solmel_dom']}")
    (OUT / "synteny.json").write_text(json.dumps(results, indent=2))
    return results


# ---------------------------------------------------------------- Pillar 1
def pillar1_coverage():
    log("=== Pillar 1: minimap2 genome coverage (HISAT2 substitute) ===")
    cov = {}
    for lib, (r1, r2) in LIBS.items():
        bam = OUT / f"{lib}.sorted.bam"
        if not bam.exists():
            run(f"minimap2 -t {THREADS} -ax sr {GENOME} "
                f"{FASTQ_DIR/r1} {FASTQ_DIR/r2} 2>>{OUT/'minimap2.err'} "
                f"| samtools sort -@ {THREADS} -o {bam} -",
                )
            run(["samtools", "index", str(bam)])
        cov[lib] = {}
        for gid, (chrom, s, e) in LOCI.items():
            region = f"{chrom}:{s}-{e}"
            n_all = int(run(["samtools", "view", "-c", str(bam), region],
                            capture_output=True, text=True).stdout.strip())
            n_q20 = int(run(["samtools", "view", "-c", "-q", "20", str(bam), region],
                            capture_output=True, text=True).stdout.strip())
            # mean depth over the locus, all reads and MAPQ>=20
            d_all = run(f"samtools depth -a -r {region} {bam} | "
                        "awk '{s+=$3; n++} END{if(n>0) printf \"%.3f\", s/n; else print 0}'",
                        capture_output=True, text=True).stdout.strip()
            d_q20 = run(f"samtools depth -a -Q 20 -r {region} {bam} | "
                        "awk '{s+=$3; n++} END{if(n>0) printf \"%.3f\", s/n; else print 0}'",
                        capture_output=True, text=True).stdout.strip()
            cov[lib][gid] = {"reads_all": n_all, "reads_q20": n_q20,
                             "mean_depth_all": float(d_all), "mean_depth_q20": float(d_q20)}
            log(f"  {lib} {gid} {region}: reads_all={n_all} reads_q20={n_q20} "
                f"depth_all={d_all} depth_q20={d_q20}")
    (OUT / "coverage.json").write_text(json.dumps(cov, indent=2))
    return cov


def verdict(tree, synteny, coverage):
    log("=== VERDICT ===")
    lines = ["GAME4 identity verdict (reviewer item 1)", "=" * 42, ""]
    lines.append("Tree (OG0000319 + tomato/potato GAME4):")
    lines.append("  " + (tree or "NA"))
    lines.append("")
    lines.append("Synteny (tomato GAME4 on chr12):")
    for gid, r in synteny.items():
        flag = "<-- tomato chr12 syntenic" if r["tomato_chr12_syntenic"] else ""
        lines.append(f"  {gid} ({r['chrom']}): self sollyc=chr{r['self_sollyc_chr']} "
                     f"solmel=chr{r['self_solmel_chr']}; window sollyc-dom={r['window_sollyc_dom']} "
                     f"solmel-dom={r['window_solmel_dom']} {flag}")
    lines.append("")
    lines.append("Genome-mapped RNA-seq coverage (minimap2 -ax sr):")
    for lib, perloc in coverage.items():
        for gid, c in perloc.items():
            lines.append(f"  {lib} {gid}: reads_all={c['reads_all']} reads_q20={c['reads_q20']} "
                         f"depth_q20={c['mean_depth_q20']}")
    txt = "\n".join(lines)
    (OUT / "verdict.txt").write_text(txt + "\n")
    log(txt)


def main():
    LOG.write_text("")
    tree = pillar2_phylogeny()
    synteny = pillar3_synteny()
    coverage = pillar1_coverage()
    verdict(tree, synteny, coverage)
    log("DONE")


if __name__ == "__main__":
    main()
