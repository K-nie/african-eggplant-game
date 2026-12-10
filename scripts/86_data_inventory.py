#!/usr/bin/env python3
"""Phase 0 item 0.1 — data availability inventory.

Tabulate, per Solanum species/accession we can reach: local genome, local annotation
(GFF), local proteome, tomato-tag availability, and pangenome TPM libraries. Domestication
status is left for a cited source (not guessed here). Species names are given only for
prefix-certain codes; others are flagged 'confirm (Benoit Suppl.)'.
"""
from pathlib import Path
import glob, os

ROOT = Path(__file__).resolve().parents[1]
GEN = ROOT / "data/genomes"
TPM = ROOT / "data/pangenome_expression"
OUT = ROOT / "results/tables/Table_P0_data_inventory.tsv"

# prefix-certain species (Solanum code -> name); others flagged
CERTAIN = {
    "Saet3": "S. aethiopicum", "Sang8": "S. anguivi", "Smac3": "S. macrocarpon",
    "Stor1": "S. torvum", "Sins1": "S. insanum", "Slyc4": "S. lycopersicum (tomato)",
}

def has(dirpath, *pats):
    files = os.listdir(dirpath) if os.path.isdir(dirpath) else []
    return any(any(p in f.lower() for p in pats) for f in files)

rows = []
# locally processed study genomes
for d in sorted(glob.glob(str(GEN / "*"))):
    name = os.path.basename(d)
    gff = has(d, ".gff")
    prot = has(d, "protein", ".faa", "pep")
    genome = has(d, ".fasta", ".fna", ".fa") or has(os.path.join(d, "ncbi_dataset", "data"), ".fna")
    # recurse one level for ncbi_dataset
    if not gff and os.path.isdir(os.path.join(d, "ncbi_dataset")):
        for r, _, fs in os.walk(d):
            if any(f.endswith((".gff", ".gff3", ".gtf")) for f in fs): gff = True
    rows.append(("local genome dir", name, "yes" if genome else "no",
                 "yes" if gff else "NO", "yes" if prot else "no", "-", "-"))

# pangenome TPM-only species
for f in sorted(glob.glob(str(TPM / "*_TPM_counts.csv"))):
    code = os.path.basename(f).replace("_TPM_counts.csv", "")
    with open(f) as fh:
        hdr = fh.readline(); libs = max(0, hdr.count(","));
        gid = fh.readline().split(",")[0]
    sp = CERTAIN.get(code, f"confirm (Benoit Suppl.); prefix {gid.split('_')[0] if '_' in gid else gid}")
    rows.append(("pangenome (TPM only)", f"{code} = {sp}", "download req.",
                 "download req.", "download req.", str(libs), "-"))

OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open("w") as fh:
    fh.write("# Table_P0_data_inventory — Phase 0 item 0.1\n")
    fh.write("# Contents: data availability per Solanum species/accession for the upgrade.\n")
    fh.write("# Source: local file tree under data/; Benoit et al. 2025 SolPanGenomics TPM tables.\n")
    fh.write("# Columns:\n")
    fh.write("#   source — local genome dir | pangenome (TPM only)\n")
    fh.write("#   species_or_accession — name/accession (uncertain pangenome codes flagged 'confirm (Benoit Suppl.)')\n")
    fh.write("#   genome_local — genome FASTA present locally (or 'download req.')\n")
    fh.write("#   annotation_local — GFF/GTF present locally ('NO' = genome-only)\n")
    fh.write("#   proteome_local — protein FASTA present locally\n")
    fh.write("#   tpm_libraries — number of RNA-seq libraries in the pangenome TPM table\n")
    fh.write("#   domestication_status — PENDING cited source (not guessed)\n")
    fh.write("source\tspecies_or_accession\tgenome_local\tannotation_local\tproteome_local\ttpm_libraries\tdomestication_status\n")
    for r in rows:
        fh.write("\t".join(r[:6]) + "\tPENDING\n")

print(f"wrote {OUT.relative_to(ROOT)} ({len(rows)} rows)")
for r in rows:
    print(f"  {r[0]:<22} {r[1]:<40} genome={r[2]:<13} gff={r[3]:<13} tpm_libs={r[5]}")
