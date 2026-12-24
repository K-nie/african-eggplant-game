#!/usr/bin/env python3
"""Item 4 (2026-12-23): do any inputs of the codon tests, the population contrast, Table 6 or the expression tables still
use a rejected (non-ortholog) gene? Rejected: Solmac3_04g017210 (GAME6 chr4 paralog fragment), Soltor1_10g021360 (GAME2
chr10), Soltor1_07g022970 (Solyc07g055350 paralog, former 'GAME7' S. torvum), the chromosome-8 GAME4 copies
(Solaet3_08g005700, Solang8_08g006260, Solmac3_08g005930, Soltor1_08g005850), and the 8 GAME17/GAME18 loci.
Two checks per file: (1) the gene ID in the text; (2) for FASTA, every record (gaps removed, upper case) compared with
the rejected genes' CDS and protein (exact match; longest isoform and all isoforms). A hit is 'expected' when the file
is an analysis of the paralog itself (GAME4 chr6/chr8 subtrees, GAME4_chr8 / GAME4_aug28 Table 6 rows, the GAME6 chr4
subtree, the GAME17/GAME18 orthology and audit folders, cross-species GAME4 expression)."""
import glob, os, re, csv
REJ = {"Solmac3_04g017210": "GAME6 chr4 paralog fragment", "Soltor1_10g021360": "GAME2 S. torvum chr10",
       "Soltor1_07g022970": "Solyc07g055350 paralog (former S. torvum 'GAME7')",
       "Solaet3_08g005700": "GAME4 chr8 copy", "Solang8_08g006260": "GAME4 chr8 copy", "Solmac3_08g005930": "GAME4 chr8 copy",
       "Soltor1_08g005850": "GAME4 chr8 copy",
       "Solaet3_07g008740": "GAME17 locus", "Solang8_07g008430": "GAME17 locus", "Solmac3_04g007640": "GAME17 locus", "Soltor1_04g008260": "GAME17 locus",
       "Solaet3_12g007260": "GAME18 locus", "Solang8_12g006750": "GAME18 locus", "Solmac3_12g006910": "GAME18 locus", "Soltor1_04g028260": "GAME18 locus"}
SP = {"Solaet3": "aethiopicum/Saethiopicum", "Solang8": "anguivi/Sanguivi", "Solmac3": "macrocarpon/Smacrocarpon", "Soltor1": "torvum/Storvum"}
def rf(p):
    d = {}; n = None
    try:
        for l in open(p, errors="ignore"):
            l = l.strip()
            if l.startswith(">"): n = l[1:].split()[0]; d[n] = []
            elif n is not None: d[n].append(l)
    except IsADirectoryError: return {}
    return {k: "".join(v).replace("-", "").replace(".", "").upper().rstrip("*") for k, v in d.items()}
seqs = {}
for g in REJ:
    d, pre = SP[g[:7]].split("/")
    for kind in ("cds", "proteins"):
        for k, v in rf(f"data/genomes/{d}/{pre}_{kind}.fasta").items():
            if re.search(rf"{g}\.\d+$", k.replace("mRNA:", "")): seqs.setdefault(v, (g, kind))
EXPECTED = re.compile(r"table6_branch_subs/README|GAME4_sub0[12]|GAME4/GAME4\.|GAME4_chr8|game4_chr8_original|GAME4_aug28|GAME6_sub01|game17_18_orthology|pathway_ortholog_audit|"
                      r"crossspecies_expression|game4_|GAME4_rerun|game4_identity|mappability_game4|game4_polarize|leadenz/GAME4|fig8_resolving|game17_18_removal/inputs_before|"
                      r"\.withGAME18|GAME2chr10|_chr10\.|GAME2_chr10|torvum_matched\.FitMG94\.local\.GAME2chr10|precorr|game_cophylo|cluster_pull/game/family")
ROOTS = ["results/game_selection", "results/game17_18_removal/supermatrix", "results/game2_torvum_chr7", "results/table6_branch_subs",
         "results/game9_locus", "results/source_data/GAME_candidate_loci.bed", "results/tables/Table_P1_gilo_tissue_expression.tsv",
         "results/tables/Table_P1_game4_crossspecies_expression.tsv", "results/tables/Table_P1_organ_contrast.tsv",
         "results/tables/Table_P1_partition_null.tsv", "results/source_data/organ_contrast_per_snp.tsv"]
files = []
for r in ROOTS:
    files += [r] if os.path.isfile(r) else [f for f in glob.glob(f"{r}/**/*", recursive=True) if os.path.isfile(f)]
RETIRED = re.compile(r"game_selection/GAME18/|_pathway/GAME18/|game9_locus/.*_12|GAME_candidate_loci_12|table6_branch_subs/GAME18\.aln|_pathway/pathway_manifest|selection_writeup")
FAMILY = re.compile(r"game_selection/(GAME2|GAME6|GAME7)/\1\.(cds\.fna|ingroup\.nwk|pep\.aln\.faa|tips\.tsv)$")
SUPERSEDED = re.compile(r"_pathway/GAME7/GAME7\.|GAME7/subtrees/GAME7_sub01/|\.chr10\.")
def status(f):
    if EXPECTED.search(f): return "expected (analysis of the paralog / audit)"
    if RETIRED.search(f): return "retired (GAME18 family, 12-locus GAME9 run, 10-family pathway supermatrix or notes; not in any reported table)"
    if FAMILY.search(f): return "family orthogroup alignment (all members; reported tests use ortholog subsets)"
    if SUPERSEDED.search(f): return "superseded (reported values come from the corrected inputs)"
    return "USED"
hits = []
for f in files:
    if f.endswith((".gz", ".npy", ".npz", ".png", ".pdf", ".tif", ".tiff", ".ckp.gz", ".log", ".err", ".out")): continue
    try: txt = open(f, errors="ignore").read()
    except Exception: continue
    for g in REJ:
        if g in txt: hits.append((f, g, REJ[g], "id", status(f)))
    if txt.startswith(">") or f.endswith((".fna", ".faa", ".fasta", ".fa")):
        for k, v in rf(f).items():
            if v in seqs:
                g, kind = seqs[v]; hits.append((f, g, REJ[g], f"sequence ({kind}) as '{k}'", status(f)))
with open("results/game17_18_removal/nonortholog_scan.tsv", "w") as fh:
    fh.write("file\tgene\twhat\tmatch\tstatus\n"); [fh.write("\t".join(h) + "\n") for h in sorted(set(hits))]
chk = sorted({h for h in hits if h[4] == "USED"})
import collections
print(len(files), "files scanned;", len(set(hits)), "hits;", len(chk), "still USED"); print(collections.Counter(h[4] for h in set(hits)))
for h in chk: print("\t".join(h))
