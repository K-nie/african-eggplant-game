#!/bin/bash
# Identify which Y11 genes are NLRs, so the load pipeline (scripts/33_nlr_load_metric.py)
# can split NLR vs control on the Y11-mapped resequencing panel. The assembly-space
# NLR scan (cluster/nlr_scan.sh) lives in Saethiopicum/Sanguivi/... coordinates and
# does NOT carry over to Y11 gene models -- so we re-run the identical domain model
# and thresholds against Y11 and emit a Y11 gene-id list.
#
# Same recipe as nlr_scan.sh: hmmsearch --cut_ga (Pfam gathering thresholds) for
# NB-ARC (PF00931) plus TIR/RPW8/LRR; NB-ARC presence = NLR candidate; class TNL
# (TIR), RNL (RPW8), else CNL/other. Only the target changes.
#
# Output: config/Y11_nlr_gene_ids.txt  (unique gene ids, one per line -- what the
# pull script fetches and script 33 reads) and nlr/out/Y11_nlr_genes.tsv (class +
# transcript provenance).
set -euo pipefail
B=/home/glbrc.org/narhmadey/projects/eggplant
HMMSEARCH=/home/glbrc.org/narhmadey/.conda/envs/myconote/bin/hmmsearch
PY=/home/glbrc.org/narhmadey/.conda/envs/phylo_env/bin/python
GFFREAD="${GFFREAD:-/home/glbrc.org/narhmadey/.conda/envs/myconote/bin/gffread}"
HMM=$B/nlr/hmm
G=$B/data/genomes
OUT=$B/nlr/out; mkdir -p "$OUT"
CFG=$B/config; mkdir -p "$CFG"
T="${OMP_NUM_THREADS:-4}"

# --- 1. Y11 proteome: use a shipped protein FASTA if present, else derive it ---
PROT=""
for cand in Y11.faa Y11.pep.fa Y11_proteins.fasta Y11.protein.fa Y11_pep.fasta; do
    [ -f "$G/$cand" ] && PROT="$G/$cand" && break
done
if [ -z "$PROT" ]; then
    [ -f "$G/Y11.gff3" ] || { echo "ERROR: no Y11 proteome and no $G/Y11.gff3 to derive one" >&2; exit 2; }
    [ -f "$G/Y11.fna" ]  || { echo "ERROR: need $G/Y11.fna to derive the proteome" >&2; exit 2; }
    command -v "$GFFREAD" >/dev/null 2>&1 || { echo "ERROR: gffread not found at $GFFREAD (set \$GFFREAD)" >&2; exit 2; }
    PROT="$OUT/Y11.faa"
    echo "-- deriving Y11 proteome with gffread"
    "$GFFREAD" "$G/Y11.gff3" -g "$G/Y11.fna" -y "$PROT"
fi
echo "-- proteome: $PROT ($(grep -c '^>' "$PROT") sequences)"

# --- 2. domain scans (identical accessions + thresholds to the assembly scan) ---
declare -A DOM=( [NB-ARC]=PF00931 [TIR]=PF01582 [RPW8]=PF05659 [LRR1]=PF00560 [LRR4]=PF12799 [LRR8]=PF13855 )
for d in "${!DOM[@]}"; do
    "$HMMSEARCH" --cut_ga --cpu "$T" --domtblout "$OUT/Y11.${d}.domtbl" \
        "$HMM/${DOM[$d]}.hmm" "$PROT" >/dev/null
done

# --- 3. classify hits + map transcript -> gene id -> Y11_nlr_gene_ids.txt ---
"$PY" - "$OUT" "$G/Y11.gff3" "$CFG" <<'PY'
import sys, os, collections
out, gff, cfg = sys.argv[1], sys.argv[2], sys.argv[3]

# transcript(mRNA) id -> gene id, and the set of gene ids, from the GFF
tx2gene, gene_ids = {}, set()
if os.path.exists(gff):
    for ln in open(gff):
        if ln.startswith("#"):
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        kv = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        if f[2] == "gene":
            gene_ids.add(kv.get("ID", ""))
        elif f[2] in ("mRNA", "transcript"):
            tx2gene[kv.get("ID", "")] = kv.get("Parent", kv.get("ID", ""))

def gene_of(tx):
    if tx in tx2gene:
        return tx2gene[tx]
    stem = tx.rsplit(".", 1)[0]        # strip an isoform suffix (.1) if present
    if stem in gene_ids:
        return stem
    return tx                          # last resort: id is already gene-level

def hits(dom):
    p = f"{out}/Y11.{dom}.domtbl"; s = set()
    if os.path.exists(p):
        for ln in open(p):
            if not ln.startswith("#"):
                s.add(ln.split()[0])   # target name = protein/transcript id
    return s

nbarc = hits("NB-ARC")
tir, rpw8 = hits("TIR"), hits("RPW8")
lrr = hits("LRR1") | hits("LRR4") | hits("LRR8")

gene_cls, counts = {}, collections.Counter()
rows = []
for tx in sorted(nbarc):
    hT, hR, hL = tx in tir, tx in rpw8, tx in lrr
    cls = "TNL" if hT else ("RNL" if hR else "CNL/other")
    g = gene_of(tx)
    rows.append((g, tx, cls, int(hT), int(hR), int(hL)))
    # a gene is TNL/RNL if any of its transcripts is; NLR if any transcript has NB-ARC
    prev = gene_cls.get(g)
    if prev is None or (prev == "CNL/other" and cls != "CNL/other"):
        gene_cls[g] = cls

with open(f"{out}/Y11_nlr_genes.tsv", "w") as fh:
    fh.write("gene\ttranscript\tclass\thas_TIR\thas_RPW8\thas_LRR\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")

genes_sorted = sorted(gene_cls)
with open(f"{cfg}/Y11_nlr_gene_ids.txt", "w") as fh:
    for g in genes_sorted:
        fh.write(g + "\n")

for g in genes_sorted:
    counts[gene_cls[g]] += 1
print("Y11 NLR genes:", len(genes_sorted), "|", dict(counts))
print("wrote", f"{cfg}/Y11_nlr_gene_ids.txt", "and", f"{out}/Y11_nlr_genes.tsv")
PY
echo "DONE_NLR_Y11 $(date)"
