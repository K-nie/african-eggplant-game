#!/usr/bin/env python3
"""
A5 (Gate A5) — genome-wide audit of annotation-transferred orthology.
Preregistered in 35_preregistration.md (A5). Part 1: classification + controls + H1 + H2.
H3 (Gilo-Shum FST) is added by pg_a5_h3_fst.py (fills the FST column + the H3 Fisher test).

How often does the GFF `sollyc4.0_ID` (DIAMOND best-hit transfer) point to a non-syntenic tomato gene,
and what does that do to downstream signals?

Classification (MCScanX anchors = the syntenic-ortholog calls):
  CONCORDANT  — gene is an ae<->sl collinear anchor AND a syntenic tomato partner == its sollyc4.0_ID label.
  DISCORDANT  — gene is an anchor but NO syntenic partner matches the label (different gene or chromosome).
  UNRESOLVED  — gene is in no ae<->sl collinear block.

Inputs : data/genomes/aethiopicum/Saethiopicum_genes.gff3 (labels + Pfam),
         docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity (MCScanX, defaults -s5 -m25 = S22),
         data/pangenome_expression/Saet3_TPM_counts.csv (max TPM, organ-agnostic).
Outputs: results/phase1b_pangenome/Table_A5_label_audit.tsv , a5_label_audit.json
Tools  : python3 + scipy (env eggplant-phase1). Seed 20261115 (no randomness; stated for the record).
"""
import re, csv, json, os, collections, pathlib
from scipy.stats import fisher_exact

ROOT = pathlib.Path(__file__).resolve().parents[2]
GFF = ROOT / "data/genomes/aethiopicum/Saethiopicum_genes.gff3"
COLL = ROOT / "docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity"
TPM = ROOT / "data/pangenome_expression/Saet3_TPM_counts.csv"
RES = ROOT / "results/phase1b_pangenome"
PF_P450, PF_UGT = "PF00067", "PF00201"

def strip_ver(s): return re.sub(r"(\.\d+)+$", "", s.strip())   # strip ALL version suffixes (.5.1 -> base)
def ids_of(raw):  # a sollyc4.0_ID value may list several identifiers ("Solyc07g062510.2, Solyc07g062520")
    return [strip_ver(x) for x in raw.split(",") if x.strip()]
def tom_chr(solyc):  # Solyc02g065670 -> 02
    m = re.match(r"Solyc(\d+)g", solyc); return m.group(1) if m else None

# --- 1. GFF: labelled genes ---
genes = {}          # gene_id -> dict(chr,start,end,label,label_chr,pfam set)
label_to_genes = collections.defaultdict(list)
for line in open(GFF):
    if "\tgene\t" not in line: continue
    f = line.rstrip("\n").split("\t")
    attr = f[8]
    gid = re.search(r"ID=gene:([^;]+)", attr)
    lab = re.search(r"sollyc4\.0_ID=([^;]+)", attr)
    if not gid or not lab: continue
    gid = gid.group(1); ids = ids_of(lab.group(1)); label = ", ".join(ids)
    pf = set(re.findall(r"Pfam:(PF\d+)", attr))
    genes[gid] = dict(chr=f[0], start=int(f[3]), end=int(f[4]), label=label, ids=set(ids),
                      label_chr=tom_chr(ids[0]), pfam=pf)
    for i in ids:                       # each identifier indexes the gene (multi-identifier genes in every group)
        label_to_genes[i].append(gid)

# --- 2. collinearity: ae<->sl anchor pairs ---
syn = collections.defaultdict(set)   # aeth_gene -> set((tomato_gene, block_id))
block_pair = {}
cur_block = None; cur_is_cross = False
for line in open(COLL):
    m = re.match(r"## Alignment (\d+):.* (ae\d+)&(sl\d+|ae\d+)", line)
    if m:
        cur_block = m.group(1)
        cur_is_cross = m.group(3).startswith("sl")
        continue
    if not cur_is_cross: continue
    am = re.match(r"\s*\d+-\s*\d+:\s+(\S+)\s+(\S+)", line)
    if not am: continue
    g1, g2 = am.group(1), am.group(2)
    ae = g1 if g1.startswith("Solaet3") else (g2 if g2.startswith("Solaet3") else None)
    sl = g1 if g1.startswith("Solyc") else (g2 if g2.startswith("Solyc") else None)
    if ae and sl:
        syn[ae].add((strip_ver(sl), cur_block))

# --- 3. TPM max per gene (organ-agnostic) ---
maxtpm = {}
with open(TPM) as fh:
    fh.readline()
    for line in fh:
        f = line.rstrip("\n").split(",")
        try: maxtpm[f[0]] = max(float(x) for x in f[1:])
        except: pass

# --- 4. classify ---
def classify(gid):
    g = genes[gid]; partners = syn.get(gid)
    if not partners:
        return "UNRESOLVED", "", ""
    labels = {p[0] for p in partners}
    hit = sorted(g["ids"] & labels)     # CONCORDANT if a syntenic partner matches ANY of the gene's identifiers
    if hit:
        blk = next(b for (t, b) in sorted(partners) if t == hit[0])
        return "CONCORDANT", hit[0], blk
    # discordant: report the top syntenic partner (first) + block
    t, blk = sorted(partners)[0]
    return "DISCORDANT", t, blk

rows = []
for gid, g in genes.items():
    cls, partner, blk = classify(gid)
    is_specialised = bool(g["pfam"] & {PF_P450, PF_UGT})
    rows.append(dict(gene=gid, label=g["label"], cls=cls, block=blk, syn_partner=partner,
                     pfam=";".join(sorted(g["pfam"])) or "-",
                     specialised=is_specialised, multi_label=any(len(label_to_genes[i]) > 1 for i in g["ids"]),
                     maxtpm=maxtpm.get(gid)))

# --- 5. positive controls (report BEFORE genome-wide) ---
controls = {}
for name, gid in [("GAME4_chr10", "Solaet3_10g021600"), ("GAME4_chr8", "Solaet3_08g005700")]:
    if gid in genes:
        cls, partner, blk = classify(gid)
        controls[name] = dict(gene=gid, label=genes[gid]["label"], cls=cls, syn_partner=partner, block=blk)
    else:
        controls[name] = dict(gene=gid, cls="GENE_NOT_FOUND")

# --- genome-wide rates ---
n = len(rows); cnt = collections.Counter(r["cls"] for r in rows)
multi = sum(1 for lab, gs in label_to_genes.items() if len(gs) > 1)

def fisher2x2(a, b, c, d):
    orr, p = fisher_exact([[a, b], [c, d]])
    # Haldane-Anscombe CI
    import math
    aa, bb, cc, dd = a + .5, b + .5, c + .5, d + .5
    lor = math.log((aa * dd) / (bb * cc)); se = math.sqrt(1/aa + 1/bb + 1/cc + 1/dd)
    return orr, p, (math.exp(lor - 1.96 * se), math.exp(lor + 1.96 * se))

# H1: DISCORDANT enriched in specialised (p450/UDPGT) vs rest
disc = lambda r: r["cls"] == "DISCORDANT"
a = sum(1 for r in rows if r["specialised"] and disc(r))
b = sum(1 for r in rows if r["specialised"] and not disc(r))
c = sum(1 for r in rows if not r["specialised"] and disc(r))
d = sum(1 for r in rows if not r["specialised"] and not disc(r))
h1_or, h1_p, h1_ci = fisher2x2(a, b, c, d)

# H2: DISCORDANT more often silent (maxTPM<1) than CONCORDANT (exclude UNRESOLVED, exclude genes w/o TPM)
def silent(r): return r["maxtpm"] is not None and r["maxtpm"] < 1
hd = [r for r in rows if r["cls"] == "DISCORDANT" and r["maxtpm"] is not None]
hc = [r for r in rows if r["cls"] == "CONCORDANT" and r["maxtpm"] is not None]
a2 = sum(silent(r) for r in hd); b2 = len(hd) - a2
c2 = sum(silent(r) for r in hc); d2 = len(hc) - c2
h2_or, h2_p, h2_ci = fisher2x2(a2, b2, c2, d2)

# --- write table ---
RES.mkdir(parents=True, exist_ok=True)
with open(RES / "Table_A5_label_audit.tsv", "w") as fh:
    fh.write("# A5 genome-wide label audit (sollyc4.0_ID vs MCScanX syntenic ortholog). FST filled by pg_a5_h3_fst.py.\n")
    fh.write("gene\tlabel\tclass\tblock\tsyn_tomato_partner\tpfam\tspecialised\ttandem_flag\tmax_tpm\tgilo_shum_fst\n")
    for r in sorted(rows, key=lambda x: x["gene"]):
        fh.write(f"{r['gene']}\t{r['label']}\t{r['cls']}\t{r['block']}\t{r['syn_partner']}\t{r['pfam']}"
                 f"\t{'Y' if r['specialised'] else 'N'}\t{'multilabel' if r['multi_label'] else '-'}"
                 f"\t{'' if r['maxtpm'] is None else round(r['maxtpm'],3)}\tNA\n")

summary = dict(
    n_labelled_genes=n, class_counts=dict(cnt),
    discordant_rate=round(cnt["DISCORDANT"]/n, 4), unresolved_rate=round(cnt["UNRESOLVED"]/n, 4),
    one_to_many_labels=multi,
    positive_controls=controls,
    H1_specialised_discordant=dict(table=[a, b, c, d], OR=round(h1_or,3), p=h1_p, CI95=[round(x,3) for x in h1_ci],
        note="specialised = Pfam p450(PF00067) or UDPGT(PF00201); MCScanX .tandem file ABSENT, tandem members not added"),
    H2_discordant_silent=dict(table=[a2, b2, c2, d2], OR=round(h2_or,3), p=h2_p, CI95=[round(x,3) for x in h2_ci]),
)
json.dump(summary, open(RES / "a5_label_audit.json", "w"), indent=2, default=str)

print("=== A5 — genome-wide label audit ===")
print("POSITIVE CONTROLS (report first):")
for k, v in controls.items(): print(f"  {k}: {v['gene']} label={v.get('label')} -> {v['cls']} (syn={v.get('syn_partner')}, block {v.get('block')})")
print(f"\nLabelled genes: {n}")
for k in ("CONCORDANT","DISCORDANT","UNRESOLVED"): print(f"  {k}: {cnt[k]} ({100*cnt[k]/n:.1f}%)")
print(f"  one-to-many labels (sollyc4.0_ID on >1 gene): {multi}")
print(f"\nH1 specialised-vs-rest DISCORDANT: table[sp_disc,sp_ok,rest_disc,rest_ok]={[a,b,c,d]} OR={h1_or:.2f} CI={tuple(round(x,2) for x in h1_ci)} p={h1_p:.2e}")
print(f"H2 discordant-vs-concordant silent: table={[a2,b2,c2,d2]} OR={h2_or:.2f} CI={tuple(round(x,2) for x in h2_ci)} p={h2_p:.2e}")
