#!/usr/bin/env python3
"""
Gate A1 follow-up (preregistration deviation D1, doc 35): label the pangenome RNA-seq libraries from
SRA submission metadata (BioProject PRJNA1073673) and combine with the A1a marker-gene inference.

The SolPanGenomics TPM matrix headers carry only sample IDs (e.g. Saet-1_S1), but the SRA LibraryName
field carries an explicit organ token per run (e.g. Saet3_apices_5_S5, Saet_leaves_3_S58). We parse that
organ, map each TPM column to its run by the shared (series-tag, replicate, S-number) key, and report:
  - metadata organ coverage per species,
  - agreement between the metadata organ and the A1a inferred label where both exist,
  - union coverage (metadata OR confident inference) for the pre-registered Gate A1 decision rule (>=70%).

Pre-registered thresholds are UNCHANGED (doc 35, deviation D1): a library counts as labelled if it has a
metadata organ OR a confident (non-ambiguous) inferred organ.

Inputs : results/phase1b_pangenome/a1a_tissue_inference.json  (A1a per-library inferred labels)
         <runinfo csv>  (SRA runinfo for PRJNA1073673, RNA-Seq rows)
Outputs: results/phase1b_pangenome/Table_A1a_library_perlibrary.tsv   (per library: metadata/inferred/source)
         results/phase1b_pangenome/a1_metadata_labels.json            (machine-readable summary)
         (the per-species Table_A1a_library_tissue.tsv is updated by the caller/report step)
Tools  : python3 stdlib only. Run 2026-11-14.
"""
import csv, json, re, sys, collections, pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
RES  = ROOT / "results" / "phase1b_pangenome"
RUNINFO = sys.argv[1] if len(sys.argv) > 1 else str(RES / "prjna1073673_runinfo.csv")

# --- organ keyword -> (metadata_organ, prereg_category) : fixed BEFORE counting (deviation D1) ---
# prereg categories: leaf_green, flower, fruit, root, stem_vasc (+ ambiguous). The atlas is a seedling/
# developmental series; apices (shoot apex) and cotyledon have no dedicated prereg category, so they are
# recorded with their own metadata_organ and bucketed conservatively (apex->apex, cotyledon->cotyledon,
# hypocotyl->stem_vasc) and flagged non-leaf. leaf/leaves->leaf_green.
ORGAN_KW = [
    ("apices", "apex", "apex"), ("apex", "apex", "apex"),
    ("cotyledon", "cotyledon", "cotyledon"), ("coty", "cotyledon", "cotyledon"),
    ("hypocotyl", "hypocotyl", "stem_vasc"), ("hypo", "hypocotyl", "stem_vasc"),
    ("flower", "flower", "flower"), ("flow", "flower", "flower"),
    ("leaves", "leaf", "leaf_green"), ("leaf", "leaf", "leaf_green"), ("leav", "leaf", "leaf_green"),
    ("root", "root", "root"), ("fruit", "fruit", "fruit"), ("berry", "fruit", "fruit"),
    ("stem", "stem", "stem_vasc"), ("seedling", "seedling", "stem_vasc"),
]
NON_ORGAN = ("avrrps4", "mgcl2", "_ev_", "pool", "pacbio", "m54333", "_ev", "ev_")

def parse_name(name):
    """Return (series_tag, rep, snum, organ, category) from a TPM col or SRA LibraryName."""
    low = name.lower()
    toks = re.split(r"[_\-]", name)
    series = toks[0]
    sm = re.search(r"(?:^|[_\-])S(\d+)(?:$|[_\-])", name)
    snum = int(sm.group(1)) if sm else None
    rep = None
    for t in toks[1:]:
        if re.fullmatch(r"\d+", t):            # first standalone integer = replicate
            rep = int(t); break
    organ = cat = None
    is_pool = any(k in low for k in NON_ORGAN)
    if not is_pool:
        for kw, org, c in ORGAN_KW:
            if kw in low:
                organ, cat = org, c; break
    return series, rep, snum, organ, cat

# --- load SRA runinfo (RNA only) ---
runs = [r for r in csv.DictReader(open(RUNINFO)) if r["LibrarySource"] == "TRANSCRIPTOMIC"]
# run lookup keyed on (series, rep, snum) and (series, snum)
by_full = {}       # (series,rep,snum) -> set of organs
by_sn   = collections.defaultdict(set)  # (series,snum) -> set of organs
run_rows = []
for r in runs:
    s, rep, sn, org, cat = parse_name(r["LibraryName"])
    run_rows.append(dict(run=r["Run"], ln=r["LibraryName"], sp=r["ScientificName"],
                         biosample=r["BioSample"], series=s, rep=rep, snum=sn, organ=org, cat=cat))
    if org and sn is not None:
        by_full.setdefault((s, rep, sn), set()).add((org, cat))
        by_sn[(s, sn)].add((org, cat))

# --- load A1a inference (per-library inferred labels keyed by TPM column) ---
a1a = json.load(open(RES / "a1a_tissue_inference.json"))

# species-code normalisation so runinfo ScientificName <-> a1a species <-> tpm series align by SERIES tag.
# We match purely on the SERIES tag parsed from the library/column name, so no cross-table code map is needed:
# both the TPM column (Saet-1_S1 -> series 'Saet') and the run LibraryName (Saet_coty_1_S1 -> series 'Saet')
# expose the same series tag. We only need the a1a species label for reporting.

def metadata_organ_for_col(col):
    s, rep, sn, _, _ = parse_name(col)
    if sn is None:
        return None, None, "unparsed"
    cand = by_full.get((s, rep, sn))
    if cand and len(cand) == 1:
        org, cat = next(iter(cand)); return org, cat, "full"
    cand2 = by_sn.get((s, sn))
    if cand2 and len(cand2) == 1:
        org, cat = next(iter(cand2)); return org, cat, "snum"
    if cand2 and len(cand2) > 1:
        return None, None, "ambiguous"
    return None, None, "nomatch"

# inferred category -> canonical for agreement
INF_CANON = {"leaf_green": "leaf_green", "flower": "flower", "fruit": "fruit",
             "root": "root", "stem_vasc": "stem_vasc", "ambiguous": "ambiguous"}

perlib = []
per_sp = {}
MIN_LIB = 4
for entry in a1a:
    sp = entry["species"]; labels = entry.get("labels", {}) or {}
    n_lib = entry.get("n_lib", len(labels))
    rec = dict(species=sp, tpref=entry.get("tpref"), n_lib=n_lib,
               n_meta=0, n_inf_conf=0, n_union=0, n_none=0,
               agree=0, disagree=0, both=0, meta_organs=collections.Counter())
    for col, inf in labels.items():
        m_org, m_cat, how = metadata_organ_for_col(col)
        inf_c = INF_CANON.get(inf, inf)
        has_meta = m_org is not None
        has_inf  = inf not in (None, "ambiguous")
        source = "metadata" if has_meta else ("inferred" if has_inf else "none")
        if has_meta: rec["n_meta"] += 1; rec["meta_organs"][m_org] += 1
        if has_inf:  rec["n_inf_conf"] += 1
        if has_meta or has_inf: rec["n_union"] += 1
        else: rec["n_none"] += 1
        # agreement: only where metadata has a prereg-category equivalent AND inference is confident
        if has_meta and has_inf and m_cat in ("leaf_green", "flower", "fruit", "root", "stem_vasc"):
            rec["both"] += 1
            if m_cat == inf_c: rec["agree"] += 1
            else: rec["disagree"] += 1
        perlib.append(dict(species=sp, library=col, metadata_organ=m_org or "", metadata_cat=m_cat or "",
                           match_how=how, inferred=inf, label_source=source))
    per_sp[sp] = rec

# --- gate coverage over the >=4-lib species (the pre-registered inference set) ---
big = [r for r in per_sp.values() if r["n_lib"] >= MIN_LIB and r["species"] != "Slycopersicum"]
tot_lib = sum(r["n_lib"] for r in big)
tot_cov = sum(r["n_union"] for r in big)
tot_meta = sum(r["n_meta"] for r in big)
tot_agree = sum(r["agree"] for r in big); tot_both = sum(r["both"] for r in big)
cov_pct = 100.0 * tot_cov / tot_lib if tot_lib else 0

# --- write per-library table ---
RES.mkdir(parents=True, exist_ok=True)
with open(RES / "Table_A1a_library_perlibrary.tsv", "w") as fh:
    fh.write("# Gate A1 follow-up: per-library organ labels from SRA metadata (PRJNA1073673 LibraryName) + A1a inference.\n")
    fh.write("# label_source: metadata (SRA LibraryName organ) / inferred (no metadata, confident A1a label) / none.\n")
    fh.write("# metadata_cat buckets apex->apex, cotyledon->cotyledon, hypocotyl->stem_vasc (prereg categories), leaf->leaf_green.\n")
    fh.write("species\tlibrary\tmetadata_organ\tmetadata_cat\tmatch_how\tinferred\tlabel_source\n")
    for p in sorted(perlib, key=lambda x: (x["species"], x["library"])):
        fh.write(f"{p['species']}\t{p['library']}\t{p['metadata_organ']}\t{p['metadata_cat']}\t{p['match_how']}\t{p['inferred']}\t{p['label_source']}\n")

summary = dict(
    n_rna_runs=len(runs), n_runs_with_organ=sum(1 for r in run_rows if r["organ"]),
    gate_denominator_libs=tot_lib, union_covered=tot_cov, coverage_pct=round(cov_pct, 1),
    metadata_labelled=tot_meta, agreement_both=tot_both, agreement_match=tot_agree,
    agreement_pct=round(100.0 * tot_agree / tot_both, 1) if tot_both else None,
    per_species={r["species"]: dict(n_lib=r["n_lib"], n_meta=r["n_meta"], n_inf_conf=r["n_inf_conf"],
                                    n_union=r["n_union"], n_none=r["n_none"], cov_pct=round(100.0*r["n_union"]/r["n_lib"],1) if r["n_lib"] else 0,
                                    agree=r["agree"], both=r["both"],
                                    meta_organs=dict(r["meta_organs"]))
                 for r in sorted(per_sp.values(), key=lambda x: -x["n_lib"])},
)
json.dump(summary, open(RES / "a1_metadata_labels.json", "w"), indent=2)

# --- console report ---
print(f"RNA runs: {len(runs)}  | runs with an organ token in LibraryName: {summary['n_runs_with_organ']}")
print(f"\nGate A1 denominator (>=4-lib species, excl tomato): {tot_lib} libraries")
print(f"Union coverage (metadata OR confident inference): {tot_cov}/{tot_lib} = {cov_pct:.1f}%  (threshold 70%)")
print(f"Metadata-labelled: {tot_meta}/{tot_lib} = {100*tot_meta/tot_lib:.1f}%")
if tot_both:
    print(f"Metadata<->inference agreement (prereg-comparable categories): {tot_agree}/{tot_both} = {100*tot_agree/tot_both:.1f}%")
print(f"\n{'species':20} {'nlib':>4} {'meta':>5} {'infC':>5} {'union':>6} {'cov%':>6}  meta_organs")
for r in sorted(big, key=lambda x: -x["n_lib"]):
    mo = ",".join(f"{k}:{v}" for k, v in r["meta_organs"].most_common())
    print(f"{r['species']:20} {r['n_lib']:4d} {r['n_meta']:5d} {r['n_inf_conf']:5d} {r['n_union']:6d} {100*r['n_union']/r['n_lib']:5.0f}%  {mo}")
verdict = "PASS" if cov_pct >= 70 else "RESTRICTED"
print(f"\nGATE A1 (metadata-augmented): union coverage {cov_pct:.1f}% -> {verdict}")
