#!/usr/bin/env python3
"""Old vs new values for every label-audit number cited in the manuscript text (fix of 2026-12-07).

Columns: published (git-HEAD outputs) | A (original recipes, original code) | B (original recipes, fixed code)
| C (uniform recipe, fixed code). Reads json/tsv outputs only.
Usage: pg_compare_fix.py <dir>... (each dir holds the res/ jsons + S27_Dataset.tsv of one column) with names via
COLS env (default published,A,B,C).
"""
import json, sys, collections, pathlib

def J(d, f):
    p = pathlib.Path(d) / f
    return json.load(open(p)) if p.exists() else None

def s27_stats(path):
    if not path or not pathlib.Path(path).exists(): return {}
    rows = [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("#")]
    h = rows[0]; d = [dict(zip(h, r)) for r in rows[1:]]
    def grp(r):
        k = r["Ks_between_copies"]
        return "undated" if k in ("NA", "") else ("recent" if float(k) < 0.21 else "older")
    def sil(x):
        try: return float(x) < 1
        except: return None
    out = {}
    for g in ("all", "recent", "older", "undated"):
        sub = [r for r in d if g == "all" or grp(r) == g]
        bs = sum(1 for r in sub if sil(r["maxTPM_best"]) and sil(r["maxTPM_syn"]) is False)
        ss = sum(1 for r in sub if sil(r["maxTPM_syn"]) and sil(r["maxTPM_best"]) is False)
        out[g] = (len(sub), ss, bs, collections.Counter(r["structure_departs"] for r in sub))
    return out

def pick(dirs, s27s):
    out = []
    for d, s27 in zip(dirs, s27s):
        a5 = J(d, "a5_label_audit.json") or {}; h3 = J(d, "a5_h3_fst.json") or {}
        b = J(d, "a5b_label_choice.json") or {}; hm = J(d, "a5b_fulllen_hmm.json") or {}
        c = J(d, "a5c_margins.json") or {}; dd = J(d, "a5d_block_ks.json") or {}; a6 = J(d, "a6_copy_choice.json") or {}
        cc = a5.get("class_counts", {}); n = sum(cc.values()) or 1
        lb = b.get("b_label_choice_aethiopicum", {}); ld = c.get("b_crosstab_LD_x_marginbin", {})
        po = dd.get("c_P_best_ne_syntenic_orthologonly", {}); st = s27_stats(s27)
        v = collections.OrderedDict()
        v["class % C/D/U"] = "/".join(f"{100*cc.get(k,0)/n:.1f}" for k in ("CONCORDANT", "DISCORDANT", "UNRESOLVED"))
        v["H2 OR (silent, all)"] = a5.get("H2_discordant_silent", {}).get("OR")
        v["H2 OR (full-length, hmm>=80%)"] = hm.get("H2_fulllength_restricted", {}).get("hmm_cov80", {}).get("fisher_OR")
        v["H1 OR (specialised)"] = a5.get("H1_specialised_discordant", {}).get("OR")
        v["H3 OR (FST outlier)"] = h3.get("OR")
        v["labels >=2 copies, 1 syntenic"] = lb.get("n_labels")
        v["mismatches"] = lb.get("n_mismatch")
        v["P(best != syntenic)"] = lb.get("P_best_ne_syntenic")
        v["best-hit UNRESOLVED (dispersed)"] = sum(x for k, x in ld.items() if k.startswith("UNRESOLVED|")) if ld else None
        v["same orthogroup"] = c.get("d_same_orthogroup", {}).get("same_OG")
        v["margin <1%"] = c.get("a_margin_mismatches", {}).get("frac_lt1pct")
        v["margin median"] = c.get("a_margin_mismatches", {}).get("median")
        v["P_orth aeth/ang/mac/tor"] = "/".join(f"{100*po[g]['P']+1e-9:.1f}" if isinstance(po.get(g), dict) else "NA"
                                              for g in ("aethiopicum", "anguivi", "macrocarpon", "torvum"))
        pg = c.get("e_per_genome", {})
        v["P_all ang/mac/tor"] = "/".join(f"{100*pg[g]['P_best_ne_syntenic']+1e-9:.1f}" if isinstance(pg.get(g), dict) else "NA"
                                         for g in ("anguivi", "macrocarpon", "torvum"))
        v["n_labels_all ang/mac/tor"] = "/".join(str(pg[g]["n_labels"]) if isinstance(pg.get(g), dict) else "NA"
                                         for g in ("anguivi", "macrocarpon", "torvum"))
        v["n_labels_orth aeth/ang/mac/tor"] = "/".join(str(po[g]["n_labels"]) if isinstance(po.get(g), dict) else "NA"
                                         for g in ("aethiopicum", "anguivi", "macrocarpon", "torvum"))
        v["H1 p / H2 p / H3 p"] = f"{a5.get('H1_specialised_discordant',{}).get('p')} / {a5.get('H2_discordant_silent',{}).get('p')} / {h3.get('p')}"
        v["ortholog-block mismatches"] = a6.get("n_pairs")
        v["silent flips (n / rate)"] = f"{a6.get('expression',{}).get('flip')} / {a6.get('expression',{}).get('flip_rate')}"
        v["median TPM fold (both expr.)"] = a6.get("expression", {}).get("both_expr_median_tpm_fold")
        v["syn- vs best-silent: all"] = f"{st['all'][1]} vs {st['all'][2]}" if st else None
        v["syn- vs best-silent: recent"] = f"{st['recent'][1]} vs {st['recent'][2]}" if st else None
        v["syn- vs best-silent: older"] = f"{st['older'][1]} vs {st['older'][2]}" if st else None
        v["dated pairs (recent+older)"] = (st["recent"][0] + st["older"][0]) if st else None
        v["recent pairs"] = st["recent"][0] if st else a6.get("recent_structure", {}).get("n")
        v["FST-outlier flips"] = f"{a6.get('fst',{}).get('flip')}/{a6.get('fst',{}).get('n')}"
        v["omega two-fold"] = f"{a6.get('omega',{}).get('vs_tomato',{}).get('two_fold')}/{a6.get('omega',{}).get('vs_tomato',{}).get('n')}"
        out.append(v)
    return out

if __name__ == "__main__":
    import os
    dirs = sys.argv[1:]; names = os.environ.get("COLS", "published,A,B,C").split(",")[:len(dirs)]
    s27s = [str(pathlib.Path(d) / "S27_Dataset.tsv") for d in dirs]
    cols = pick(dirs, s27s)
    keys = list(cols[0].keys())
    print("metric\t" + "\t".join(names))
    for k in keys:
        print(f"{k}\t" + "\t".join(str(c.get(k)) for c in cols))
