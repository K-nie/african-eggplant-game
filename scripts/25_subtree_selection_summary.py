#!/usr/bin/env python3
"""Tabulate the ortholog-clean per-subtree selection scan (scripts 19-21 + cluster).

For every <FAM>_sub* under results/game_selection/*/subtrees/ this reads the three
HyPhy JSONs and reports, per subtree:
  BUSTED  gene-wide episodic diversifying selection p
  RELAX   k (relaxation <1 / intensification >1) and LRT p on the {Test}=aeth+mac set
  aBSREL  per-branch episodic selection -- how many branches were tested, how many
          survive correction, and -- the localisation the whole-gene BUSTED cannot
          give -- whether any DOMESTICATED tip branch (aethiopicum__/macrocarpon__) is
          itself flagged, with its corrected p.
Because these subclades are single-copy orthologs (no paralog mixing) dN/dS is
interpretable here; the price is 3-4 taxon trees, so per-subtree power is low and a
null is expected. Stdlib only -- runs after the JSONs are pulled from the cluster.
"""
import json, glob, os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = f"{ROOT}/results/game_selection"
TEST_PREFIX = ("aethiopicum__", "macrocarpon__")   # domesticated tips (CORRECTED 2026-10-09)


def busted_p(path):
    return json.load(open(path))["test results"].get("p-value")


def relax_vals(path):
    tr = json.load(open(path))["test results"]
    return tr.get("p-value"), tr.get("relaxation or intensification parameter")


def absrel_vals(path):
    """-> (n_tested, n_positive, [(dom_tip, corrected_p), ...])."""
    j = json.load(open(path))
    tr = j["test results"]
    ba = j["branch attributes"]["0"]
    dom = [(name, attr.get("Corrected P-value"))
           for name, attr in ba.items() if name.startswith(TEST_PREFIX)]
    return tr.get("tested"), tr.get("positive test results"), dom


def fmt(x, spec=".4g"):
    return "NA" if x is None else format(x, spec)


def main():
    rows = []
    for sd in sorted(glob.glob(f"{BASE}/*/subtrees/*_sub*")):
        if not os.path.isdir(sd):
            continue
        sid = os.path.basename(sd)
        bj, rj, aj = (f"{sd}/{sid}.BUSTED.json", f"{sd}/{sid}.RELAX.json",
                      f"{sd}/{sid}.aBSREL.json")
        r = {"subtree": sid}
        r["busted_p"] = busted_p(bj) if os.path.exists(bj) else None
        r["relax_p"], r["relax_k"] = relax_vals(rj) if os.path.exists(rj) else (None, None)
        if os.path.exists(aj):
            nt, npos, dom = absrel_vals(aj)
            r["absrel_tested"], r["absrel_pos"] = nt, npos
            # domesticated tip branches flagged at corrected p < 0.05
            r["dom_hits"] = [f"{n.split('__')[0]}({fmt(p, '.3g')})"
                             for n, p in dom if p is not None and p < 0.05]
            r["dom_minp"] = min((p for _, p in dom if p is not None), default=None)
        else:
            r["absrel_tested"] = r["absrel_pos"] = r["dom_minp"] = None
            r["dom_hits"] = []
        rows.append(r)

    if not rows:
        print("no subtree JSONs found -- pull results from the cluster first")
        return

    out = f"{BASE}/_pathway/subtree_selection_summary.tsv"
    with open(out, "w") as fh:
        fh.write("subtree\tbusted_p\trelax_p\trelax_k\tabsrel_tested\t"
                 "absrel_positive\tabsrel_dom_minp\tabsrel_dom_hits\n")
        for r in rows:
            fh.write(f"{r['subtree']}\t{fmt(r['busted_p'])}\t{fmt(r['relax_p'])}\t"
                     f"{fmt(r['relax_k'], '.3g')}\t{fmt(r['absrel_tested'], 'd') if r['absrel_tested'] is not None else 'NA'}\t"
                     f"{fmt(r['absrel_pos'], 'd') if r['absrel_pos'] is not None else 'NA'}\t"
                     f"{fmt(r['dom_minp'], '.3g')}\t{','.join(r['dom_hits']) or '-'}\n")
    print(f"wrote {out}\n")

    hdr = (f"{'subtree':16} {'BUSTED p':>9} {'RELAX p':>9} {'RELAX k':>9} "
           f"{'aBSREL+/tested':>14} {'dom tip minp':>12}  dom hits")
    print(hdr); print("-" * len(hdr))
    for r in rows:
        at = "NA" if r["absrel_tested"] is None else f"{r['absrel_pos']}/{r['absrel_tested']}"
        print(f"{r['subtree']:16} {fmt(r['busted_p']):>9} {fmt(r['relax_p']):>9} "
              f"{fmt(r['relax_k'], '.3g'):>9} {at:>14} {fmt(r['dom_minp'], '.3g'):>12}  "
              f"{','.join(r['dom_hits']) or '-'}")


if __name__ == "__main__":
    main()
