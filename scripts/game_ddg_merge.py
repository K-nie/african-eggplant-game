#!/usr/bin/env python
"""Merge the two lead-enzyme ddG predictors for one GAME family onto a single signed
table and flag the confident structural-consequence calls (both predictors
destabilising).

Predictor 1 — ThermoMPNN: a full site-saturation CSV (columns include ddG_pred,
position [0-based residue index], wildtype, mutation). ddG_pred > 0 = destabilising
(kcal/mol). Our substitutions use 1-based WT-scaffold positions, so the ThermoMPNN
0-based `position` maps as our_pos = position + 1.

Predictor 2 — ProteinMPNN zero-shot: our-mutation TSV (mutation, llr, pmpnn_destab,
wt_match). pmpnn_destab > 0 = disfavoured/destabilising.

Confident call (both_destab=1): ThermoMPNN ddG >= DDG_KCAL AND ProteinMPNN
pmpnn_destab >= PMPNN_LLR.

Re-runnable locally to regenerate the merged table from the two raw predictor outputs
pulled back from the cluster.
"""
from __future__ import annotations
import argparse
import csv
import re
from pathlib import Path

MUT_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$")
DDG_KCAL = 1.0     # ThermoMPNN destabilising threshold (kcal/mol)
PMPNN_LLR = 2.0    # ProteinMPNN disfavoured threshold (nats; ~7x less probable)


def read_mutations(path: Path):
    out = []
    for ln in path.read_text().splitlines():
        if MUT_RE.match(ln.strip()):
            out.append(ln.strip())
    return out


def parse_thermompnn(path: Path):
    """Return {mutation_string -> ddG_pred} keyed on our 1-based positions."""
    scores = {}
    if path is None or not Path(path).exists():
        return scores
    with open(path) as fh:
        rdr = csv.DictReader(fh)
        if not rdr.fieldnames:
            return scores
        for row in rdr:
            try:
                pos0 = int(float(row["position"]))
                wt = (row["wildtype"] or "").strip()
                mut = (row["mutation"] or "").strip()
                ddg = float(row["ddG_pred"])
            except (KeyError, ValueError, TypeError):
                continue
            scores[f"{wt}{pos0 + 1}{mut}"] = ddg   # 0-based -> 1-based
    return scores


def parse_pmpnn(path: Path):
    scores = {}
    if path is None or not Path(path).exists():
        return scores
    with open(path) as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        for row in rdr:
            m = (row.get("mutation") or "").strip()
            v = row.get("pmpnn_destab")
            if MUT_RE.match(m) and v not in (None, "", "NA"):
                try:
                    scores[m] = float(v)
                except ValueError:
                    pass
    return scores


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--family", required=True)
    ap.add_argument("--mutations", required=True, type=Path)
    ap.add_argument("--thermompnn", type=Path)
    ap.add_argument("--pmpnn", type=Path)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()

    muts = read_mutations(a.mutations)
    tm = parse_thermompnn(a.thermompnn)
    pm = parse_pmpnn(a.pmpnn)

    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w") as o:
        o.write("# ddg_thermompnn kcal/mol (>0 destabilising); pmpnn_destab nats "
                "(>0 disfavoured). both_destab=1 -> ThermoMPNN >= "
                f"{DDG_KCAL} AND ProteinMPNN >= {PMPNN_LLR}\n")
        o.write("family\tmutation\tddg_thermompnn\tpmpnn_destab\tboth_destab\n")
        for m in muts:
            t = tm.get(m)
            p = pm.get(m)
            both = int(t is not None and p is not None
                       and t >= DDG_KCAL and p >= PMPNN_LLR)
            ts = f"{t:.2f}" if t is not None else "NA"
            ps = f"{p:.2f}" if p is not None else "NA"
            o.write(f"{a.family}\t{m}\t{ts}\t{ps}\t{both}\n")
    print(f"[{a.family}] merged {len(muts)} mutations -> {a.out}")


if __name__ == "__main__":
    main()
