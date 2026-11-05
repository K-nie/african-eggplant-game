#!/usr/bin/env python
"""Normalize integer count columns in shipped TSV tables: render whole-number
counts as integers (39435) rather than pandas float defaults (39435.0).

Conservative, idempotent, column-level rule. A column is rewritten only when
BOTH hold:
  (1) every non-empty cell is an integer-valued number (matches -?\\d+ or -?\\d+.0+),
      i.e. the column carries no genuine fractional value; and
  (2) the header does NOT look like a decimal-by-nature field (percentage, ratio,
      correlation r, normalized distance, bootstrap mean, pLDDT, Mb, rate, ...).

This protects measurement/percentage columns whose values happen to be whole in
some rows (e.g. Assembly_size_Mb 1095.0 beside 1102.2, mean_UFBoot 99.0 beside
87.7, normRF all 0.0) — those keep their decimals for column consistency. Only
true count columns (gene / mRNA / transcript / protein counts) are converted.

Leading '#' comment lines and the header line are preserved verbatim. Files are
only rewritten when a cell actually changes. Run with --apply to write; default
is a dry-run report.
"""
import argparse
import re
import sys
from pathlib import Path

INT_CELL = re.compile(r"^-?\d+(?:\.0+)?$")          # 39435  or  39435.0
FLOAT_INT_FORM = re.compile(r"^-?\d+\.0+$")          # only the .0 form
# header substrings/patterns that mark a decimal-by-nature column -> never convert
DECIMAL_HEADER = re.compile(
    r"(pct|percent|ratio|rate|_r$|corr|pearson|spearman|normRF|plddt|_Mb$|"
    r"Mb$|mean_|_BS$|UFBoot|coeff|prop|fraction|freq|delta|dN|dS|omega|pval|"
    r"p_value|qval|_q$|ddg|destab)",
    re.IGNORECASE,
)


def normalize(path: Path):
    lines = path.read_text().split("\n")
    # trailing empty line from split; remember whether file ended in newline
    trailing_nl = lines and lines[-1] == ""
    if trailing_nl:
        lines = lines[:-1]

    comments = []
    i = 0
    while i < len(lines) and lines[i].startswith("#"):
        comments.append(lines[i]); i += 1
    if i >= len(lines):
        return None
    header = lines[i].split("\t")
    data = [ln.split("\t") for ln in lines[i + 1:]]

    ncol = len(header)
    changed_cols = []
    for c in range(ncol):
        name = header[c].strip()
        if DECIMAL_HEADER.search(name):
            continue
        col = [row[c] for row in data if c < len(row)]
        nonempty = [v for v in col if v.strip() != ""]
        if not nonempty:
            continue
        if not all(INT_CELL.match(v.strip()) for v in nonempty):
            continue
        if not any(FLOAT_INT_FORM.match(v.strip()) for v in nonempty):
            continue  # already clean; nothing to do
        # convert this column
        for row in data:
            if c < len(row) and FLOAT_INT_FORM.match(row[c].strip()):
                row[c] = str(int(float(row[c])))
        changed_cols.append(name)

    if not changed_cols:
        return []

    out = comments + ["\t".join(header)] + ["\t".join(r) for r in data]
    text = "\n".join(out) + ("\n" if trailing_nl else "")
    path.write_text(text)
    return changed_cols


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("paths", nargs="+")
    ap.add_argument("--apply", action="store_true", help="write changes (default: dry-run)")
    args = ap.parse_args()

    for p in args.paths:
        path = Path(p)
        if not path.exists():
            print(f"MISSING  {p}"); continue
        if not args.apply:
            # dry-run: operate on a copy of the text, don't write
            orig = path.read_text()
            res = normalize(path)
            new = path.read_text()
            if res:
                path.write_text(orig)  # restore
                print(f"WOULD-FIX {p}: {', '.join(res)}")
            else:
                print(f"ok        {p}")
        else:
            res = normalize(path)
            if res:
                print(f"FIXED    {p}: {', '.join(res)}")
            elif res == []:
                print(f"ok       {p}")
            else:
                print(f"skip     {p} (no header)")


if __name__ == "__main__":
    main()
