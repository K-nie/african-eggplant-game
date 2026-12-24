#!/usr/bin/env python3
"""Every table that carries S. macrocarpon-branch substitution counts brought to the STATED RULE of the Methods
(Table 6 = results/table6_branch_subs/Table_branch_substitutions.tsv, mac_branch_resolved: S. macrocarpon differs from
S. aethiopicum + S. anguivi, which agree, and the outgroup carries their residue; third-state sites counted separately,
not assigned). Sites: results/table6_branch_subs/sites.tsv. 2026-12-23.
Rewrites:
  Table_P1_convergence.tsv (n_cols, aeth/mac branch counts; was Fitch with alphabetical tie-break)
  Table_P1_macrocarpon_substitutions.tsv (+ _by_class; was the same Fitch rule)
  Table_P1_game4_macsubs_chr10.tsv (GAME4 site list; was 13 Fitch sites)
  Table_P1_lead_enzyme_variants.tsv (was Fitch on the per-family alignments, GAME4 with the legacy S. torvum chr8
      outgroup = 14 sites); wild_conserved = WT residue shared by S. anguivi and the outgroup (always 1 for a
      resolved site); grantham from scripts/43
  Table_P1_structural_variant_map.tsv + S18 (macrocarpon_branch rows relabelled: resolved / third_state /
      not_assigned under the stated rule; distances unchanged)
Also sets tomato GAME7 = Solyc07g062520 in Table 3 (tsv/xlsx) and the pathway ortholog map."""
import csv, collections, importlib.util, re, subprocess
from pathlib import Path
ROOT = Path(subprocess.run(["git", "rev-parse", "--show-toplevel"], capture_output=True, text=True).stdout.strip())
T6 = ROOT / "results/table6_branch_subs"
FAMS = ["GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11", "SGT1", "SGT2", "SGT3"]
GAME = {"GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11"}
t6 = {r["family"]: r for r in csv.DictReader((l for l in open(T6 / "Table_branch_substitutions.tsv") if not l.startswith("#")), delimiter="\t")}
sites = list(csv.DictReader(open(T6 / "sites.tsv"), delimiter="\t"))
def key(s): return f"{s['aethiopicum']}{s['aeth_residue']}{s['macrocarpon']}"
cls = collections.defaultdict(dict)
for s in sites:
    if s["class"] in ("S. macrocarpon branch", "third state"): cls[s["family"]][key(s)] = "resolved" if s["class"] == "S. macrocarpon branch" else "third_state"
spec = importlib.util.spec_from_file_location("m43", ROOT / "scripts/43_lead_enzyme_variants.py"); m43 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m43)
def rw(path, fn):
    p = ROOT / path; raw = p.read_bytes().decode(); eol = "\r\n" if "\r\n" in raw else "\n"
    p.write_bytes(eol.join(fn(raw.split(eol))).encode())
OUTG = {"GAME4": "tomato+potato", "GAME7": "tomato (Solyc07g062520)", "GAME2": "S. torvum chr7 Soltor1_07g014590 (truncated; 200 columns)"}
mac = {f: int(t6[f]["mac_branch_resolved"]) for f in FAMS}; aeth = {f: int(t6[f]["aeth_terminal"]) for f in FAMS}
third = {f: int(t6[f]["mac_third_state"]) for f in FAMS}
g, st = sum(mac[f] for f in FAMS if f in GAME), sum(mac[f] for f in FAMS if f not in GAME)
# --- Table_P1_convergence
def conv(L):
    out = []
    for l in L:
        f = l.split("\t")
        if l.startswith("# GAME4 = 13") : out.append(f"# STATED RULE (2026-12-23): counts = Table 6 / S34 mac_branch_resolved; third-state sites are not assigned. GAME4 = {mac['GAME4']} on the chr10 ortholog (tomato+potato)."); continue
        if l.startswith("#   Secondary (superseded)"): out.append(f"#   GAME4 chr8 copies under the same rule: {t6['GAME4_chr8']['mac_branch_resolved']} (S. torvum chr8 outgroup); earlier values 13/14 came from Fitch with alphabetical tie-break."); continue
        if l.startswith("#   With GAME4=13"): out.append(f"#   GAME mac total {g} (+ {st} sterol GT = {g + st}); aeth total {sum(aeth.values())}; third-state sites {sum(third.values())} (not assigned)."); continue
        if l.startswith("# GAME4_chr8paralog"): out.append(f"# GAME4_chr8paralog\tsecondary\t-\t0\t{t6['GAME4_chr8']['mac_branch_resolved']}\t-\t-\t-\t-\t-\t-\t(chr8 copies, S. torvum chr8 outgroup, stated rule; NOT the ortholog value)"); continue
        if len(f) > 5 and f[0] in FAMS:
            f[1] = t6[f[0]]["scored_columns"]; f[3] = str(aeth[f[0]]); f[4] = str(mac[f[0]]); l = "\t".join(f)
        out.append(l)
    return out
rw("results/tables/Table_P1_convergence.tsv", conv)
# --- Table_P1_macrocarpon_substitutions
def msub(L):
    out = []
    for l in L:
        f = l.split("\t")
        if len(f) >= 7 and f[0] in FAMS:
            f[4], f[5] = str(aeth[f[0]]), str(mac[f[0]])
            if f[0] in OUTG: f[3] = OUTG[f[0]]
            if f[0] == "GAME4": f[6] = f"chr10 ortholog; stated rule 11 (+6 third-state sites); earlier 13 (Fitch alphabetical) and 14 (chr8/torvum)"
            if f[0] == "GAME7": f[6] = "outgroup tomato GAME7 Solyc07g062520 (2026-12-23; was Solyc07g062510, its tandem neighbour); former S. torvum Soltor1_07g022970 is a Solyc07g055350 paralog"
            if f[0] == "GAME2": f[6] = "S. torvum outgroup = syntenic chr7 copy (2026-12-23; was the chr10 gene Soltor1_10g021360); L296V lies outside the truncated model and is not polarized"
            l = "\t".join(f)
        elif l.startswith("# mac_branch_sub = independent"):
            l = "# mac_branch_sub = S. macrocarpon-branch count under the stated rule (Table 6 / S34 mac_branch_resolved; third-state sites not assigned)."
        out.append(l)
    return out
rw("results/tables/Table_P1_macrocarpon_substitutions.tsv", msub)
with open(ROOT / "results/tables/Table_P1_macrocarpon_substitutions_by_class.tsv", "w") as fh:
    fh.write("# S. macrocarpon-branch coding substitutions by enzyme class, stated rule (Table 6 / S34 mac_branch_resolved).\n")
    fh.write("# GAME4: of 11, positions 220 (L->F) and 337 (N->D) are SHARED with S. aethiopicum PI 441895 (standing variation);\n")
    fh.write("#   position 76 is RECURRENT (macro A->S, Gilo A->P). See Table_P1_game4_shared_sites.tsv.\n")
    fh.write("family\tclass\taeth_branch_sub\tmac_branch_sub\tmac_third_state\n")
    for f in sorted(FAMS, key=lambda x: (x not in GAME, -mac[x])):
        fh.write(f"{f}\t{'GAME' if f in GAME else 'sterol_GT'}\t{aeth[f]}\t{mac[f]}\t{third[f]}\n")
    fh.write(f"# TOTAL mac_branch_sub: GAME={g}, sterol_GT={st}, all={g + st}; third-state (not assigned) {sum(third.values())}\n")
# --- GAME4 site list
g4 = [s for s in sites if s["family"] == "GAME4" and s["class"] in ("S. macrocarpon branch", "third state")]
with open(ROOT / "results/tables/Table_P1_game4_macsubs_chr10.tsv", "w") as fh:
    fh.write("# GAME4 (chr10 Solaet3_10g021600) S. macrocarpon-branch substitutions, tomato+potato-polarised, stated rule (Table 6 / S34).\n")
    fh.write(f"# scored columns = {t6['GAME4']['scored_columns']}; resolved = {mac['GAME4']}; third-state (not assigned) = {third['GAME4']}; S. aethiopicum branch = {aeth['GAME4']}\n")
    fh.write("site\tbranch\tancestral\tderived\toutgroup\n")
    for s in g4:
        fh.write(f"{s['aeth_residue']}\t{'macrocarpon' if s['class'] == 'S. macrocarpon branch' else 'third_state (not assigned)'}\t{s['aethiopicum']}\t{s['macrocarpon']}\t{s['outgroup']}\n")
# --- lead-enzyme variants (stated-rule resolved sites)
old_hdr = [l for l in open(ROOT / "results/tables/Table_P1_lead_enzyme_variants.tsv") if l.startswith("#")]
rows = [(s["family"], int(s["aeth_residue"]), s["aethiopicum"], s["macrocarpon"]) for s in sites if s["family"] in FAMS and s["class"] == "S. macrocarpon branch"]
top = [f for f, _ in sorted(((f, mac[f]) for f in FAMS if f in GAME), key=lambda x: -x[1])[:4]]
with open(ROOT / "results/tables/Table_P1_lead_enzyme_variants.tsv", "w") as fh:
    fh.write(old_hdr[0]); fh.write("# STATED RULE (2026-12-23): sites = Table 6 / S34 resolved S. macrocarpon-branch sites (sites.tsv); wild_conserved=1 -> WT residue shared by S. anguivi AND the outgroup.\n")
    fh.write(f"# fold targets (top 4 by burden): {', '.join(top)}\n")
    fh.write("family\twt_pos\twt_res\tmut_res\tgrantham\twild_conserved\n")
    for f, p, w, m in rows: fh.write(f"{f}\t{p}\t{w}\t{m}\t{m43.grantham(w, m):.1f}\t1\n")
# --- structural variant map + S18: relabel macrocarpon_branch rows
def smap(L):
    out = []; seen = collections.Counter()
    for l in L:
        f = l.split("\t")
        if len(f) > 3 and f[1] in ("macrocarpon_branch", "macrocarpon_third_state", "macrocarpon_not_assigned"):
            c = cls.get(f[0], {}).get(f[2])
            f[1] = {"resolved": "macrocarpon_branch", "third_state": "macrocarpon_third_state"}.get(c, "macrocarpon_not_assigned")
            seen[(f[0], f[1])] += 1; l = "\t".join(f)
        out.append(l)
    smap.seen = seen; return out
for p in ("results/tables/Table_P1_structural_variant_map.tsv", "docs/manuscript/PLOS_supporting_datasets/S18_Dataset.tsv"):
    rw(p, smap)
    if p.endswith("S18_Dataset.tsv"): print("S18 relabel:", dict(smap.seen))
# resolved sites missing from the structural map
mapped = {(l.split("\t")[0], l.split("\t")[2]) for l in open(ROOT / "results/tables/Table_P1_structural_variant_map.tsv") if l.count("\t") > 3}
miss = [(f, f"{w}{p}{m}") for f, p, w, m in rows if (f, f"{w}{p}{m}") not in mapped]
print("resolved sites not in the structural map:", miss)
# --- tomato GAME7 ID
def t3(L):
    out = []
    for l in L:
        f = l.split("\t")
        if f and f[0] == "GAME7":
            f[5] = "Solyc07g062520"
            f[-1] = ("true ortholog = Solyc07g062520 (100% to NP_001352907.1; results/pathway_ortholog_audit), 1:1:1 in aeth/ang/mac; "
                     "Solyc07g062510 is its tandem neighbour. S. torvum has NO full-length GAME7 ortholog (CYP72 fragment array); "
                     "Soltor1_07g022970 is a Solyc07g055350 paralog")
            l = "\t".join(f)
        out.append(l)
    return out
rw("results/tables/Table3_GAME_inventory.tsv", t3)
rw("results/tables/Table_PG1_pathway_ortholog_map.tsv", lambda L: [l.replace("\tGAME7\tcore\tSolyc07g062510\t", "\tGAME7\tcore\tSolyc07g062520\t") for l in L])
print("mac counts:", mac, "GAME", g, "sterol", st, "third", sum(third.values()))
