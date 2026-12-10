#!/usr/bin/env python3
"""Run the label-audit chain (S23-S27, Fig 9) in a sandbox, for the multi-identifier fix of 2026-12-07.

  A  original recipes + ORIGINAL code (git HEAD scripts)       -> must reproduce the published S23-S27 exactly
  B  original recipes + fixed code (multi-identifier fix)      -> isolates the effect of the bug
  C  uniform recipe   + fixed code, synteny built on the Mac   -> the numbers for the paper
  Ccl  as C with the anguivi/macrocarpon/torvum synteny built on the cluster   -> platform check

Recipes (inputs, built beforehand; see results/phase1b_pangenome/README_label_audit_fix.md):
  aeth<->tomato synteny      committed docs/manuscript/tbtools_inputs/synteny/aeth_tomato.collinearity (all chains)
  best-hit search            DIAMOND 2.2.5, original command (pg_orig_a5b_diamond.sh)          (all chains)
  ang/mac/tor synteny  A, B  MCScanX on the 2.2.5 genome-vs-tomato hits (pg_orig_mcscanx_3genomes.py)
                       C/Ccl DIAMOND 2.1.24 genome+tomato all-vs-all + MCScanX, the recipe of the committed aeth
                             file (pg_synteny_allvsall.sh); C on the Mac, Ccl on GLBRC HTCondor (synteny_c.sub)
  Pfam domains               hmmsearch --cut_ga, HMMER 3.4, Pfam-A (53,275 models)               (all chains)
  gene FST                   per-gene table from pg_a5_h3_fst.py (cluster job), class-independent (all chains)

Script copies are path-redirected (RES -> sandbox/res, SC -> chain inputs, PLOS/figures/source_data -> sandbox/out);
logic is untouched. Real output locations are md5-snapshotted before and after and must not change.
The S24 build replays its recorded history: A5b table -> syn_block_class (2026-11-15 21:51, recovered) -> S24 write
(2026-11-15 22:08, recovered) -> pg_s24_fulllen_hmm_apply.py (11-16) -> reconcile_supp_tables_2026-12-03.py (S24 part).
Usage: pg_run_chain.py A|B|C|Ccl
"""
import sys, re, subprocess, pathlib, shutil, hashlib, json, os
CH = sys.argv[1]; assert CH in ("A", "B", "C", "Ccl")
ROOT = pathlib.Path(__file__).resolve().parents[2]
PG = ROOT / "results/phase1b_pangenome"
BASE = PG / "_chains" / CH
SCR, RES, OUT = BASE / "scripts", BASE / "res", BASE / "out"
SC = PG / {"A": "_chainAB_inputs", "B": "_chainAB_inputs", "C": "_label_audit_inputs", "Ccl": "_chainC_inputs_cluster"}[CH]
PY = "python"
PIPE = ["pg_common", "pg_labels", "pg_a5_label_audit", "pg_a5b_label_choice", "pg_a5b_fulllen_hmm", "pg_a5c_margins",
        "pg_a5d_block_ks", "pg_a6_copy_choice", "pg_s24_fulllen_hmm_apply", "pg_build_s27", "pg_fig9_label_audit",
        "pg_a5_h3_fst"]
GUARD = [ROOT / "results/phase1b_pangenome", ROOT / "docs/manuscript/PLOS_supporting_datasets", ROOT / "results/figures",
         ROOT / "results/source_data", ROOT / "results/supplementary", ROOT / "docs/manuscript/upload_v2",
         ROOT / "submission"]

def snapshot():
    h = {}
    for d in GUARD:
        if not d.exists(): continue
        for p in d.rglob("*"):
            if p.is_file() and "_chains" not in p.parts and "_chainAB_inputs" not in p.parts \
               and not any(x.startswith(("_chainC", "_pfam", "_h3_cluster", "_power")) for x in p.parts) and "_rebuild_inputs" not in p.parts and "_label_audit_inputs" not in p.parts and "_baseline_oldlogic" not in p.parts:
                h[str(p)] = (p.stat().st_size, p.stat().st_mtime_ns)
    return h

def source(name, where):
    if CH == "A":
        r = subprocess.run(["git", "show", f"HEAD:{where}"], cwd=ROOT, capture_output=True, text=True)
        if r.returncode == 0: return r.stdout
        if name == "pg_labels": return None                         # did not exist at HEAD
        raise SystemExit(f"{where} not in HEAD")
    return (ROOT / where).read_text()

def redirect(s):
    s = s.replace("pathlib.Path(__file__).resolve().parents[2]", f'pathlib.Path("{ROOT}")')
    s = s.replace("pathlib.Path(__file__).resolve().parents[1]", f'pathlib.Path("{ROOT}")')
    s = re.sub(r'SC\s*=\s*pathlib\.Path\("/private/tmp/[^"]*"\s*(\n\s*"[^"]*")?\)', f'SC=pathlib.Path("{SC}")', s)
    s = re.sub(r'SC\s*=\s*ROOT\s*/\s*"results/phase1b_pangenome/_[A-Za-z_]+"', f'SC=pathlib.Path("{SC}")', s)
    s = re.sub(r'ROOT\s*/\s*"results/phase1b_pangenome"', f'pathlib.Path("{RES}")', s)
    for pre in ("docs/manuscript/PLOS_supporting_datasets", "results/figures", "results/source_data"):
        s = re.sub(r'ROOT\s*/\s*"' + re.escape(pre) + r'/([^"]+)"', lambda m: f'pathlib.Path("{OUT}")/"{m.group(1)}"', s)
        s = re.sub(r'ROOT\s*/\s*"' + re.escape(pre) + r'"', f'pathlib.Path("{OUT}")', s)
    # plain relative literals (recovered transcript scripts run with cwd = analysis root)
    s = s.replace('"results/phase1b_pangenome/', f'"{RES}/').replace('"docs/manuscript/PLOS_supporting_datasets/', f'"{OUT}/')
    return s

def write(name, text):
    (SCR / f"{name}.py").write_text(redirect(text))

def run(name, *args):
    print(f"[{CH}] {name} {' '.join(args)}", flush=True)
    r = subprocess.run([PY, str(SCR / f"{name}.py"), *args], cwd=ROOT, capture_output=True, text=True)
    (BASE / "logs").mkdir(exist_ok=True); (BASE / "logs" / f"{name}.log").write_text(r.stdout + r.stderr)
    if r.returncode != 0: raise SystemExit(f"[{CH}] {name} failed:\n{(r.stdout + r.stderr)[-1500:]}")

# ---------------- sandbox ----------------
if BASE.exists(): shutil.rmtree(BASE)
for d in (SCR, RES, OUT): d.mkdir(parents=True)
for n in PIPE:
    t = source(n, f"scripts/phase1b_pangenome/{n}.py")
    if t is not None: write(n, t)
rec = source("reconcile", "scripts/reconcile_supp_tables_2026-12-03.py") if CH == "A" else (ROOT / "scripts/reconcile_supp_tables_2026-12-03.py").read_text()
write("reconcile_s24", rec.split("# ================= S3 / P1S3 rebuild")[0])        # S24 part only
for n in ("pg_orig_a5b_synblock", "pg_orig_s24_write", "pg_package_s23_s25_s26", "pg_h3_from_pergene", "pg_s24_header"):
    write(n, (ROOT / f"scripts/phase1b_pangenome/{n}.py").read_text())
for f in ("per_gene_snpcount.json",):                                                # read-only RES input
    shutil.copy(PG / f, RES / f)
left = [l for p in SCR.glob("*.py") for l in p.read_text().splitlines()
        if re.search(r'ROOT\s*/\s*"(results/phase1b_pangenome|docs/manuscript/PLOS|results/figures|results/source_data)', l)
        or "/private/tmp/" in l]
assert not left, f"unredirected paths: {left[:3]}"

before = snapshot()
run("pg_a5_label_audit")
run("pg_h3_from_pergene", str(SCR / "pg_a5_h3_fst.py"), str(PG / "_h3_cluster/a5_h3_pergene_fst.tsv"), str(PG / "_h3_cluster/a5_h3_fst.json"))
run("pg_a5b_label_choice")
run("pg_a5c_margins")
run("pg_a5d_block_ks")
run("pg_orig_a5b_synblock")
run("pg_orig_s24_write")
run("pg_a5b_fulllen_hmm")
run("pg_s24_fulllen_hmm_apply")
run("pg_a6_copy_choice")
run("pg_build_s27")
run("reconcile_s24")
if CH != "A": run("pg_s24_header", str(OUT / "S24_Dataset.tsv"))                  # clean header (not in A: must match HEAD)
run("pg_fig9_label_audit")
run("pg_package_s23_s25_s26", str(RES), str(OUT))
after = snapshot()
changed = [k for k in set(before) | set(after) if before.get(k) != after.get(k)]
assert not changed, f"chain touched real outputs: {changed[:5]}"
md5 = {p.name: hashlib.md5(p.read_bytes()).hexdigest() for d in (RES, OUT) for p in sorted(d.iterdir()) if p.is_file()}
json.dump(md5, open(BASE / "md5.json", "w"), indent=1)
print(f"[{CH}] done; real outputs untouched ({len(before)} files checked)")
