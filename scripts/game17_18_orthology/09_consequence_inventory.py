#!/usr/bin/env python3
"""Step 1f: list (do not recompute) every table / result file that uses the GAME17 or GAME18 candidate loci,
by gene ID or by family name. Counts are lines matching each pattern."""
import re, subprocess, collections
IDS = ["Solaet3_07g008740", "Solang8_07g008430", "Solmac3_04g007640", "Soltor1_04g008260",
       "Solaet3_12g007260", "Solang8_12g006750", "Solmac3_12g006910", "Soltor1_04g028260"]
ROOTS = ["results/tables", "results/supplementary", "results/source_data", "results/game_selection", "results/table6_branch_subs",
         "results/game9_locus", "results/cluster_pull/game", "results/phase1b_pangenome", "results/figures", "results/nlr_load",
         "results/protein_features", "docs/manuscript/PLOS_supporting_datasets", "docs/manuscript/manuscript_pass_tables", "figures_G3", "scripts"]
SKIP = re.compile(r"(\.chr8_bak$|/_chain|/_rebuild_inputs|/_label_audit_inputs|/_baseline_oldlogic|/_h3_cluster|/_pfam_cluster|\.domtbl$|\.(fa|faa|fna|fasta|png|pdf|tif|tiff|svg|gz|json)$|/quant/)")
CAT = [(r"Table3_GAME_inventory|game_inventory|game_besthit|Fig11_game_copynumber|copynumber|ortholog_map|ortholog_members|outgroup_audit|anchoring_audit|locus_coordinates|candidate_loci|tomato_anchors|mcscanx_tomato_confirm|synteny_duplication|Table_A5_label_audit|S23_Dataset", "inventory / locus definition"),
       (r"table6_branch_subs|macrocarpon_substitutions|optionB_old_new|convergence|lead_enzyme|structural_|leadenz", "Table 6 branch substitutions and derived"),
       (r"organ_|pbs_|matchednull|partition_null|coding_burden|within_species|snpeff|fixed_segregating|PBS_locus|game9_locus|fst|snpcount|S5_Dataset|S9_Dataset|S1[0-2]_Dataset|S18_Dataset|S19_Dataset|S2[0-2]_Dataset|P1S5", "population contrast"),
       (r"game_selection|selection_|Fig10_selection|S6_Dataset|S7_Dataset|S16_Dataset|P1S6|P1S7|tree_congruence|Table5_|S3_Dataset|P1S3|cluster_pull/game/family|power_codon|power_analysis", "codon / selection tests and gene trees"),
       (r"expression|tissue|rnaseq|tpm", "expression"),
       (r"protein_features|promoter|nlr_load|rideogram|chromosome_map|tbtools", "other (features, promoters, maps)")]
files = subprocess.run(["grep", "-rlEI"] + [f"--exclude-dir={d}" for d in ("_chains","_rebuild_inputs","_label_audit_inputs","_chainAB_inputs","_chainC_cluster","_chainC_cluster2","_chainC_inputs_cluster","_chainC_local","_baseline_oldlogic","_h3_cluster","_pfam_cluster","_power_pilot","quant")] + ["--exclude=*.hmm*","--exclude=*.dmnd","--exclude=*.blast","--exclude=*.domtbl"] + [ "|".join(IDS) + r"|GAME1[78]"] + ROOTS, capture_output=True, text=True).stdout.split()
rows = []
for f in sorted(set(files)):
    if SKIP.search(f) or "game17_18_orthology" in f: continue
    txt = open(f, errors="ignore").read().splitlines()
    n17 = sum(bool(re.search(r"GAME17|" + "|".join(IDS[:4]), l)) for l in txt)
    n18 = sum(bool(re.search(r"GAME18|" + "|".join(IDS[4:]), l)) for l in txt)
    if not (n17 or n18): continue
    cat = next((c for p, c in CAT if re.search(p, f, re.I)), "scripts" if f.startswith("scripts") else "other")
    if f.startswith("scripts"): cat = "scripts (producers)"
    rows.append((cat, f, n17, n18))
order = [c for _, c in CAT] + ["other", "scripts (producers)"]
rows.sort(key=lambda r: (order.index(r[0]), r[1]))
with open("results/game17_18_orthology/1f_consequences.tsv", "w") as fh:
    fh.write("category\tpath\tlines_GAME17\tlines_GAME18\n")
    for r in rows: fh.write("\t".join(map(str, r)) + "\n")
print(collections.Counter(r[0] for r in rows))
