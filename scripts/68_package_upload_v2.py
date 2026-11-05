#!/usr/bin/env python
"""Package the Paper 1 prose-pass deliverables into docs/manuscript/upload_v2/.

Copies figures (manuscript numbering), updated tables, supplementary data, builds a combined
.xlsx workbook, and writes MANIFEST.md with sha256. No manuscript/prose is modified. Updated
tables (3,4,5,6) carry the chr10 GAME4 correction; everything else is copied as-is.
"""
from pathlib import Path
import shutil, hashlib, csv, datetime, io
import openpyxl
from openpyxl.styles import Font

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "results/figures"
TAB = ROOT / "results/tables"
SUP = ROOT / "results/supplementary/paper1"
U = ROOT / "docs/manuscript/upload_v2"
TODAY = "2026-11-03"


def sha256(p):
    h = hashlib.sha256()
    h.update(Path(p).read_bytes())
    return h.hexdigest()[:16]


# ---- figure map: dest -> (source, status, legend) ----
MAIN = [
    ("Fig01_genome_annotation_summary.png", FIG/"Fig1_genome_annotation_summary.png", "UNCHANGED", "Assembly & annotation metrics per genome"),
    ("Fig02_species_tree.png", FIG/"Fig3_species_tree.png", "UNCHANGED", "Four-genome supermatrix species tree"),
    ("Fig03_game_inventory.png", FIG/"Fig4_game_inventory.png", "RE-RENDERED", "GAME/SGT copy-number inventory (GAME4 1:1:1:0 chr10)"),
    ("Fig04_glycoalkaloid_chemistry.png", FIG/"Fig_P1_mechanism_C_chemistry.png", "UNCHANGED", "Steroidal glycoalkaloid pathway chemistry"),
    ("Fig05_SGT1_tandem_array.png", FIG/"Fig6_SGT1_tandem_array.png", "UNCHANGED", "SGT1 chr6 tandem array"),
    ("Fig06_selection_scans.png", FIG/"Fig10_game_selection_summary.png", "RE-RENDERED", "Pathway codon-selection battery (chr10 GAME4)"),
    ("Fig07_organ_contrast.png", FIG/"Fig_P1_organ_contrast_composite.png", "RE-RENDERED", "Organ-partitioned Gilo-vs-Shum contrast (chr10/QC)"),
    ("Fig08_resolving_GAME4.png", FIG/"Fig8_resolving_game4.png", "NEW", "Resolving GAME4: tree, synteny, coverage, old-vs-new"),
]
# Supplementary figures RENUMBERED to the consecutive v2 scheme (gaps from removed
# S2/S7/S12/S13 closed): old S01->S01, S03->S02, S04->S03, S05->S04, S06->S05, S08->S06,
# S09->S07, S10->S08, S11->S09, S14->S10, S15->S11, S16->S12.
SUPP = [
    ("FigS01_GAME_gene_trees.png", FIG/"FigS1_GAME_gene_trees_composite.png", "COMPOSITE", "Per-family GAME/SGT gene trees; GAME4 panel = chr10 ortholog tree"),
    ("FigS02_metabolite_structures.png", FIG/"FigS3_metabolite_structures.png", "UNCHANGED (set composited)", "Four single-metabolite vector structures"),
    ("FigS03_organ_bootstrap.png", FIG/"Fig_P1_organ_contrast_bootstrap.png", "RE-RENDERED", "Organ-contrast bootstrap CIs + PBS sign-stability (chr10/QC)"),
    ("FigS04_genome_structure.png", FIG/"Fig_P1_structure.png", "UNCHANGED", "Genome-wide population structure (PCA + kinship)"),
    ("FigS05_matched_null.png", FIG/"Fig_P1_matched_nulls.png", "RE-RENDERED (single panel)", "SNP-count-matched F_ST null"),
    ("FigS06_gene_concordance.png", FIG/"Fig8_gcf_concordance.png", "UNCHANGED", "Gene-concordance-factor decomposition"),
    ("FigS07_orthogroup_partition.png", FIG/"Fig2_orthogroup_summary.png", "UNCHANGED", "Orthogroup partition summary"),
    ("FigS08_copynumber_heatmap.png", FIG/"Fig11_game_copynumber.png", "RE-RENDERED", "GAME/SGT copy-number heatmap (GAME4 1:1:1:0)"),
    ("FigS09_GAME4_synteny.png", FIG/"FigS11_game4_synteny.png", "NEW", "GAME4 synteny: chr10->tomato-chr12 vs chr8->tomato-chr8"),
    ("FigS10_sankoff_copynumber.png", FIG/"Fig_P1_game_copynumber_phylo.png", "RE-RENDERED", "Phylogenetically-corrected (Sankoff) copy-number mapping (GAME4 1:1:1:0)"),
    ("FigS11_standardized_PBS.png", FIG/"Fig_P1_pbs_standardized.png", "RE-RENDERED", "Genome-baseline-standardised PBS"),
    ("FigS12_gilo_expression_atlas.png", FIG/"Fig_P1_gilo_tissue_expression.png", "RE-RENDERED", "Within-Gilo tissue-expression atlas (GAME4 chr10)"),
]


def update_table4():
    """Congruence: GAME4 row -> chr10 3-taxon ortholog."""
    src = TAB/"Table5_GAME_tree_congruence.tsv"
    rows = [ln.split("\t") for ln in src.read_text().splitlines()]
    out = []
    for r in rows:
        if r and r[0] == "GAME4":
            # n_taxa=3 chr10 ortholog (torvum absent); single-topology family like GAME18
            r = ["GAME4", "3", "482", "482", "Q.PLANT+G4", "100.0", "NA", "0", "1",
                 "0.0", "1.0000", "1.0000"]
        out.append(r)
    dst = U/"tables"/"Table4_GAME_tree_congruence.tsv"
    dst.write_text(
        "# GAME4 re-anchored to the chr10 ortholog (Solaet3_10g021600); torvum has no chr10 copy,\n"
        "# so GAME4 is a 3-taxon single-topology family (like GAME18): RF=0, congruence trivial,\n"
        "# chr10-clade UFBoot 100 (Fig S1). Other families unchanged.\n"
        + "\n".join("\t".join(r) for r in out) + "\n")


def update_table5():
    """Organ contrast: add pre-QC SNP count column."""
    qc = {}
    for r in csv.DictReader((TAB/"Table_P1_organ_qc_per_locus.tsv").open(), delimiter="\t"):
        qc[r["gene"]] = (r["n_snps"], r["n_pass"])
    src = (TAB/"Table_P1_organ_contrast.tsv").read_text().splitlines()
    out = []
    for ln in src:
        if ln.startswith("#"):
            out.append(ln); continue
        f = ln.split("\t")
        if f[0] == "gene":
            out.append("\t".join(f[:6] + ["n_snp_preQC", "n_snp_postQC"] + f[6:]))
        else:
            pre, post = qc.get(f[0], ("NA", f[5]))
            out.append("\t".join(f[:6] + [pre, post] + f[6:]))
    dst = U/"tables"/"Table5_organ_contrast.tsv"
    dst.write_text("# chr10 GAME4; QC-filtered (pre/post counts); empirical p on ratio-of-sums F_ST null\n"
                   + "\n".join(out) + "\n")


def update_table6():
    """Branch substitutions (renamed from convergence): GAME4 -> chr10 tomato+potato.
    Drops the old triangulation axes (organ_fst, relax_k, busted_q) — organ_fst held stale
    PRE-QC per-family values and the selection columns belong to the dropped convergence story."""
    DROP = {"organ_fst", "relax_k", "busted_q"}
    src = (TAB/"Table_P1_convergence.tsv").read_text().splitlines()
    out = []
    keep_idx = None
    for ln in src:
        if ln.startswith("#"):
            continue
        f = ln.split("\t")
        if f and f[0] == "family":           # header: pick columns to keep
            keep_idx = [i for i, h in enumerate(f) if h not in DROP]
        elif f and f[0] == "GAME4":
            f[4] = "13"                       # mac_branch_sub 14 -> 13 (tomato+potato polarised)
        out.append("\t".join(f[i] for i in keep_idx))
    dst = U/"tables"/"Table6_branch_substitutions.tsv"
    dst.write_text(
        "# Renamed from Table_P1_convergence. Per-family lineage-specific coding substitutions.\n"
        "# GAME4 re-anchored to chr10, polarised with tomato+potato (no torvum): mac_branch_sub\n"
        "# 14 -> 13; total 39. Dropped the old triangulation columns (organ_fst held stale pre-QC\n"
        "# per-family F_ST; relax_k / busted_q belong to the removed convergence story) — the\n"
        "# current organ F_ST values are in Table 5 and the selection results in Fig 6.\n"
        + "\n".join(out) + "\n")


def main():
    if U.exists():
        shutil.rmtree(U)
    for sub in ("main", "supplementary", "tables", "supplementary_data"):
        (U/sub).mkdir(parents=True)

    records = []  # (ms_num, legend, source, status, dest_rel)

    # master table
    shutil.copy2(ROOT/"docs/manuscript/paper1_old_new_master_table.md", U/"00_master_table.md")
    records.append(("master table", "Old->new table, sections A-K", "docs/manuscript/paper1_old_new_master_table.md", "NEW", "00_master_table.md"))

    # figures
    for dest, srcp, status, legend in MAIN:
        shutil.copy2(srcp, U/"main"/dest)
        records.append((dest.split("_")[0], legend, str(srcp.relative_to(ROOT)), status, f"main/{dest}"))
    for dest, srcp, status, legend in SUPP:
        shutil.copy2(srcp, U/"supplementary"/dest)
        records.append((dest.split("_")[0], legend, str(srcp.relative_to(ROOT)), status, f"supplementary/{dest}"))

    # tables
    table_copies = [
        ("Table1_genome_annotation_summary.tsv", TAB/"Table1_genome_annotation_summary.tsv", "UNCHANGED", "Assembly/annotation metrics"),
        ("Table2_orthogroup_statistics.tsv", TAB/"Table2_orthogroup_statistics.tsv", "UNCHANGED", "OrthoFinder orthogroup partition (+2b per-species)"),
        ("Table3_GAME_inventory.tsv", TAB/"Table3_GAME_inventory.tsv", "UPDATED", "GAME/SGT inventory (GAME4 chr10; chr8 noted as paralog)"),
    ]
    for dest, srcp, status, legend in table_copies:
        shutil.copy2(srcp, U/"tables"/dest)
        records.append((dest.split("_")[0], legend, str(srcp.relative_to(ROOT)), status, f"tables/{dest}"))
    update_table4(); records.append(("Table4", "GAME tree congruence (GAME4 chr10 family)", "results/tables/Table5_GAME_tree_congruence.tsv", "UPDATED", "tables/Table4_GAME_tree_congruence.tsv"))
    update_table5(); records.append(("Table5", "Organ contrast (QC before/after, chr10, ratio-of-sums p)", "results/tables/Table_P1_organ_contrast.tsv", "UPDATED", "tables/Table5_organ_contrast.tsv"))
    update_table6(); records.append(("Table6", "Branch-substitution burden (GAME4 tomato+potato; total 39)", "results/tables/Table_P1_convergence.tsv", "UPDATED", "tables/Table6_branch_substitutions.tsv"))

    # supplementary data P1S1-P1S8
    p1s = {
        "P1S1": ("SupplementaryData_P1S1_genome_parity_busco.tsv", "UNCHANGED", "Genome/BUSCO parity (4 rows)"),
        "P1S2": ("SupplementaryData_P1S2_orthogroup_per_species.tsv", "UNCHANGED", "Per-species orthogroup stats (94 rows)"),
        "P1S3": ("SupplementaryData_P1S3_game_tree_congruence.tsv", "UPDATED", "Per-family gene-tree congruence"),
        "P1S4": ("SupplementaryData_P1S4_data_provenance.tsv", "UNCHANGED", "Data provenance"),
        "P1S5": ("SupplementaryData_P1S5_organ_contrast_per_snp.tsv", "UPDATED", "QC-filtered per-SNP organ contrast (chr10)"),
        "P1S6": ("SupplementaryData_P1S6_selection_perfamily.tsv", "UPDATED", "Per-family selection (chr10 GAME4)"),
        "P1S7": ("SupplementaryData_P1S7_selection_subtree.tsv", "UPDATED", "Per-subtree selection"),
        "P1S8": ("SupplementaryData_P1S8_convergence_bothchanged_sites.tsv", "UNCHANGED", "Convergence both-changed sites (empty, K=0)"),
    }
    for key, (fn, status, desc) in p1s.items():
        srcp = SUP/fn
        if srcp.exists():
            shutil.copy2(srcp, U/"supplementary_data"/fn)
            records.append((key, desc, str(srcp.relative_to(ROOT)), status, f"supplementary_data/{fn}"))

    # ---- workbook ----
    wb = openpyxl.Workbook()
    readme = wb.active; readme.title = "README"
    readme.append(["sheet", "source_file", "manuscript_item", "description", "rows", "cols", "status"])
    for c in readme[1]:
        c.font = Font(bold=True)
    readme.freeze_panes = "A2"

    def add_sheet(sheet_name, path, ms_item, desc, status):
        rows = list(csv.reader(path.open(), delimiter="\t"))
        rows = [r for r in rows if not (r and r[0].startswith("#"))]
        ws = wb.create_sheet(sheet_name[:31])
        for r in rows:
            conv = []
            for v in r:
                try:
                    conv.append(int(v))
                except ValueError:
                    try:
                        conv.append(float(v))
                    except ValueError:
                        conv.append(v)
            ws.append(conv)
        if ws.max_row >= 1:
            for c in ws[1]:
                c.font = Font(bold=True)
            ws.freeze_panes = "A2"
        readme.append([sheet_name[:31], path.name, ms_item, desc,
                       max(0, ws.max_row - 1), ws.max_column, status])

    order = [
        ("Table1", U/"tables"/"Table1_genome_annotation_summary.tsv", "Table 1", "Assembly/annotation", "UNCHANGED"),
        ("Table2", U/"tables"/"Table2_orthogroup_statistics.tsv", "Table 2 (+2b)", "Orthogroup partition", "UNCHANGED"),
        ("Table3", U/"tables"/"Table3_GAME_inventory.tsv", "Table 3", "GAME inventory", "UPDATED"),
        ("Table4", U/"tables"/"Table4_GAME_tree_congruence.tsv", "Table 4", "Gene-tree congruence", "UPDATED"),
        ("Table5", U/"tables"/"Table5_organ_contrast.tsv", "Table 5", "Organ contrast", "UPDATED"),
        ("Table6", U/"tables"/"Table6_branch_substitutions.tsv", "Table 6", "Branch substitutions", "UPDATED"),
    ]
    for key, (fn, status, desc) in p1s.items():
        fp = U/"supplementary_data"/fn
        if fp.exists():
            order.append((key, fp, key, desc, status))
    for args in order:
        add_sheet(*args)
    wb.save(U/"01_master_data_workbook.xlsx")
    records.append(("workbook", "Combined CSV/TSV, one sheet per file", "built", "NEW", "01_master_data_workbook.xlsx"))

    # ---- MANIFEST ----
    man = ["# Paper 1 upload_v2 — MANIFEST", "",
           f"Generated {TODAY}. One row per file. sha256 = first 16 hex chars.", "",
           "| ms item | legend / description | source repo path | status | sha256 |",
           "|---|---|---|---|---|"]
    for ms, legend, src, status, destrel in records:
        man.append(f"| {ms} | {legend} | `{src}` | {status} | `{sha256(U/destrel)}` |")
    man += ["", "## Supplementary figure renumbering (old → new, gaps from removed S2/S7/S12/S13 closed)",
            "| old | new | file |",
            "|---|---|---|",
            "| S1 | **S1** | FigS01_GAME_gene_trees.png |",
            "| S3 | **S2** | FigS02_metabolite_structures.png |",
            "| S4 | **S3** | FigS03_organ_bootstrap.png |",
            "| S5 | **S4** | FigS04_genome_structure.png |",
            "| S6 | **S5** | FigS05_matched_null.png |",
            "| S8 | **S6** | FigS06_gene_concordance.png |",
            "| S9 | **S7** | FigS07_orthogroup_partition.png |",
            "| S10 | **S8** | FigS08_copynumber_heatmap.png |",
            "| S11 | **S9** | FigS09_GAME4_synteny.png |",
            "| S14 | **S10** | FigS10_sankoff_copynumber.png |",
            "| S15 | **S11** | FigS11_standardized_PBS.png |",
            "| S16 | **S12** | FigS12_gilo_expression_atlas.png |",
            "",
            "Note: the master table (00_master_table.md) still cites the OLD supplementary numbers "
            "in its prose (e.g. \"Fig S4\" = bootstrap = new S3); cross-walk via this table.",
            "", "## Excluded (deleted from the paper)",
            "- **Fig S2** nine per-enzyme structure renders — structural analysis dropped",
            "- **Fig S7** rate-aware coding-burden null — concentration nulls dropped",
            "- **Fig S12 / Table 7** lead-enzyme variants — structural analysis dropped",
            "- **Fig S13 / Table 8** lead-enzyme ddG — structural analysis dropped (wrong protein)",
            "- **old main Figs 8, 9, 10** (structure / convergence / mechanism) — removed in v2"]
    (U/"MANIFEST.md").write_text("\n".join(man) + "\n")
    print(f"packaged {len(records)} items into {U}")


if __name__ == "__main__":
    main()
