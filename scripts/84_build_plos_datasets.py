#!/usr/bin/env python
"""Paper 1 — build the 22 PLOS supporting datasets (S1_Dataset.tsv .. S22_Dataset.tsv) with commented
headers (contents, source analysis, one-line definition of every column with units). Mapping per
PLOS_submission_files/MANIFEST.md.

S1-S8  = existing P1S1..P1S8 (content unchanged; headers added). S3 keeps the 16-taxon GAME4 row.
S9-S22 = the new-analysis result tables.
Output: docs/manuscript/PLOS_supporting_datasets/S<n>_Dataset.tsv  (+ zip, listing by build_plos_datasets_zip.sh)
"""
from pathlib import Path
import csv

ROOT = Path(__file__).resolve().parents[1]
SUP = ROOT / "results/supplementary/paper1"
TAB = ROOT / "results/tables"
OUT = ROOT / "docs/manuscript/PLOS_supporting_datasets"
OUT.mkdir(parents=True, exist_ok=True)

# each entry: (src_path, contents, source_analysis, [(col, definition_with_units), ...])
DS = {
 1: (SUP/"SupplementaryData_P1S1_genome_parity_busco.tsv",
     "Genome assembly and BUSCO completeness parity across the four Solanum genomes.",
     "Genome/annotation QC (Benoit et al. 2025 assemblies; BUSCO solanales_odb10).",
     [("species","Solanum species"),("role","role in the study (reference / ingroup / outgroup)"),
      ("source","assembly source/citation"),("assembly_size_Mb","assembly length (Mb)"),
      ("scaffolds","scaffold count (n)"),("scaffold_N50_Mb","scaffold N50 (Mb)"),("genes","annotated gene count (n)"),
      ("proteins_OrthoFinder","proteins submitted to OrthoFinder (n)"),("BUSCO_complete_pct","BUSCO complete (%)"),
      ("BUSCO_single_pct","BUSCO complete single-copy (%)"),("BUSCO_dup_pct","BUSCO complete duplicated (%)"),
      ("BUSCO_frag_pct","BUSCO fragmented (%)"),("BUSCO_missing_pct","BUSCO missing (%)"),("BUSCO_n","BUSCO ortholog set size (n)")]),
 2: (SUP/"SupplementaryData_P1S2_orthogroup_per_species.tsv",
     "OrthoFinder per-species orthogroup statistics (summary rows + per-orthogroup gene counts).",
     "OrthoFinder (Results_Aug19); 34,348 orthogroups across 4 species.",
     [("(row label)","OrthoFinder statistic name or orthogroup ID"),
      ("aethiopicum/anguivi/macrocarpon/torvum","value or gene count (n) for that species")]),
 3: (SUP/"SupplementaryData_P1S3_game_tree_congruence.tsv",
     "Per-family GAME/SGT gene-tree congruence between the two ML engines (IQ-TREE vs RAxML-NG). GAME4 = 16-taxon OG0000319 orthogroup tree.",
     "scripts/11_game_cophylo.py; MAFFT + IQ-TREE ModelFinder/UFBoot and RAxML-NG.",
     [("gene","GAME/SGT family"),("n_taxa","tips in the family tree (n)"),("aln_cols","MAFFT alignment columns (n)"),
      ("trim_cols","columns retained after TrimAl (n)"),("iqtree_model","IQ-TREE best-fit model (BIC)"),
      ("mean_UFBoot","mean IQ-TREE ultrafast-bootstrap support (%)"),("mean_RAxML_BS","mean RAxML-NG bootstrap support (%)"),
      ("RF_raxml_iqtree","Robinson-Foulds distance between the IQ-TREE and RAxML-NG trees (bipartitions)"),
      ("RF_max","maximum possible RF for the two trees (bipartitions)"),("normRF","normalised RF (RF/RF_max, 0-1)"),
      ("cophenetic_pearson_r","Pearson r of the two engines' patristic distance matrices"),
      ("cophenetic_spearman_r","Spearman rho of the two engines' patristic distance matrices")]),
 4: (SUP/"SupplementaryData_P1S4_data_provenance.tsv",
     "Provenance of every genome, annotation and sequencing dataset used.",
     "Data-source audit.",
     [("Dataset","internal dataset ID"),("Species","source species"),("Role","role in the study"),
      ("Data type","data category"),("Accession","repository accession/version"),("Repository","hosting repository"),
      ("Citation","source publication"),("Confidence","provenance confidence (HIGH/MED)"),("Notes","free-text notes")]),
 5: (SUP/"SupplementaryData_P1S5_organ_contrast_per_snp.tsv",
     "Per-SNP Gilo-vs-Shum organ-frequency contrast at the GAME/SGT loci (QC-filtered, chr10 GAME4).",
     "scripts 40/56/60; ratio-of-sums Hudson F_ST on QC-passed SNPs.",
     [("chrom","chromosome"),("pos","1-based position (bp)"),("gene","GAME/SGT locus"),
      ("p_gilo","alternative-allele frequency in Gilo (0-1)"),("p_shum","alt-allele frequency in Shum (0-1)"),
      ("p_anguivi","alt-allele frequency in S. anguivi (0-1)"),("delta","|p_gilo - p_shum| (0-1)"),
      ("fst_gilo_shum","per-SNP Hudson F_ST, Gilo vs Shum (0-1)")]),
 6: (SUP/"SupplementaryData_P1S6_selection_perfamily.tsv",
     "Per-family RELAX and BUSTED coding-selection results (chr10-corrected GAME4; GAME7 re-run on the corrected true ortholog, S. torvum paralog removed).",
     "scripts/19 + HyPhy RELAX/BUSTED (per family, 4-taxon; GAME4/GAME7/GAME18 = 3-taxon, no S. torvum ortholog, polarised with tomato). GAME7 corrected per README 30; relax_q_BH/busted_q_BH are BH over all 10 families.",
     [("family","GAME/SGT family"),("relax_p","RELAX p-value (relaxation/intensification)"),
      ("relax_q_BH","RELAX Benjamini-Hochberg q"),("relax_k","RELAX selection-intensity parameter K"),
      ("busted_p","BUSTED p-value (episodic diversifying selection)"),("busted_q_BH","BUSTED BH q")]),
 7: (SUP/"SupplementaryData_P1S7_selection_subtree.tsv",
     "Per-subtree RELAX/BUSTED/aBSREL selection results on the ortholog-clean subclades (GAME7_sub01 re-run 3-taxon on the corrected true ortholog, S. torvum paralog removed).",
     "scripts/25 + HyPhy RELAX/BUSTED/aBSREL. GAME7 corrected per README 30.",
     [("subtree","subclade ID"),("clade","subclade description"),("busted_p","BUSTED p-value"),
      ("relax_p","RELAX p-value"),("relax_k","RELAX K"),("absrel_tested","aBSREL branches tested (n)"),
      ("absrel_positive","aBSREL branches with significant episodic selection (n)"),
      ("absrel_dom_minp","minimum aBSREL corrected p on a domesticated tip"),("absrel_dom_hits","domesticated tips flagged by aBSREL (gene(p))")]),
 8: (SUP/"SupplementaryData_P1S8_convergence_bothchanged_sites.tsv",
     "Alignment sites changed on BOTH the S. aethiopicum and S. macrocarpon branches (convergence test; empty, K=0).",
     "Fitch ancestral reconstruction; both-changed-site scan.",
     [("family","GAME/SGT family"),("aln_col","alignment column (1-based)"),("aeth_res","S. aethiopicum residue"),
      ("aeth_anc","aeth ancestral residue"),("mac_res","S. macrocarpon residue"),("mac_anc","macrocarpon ancestral residue"),
      ("class","convergent/divergent"),("has_outgroup","outgroup available (bool)")]),
 9: (TAB/"Table_P1_within_species_coding.tsv",
     "Within-species coding conservation of the GAME/SGT genes across 9 additional S. aethiopicum genomes (DIAMOND best-hit vs the Solaet3 reference protein).",
     "Within-species coding audit: DIAMOND blastp of each additional accession's proteome against the Solaet3 reference GAME/SGT proteins.",
     [("accession","S. aethiopicum accession"),("gene","GAME/SGT family"),("enzyme_class","GAME or sterol_GT(UGT80)"),
      ("best_hit","best-hit protein ID in that accession"),("pident","percent identity to the reference protein (%)"),
      ("aln_len","alignment length (aa)"),("ref_len","reference protein length (aa)"),
      ("mismatch","amino-acid mismatches vs reference (n)"),("gaps","alignment gap openings (n)")]),
 10: (TAB/"Table_P1_within_species_variants.tsv",
     "Verified within-species coding variants in the GAME/SGT pathway (input to the structural mapping).",
     "Within-species variant audit across 9 additional S. aethiopicum genomes and the 54-accession resequencing panel, with the SGT2 panel check; GAME18 gene-model verified; GAME1 PI441899 excluded.",
     [("gene","GAME/SGT family"),("source","accession / panel the variant comes from"),
      ("change","amino-acid change (one-letter, reference-numbered)"),("position_ref","reference genomic position (chrom:pos) or '-'"),
      ("type","variant type (missense clean / segregating)"),("note","provenance + frequency note")]),
 11: (TAB/"Table_P1_locus_anchoring_audit.tsv",
     "10-locus anchoring audit: is each GAME/SGT locus correctly anchored to its tomato ortholog by synteny and expression?",
     "step-3 anchoring audit (GFF sollyc4.0 tags + flanking-window synteny; README 27).",
     [("gene","GAME/SGT family"),("solaet3_id","S. aethiopicum gene ID"),("aeth_chr","aeth chromosome"),
      ("tomato_tag","tomato ortholog chromosome from the gene's sollyc4.0 tag"),
      ("window_dom_tomato","dominant tomato chromosome of the +/-15 flanking genes (fraction)"),
      ("syntenic","YES / mismatch / tag=NA"),("aeth_maxTPM","max expression across Gilo tissues (TPM)"),
      ("OG","OrthoFinder orthogroup"),("members_a_ang_m_t","copy number aeth/anguivi/macrocarpon/torvum"),("verdict","anchoring verdict")]),
 12: (TAB/"Table_P1_synteny_duplication.tsv",
     "All-loci micro-synteny to tomato (flanking-window) and MCScanX duplication class, in one table. Rows with part=A give the per-locus synteny call; rows with part=B give the duplication class of each duplicate copy.",
     "Flanking-window micro-synteny (dominant tomato-ortholog chromosome in the +/-15-gene window) plus MCScanX duplicate_gene_classifier within each genome. The orthologed_window fraction counts flanking genes only: e.g. for chr10 GAME4, 22/24 orthologed flankers map to the dominant tomato chromosome; counting GAME4 itself that is 23 of 31 window genes.",
     [("part","A = synteny row; B = duplication-class row"),
      ("locus","locus label (A rows: GAME/SGT locus; B rows: the duplicate's locus/array)"),
      ("gene_id","gene ID of the focal gene (A) or duplicate copy (B)"),
      ("aeth_chrom","S. aethiopicum chromosome (A rows; blank on B rows)"),
      ("focal_tomato_chr","tomato chromosome of the focal gene's own ortholog (A rows)"),
      ("neighbourhood_tomato_chr","dominant tomato chromosome of the flanking window (A rows)"),
      ("orthologed_window","orthologed flanking neighbours on the dominant tomato chr (fraction; A rows)"),
      ("syntenic","syntenic call (A rows)"),
      ("mcscanx_block","confirming MCScanX block (id, tomato chr, anchors; A rows)"),
      ("duplication_class","MCScanX class dispersed/tandem/proximal/singleton/WGD (B rows)")]),
 13: (TAB/"Table_P1_game4_crossspecies_expression.tsv",
     "Cross-species GAME4 expression: chr10 functional copy vs chr8 transposed paralog (TPM), four species.",
     "Cross-species expression from the SolPanGenomics per-species TPM matrices (Benoit et al. 2025).",
     [("species","Solanum species"),("copy","chr10_GAME4 (functional) or chr8_paralog (not detectably expressed)"),
      ("gene_id","gene ID (or NA if absent)"),("mean_TPM","mean expression over all libraries (TPM)"),("max_TPM","max expression (TPM)")]),
 14: (TAB/"Table_P1_game4_shared_sites.tsv",
     "GAME4 reference-renumbered shared-site readout across taxa (positions 76, 220, 337 and the full macrocarpon-branch set).",
     "scripts/71 (MAFFT L-INS-i of chr10 orthologs + tomato/potato + torvum chr8 paralog); README 27.",
     [("ref_pos","residue position on the S. aethiopicum chr10 GAME4 reference protein (1-based)"),
      ("aethiopicum/anguivi/macrocarpon/tomato/potato/torvum","amino acid at that aligned position in each taxon ('-' = gap)"),
      ("note","interpretation (shared / recurrent / ancestral)")]),
 15: (TAB/"Table_P1_perbranch_dnds.tsv",
     "Per-branch MG94xREV dN/dS on three GAME supermatrix fits, plus 95% profile CI and omega=1 LRT. GAME7 corrected: true-ortholog ingroup, S. torvum gapped across the GAME7 partition. GAMEonly = 7 GAME families; GAMEnoGAME4 = minus GAME4; torvum_matched = the 4 families that carry real S. torvum data (GAME1,GAME11,GAME2,GAME6), so S. torvum, S. macrocarpon and Node1 are estimated on the SAME gene set (matched comparison).",
     "FitMG94.bf v0.4 --type local --lrt Yes --frequencies CF3x4 (HyPhy 2.5.101, local); README 27 (d) + README 30 (GAME7 correction + torvum-matched fit).",
     [("fit","GAMEonly, GAMEnoGAME4, or torvum_matched (GAME1/11/2/6, all four taxa)"),("branch","terminal branch or internal node"),("dN_dS_MLE","maximum-likelihood dN/dS (omega)"),
      ("CI_low","95% likelihood-profile CI lower bound"),("CI_high","95% CI upper bound"),
      ("dN","nonsynonymous substitutions per site"),("dS","synonymous substitutions per site"),("LRT_p_wEQ1","LRT p-value for omega=1 on that branch")]),
 16: (TAB/"Table_P1_selection_by_class.tsv",
     "Combined BUSTED/RELAX across families by enzyme class (GAME vs sterol GT): harmonic-mean p and Stouffer's Z. GAME7 contributes its corrected 3-taxon p-values (BUSTED 0.297, RELAX 1.0).",
     "scripts/73 (aggregation of per-family p-values); README Option B + README 30 (GAME7 correction).",
     [("set","GAME_only / sterol_GT / all_10"),("test","BUSTED or RELAX"),("n_families","families combined (n)"),
      ("harmonic_mean_p","unweighted harmonic-mean p (Wilson 2019)"),("stouffer_Z","one-sided Stouffer Z, unweighted: Z = sum(Phi^-1(1-p_i))/sqrt(k), every family weighted equally; p clamped to [1e-6, 1-1e-6]"),
      ("stouffer_combined_p","Stouffer combined p"),("families","families included")]),
 17: (TAB/"Table_P1_partition_null_by_class.tsv",
     "Organ-partition null for the GAME loci only (5 GAME units); sterol GTs reported separately.",
     "scripts/73 (10,000 matched-SNP draws from the saved background pool); README Option B.",
     [("metric","statistic name"),("value","its value (counts, empirical P, or per-unit organ call)")]),
 18: (TAB/"Table_P1_structural_variant_map.tsv",
     "Structural mapping of the verified variants onto the AlphaFold models: minimum heavy-atom distance to the modelled substrate/donor and heme/acceptor. GAME7 macrocarpon-branch V393I removed (paralog artifact of the former S. torvum outgroup; GAME7 now polarised with tomato, 4 mac-branch variants K66R/S69Y/A136E/M187T).",
     "scripts/72 (TM-align superposition of 6A15/2C1Z; Biopython SASA); README Item 19 v2 + README 30 (GAME7 correction).",
     [("gene","GAME/SGT family"),("group","within_species / segregating_organ / macrocarpon_branch"),("variant","amino-acid change"),
      ("enzyme_class","P450 / UGT_family1 / UGT80_sterol_GT"),("super_rmsd_A","template superposition RMSD (A)"),
      ("super_tmscore_model","TM-score normalised by the model length"),("d_substrate/donor_A","min heavy-atom distance to cholesterol (P450) or UDP-sugar (UGT) (A)"),
      ("d_heme/acceptor_A","min heavy-atom distance to heme Fe (P450) or acceptor (UGT) (A)"),("featA","feature A name"),("featB","feature B name"),
      ("RSA","relative solvent accessibility (Shrake-Rupley/Tien2013, 0-1)"),("exposure","surf/bur (RSA>0.25)"),
      ("pLDDT","AlphaFold per-residue confidence (0-100)"),("pLDDT>=50","Y/N"),("call","in-core/near/away/excluded/not-interpretable"),("note","notes")]),
 19: (TAB/"Table_P1_structural_superposition_qc.tsv",
     "Per-model template-superposition QC: RMSD and TM-score; SGT1/2/3 fitted to a family-1 template (wrong family) flagged.",
     "scripts/72 (tmtools TM-align); README Item 19 v2.",
     [("gene","GAME/SGT family"),("enzyme_class","P450 / UGT_family1 / UGT80_sterol_GT"),("template","superposition template PDB (6A15 or 2C1Z)"),
      ("rmsd_A","superposition RMSD (A)"),("tmscore_model","TM-score normalised by model length"),
      ("tmscore_template","TM-score normalised by template length"),("model_len","model length (aa)"),("family_fit","appropriate / WRONG_FAMILY")]),
 20: (TAB/"Table_P1_protein_features.tsv",
     "Protein length, Pfam domains, domain-complete call and enzyme-family assignment (incl. the chr8 GAME4 copy).",
     "scripts/77 (hmmscan --cut_ga vs Pfam-A; seqkit lengths); README #3.",
     [("gene","GAME/SGT family (or GAME4_chr8_copy)"),("protein_id","S. aethiopicum protein ID"),("length_aa","protein length (aa)"),
      ("chrom","chromosome"),("assigned_family","CYP / 2OGD / UGT family-1 / sterol GT (Glyco_transf_28)"),
      ("family_domain_coverage","family-defining Pfam domain + % HMM coverage"),("domain_complete","yes/partial"),
      ("domain_architecture","full Pfam domain list (domain(coverage%,ali range))")]),
 21: (TAB/"Table_P1_locus_coordinates.tsv",
     "Genomic coordinates of every GAME/SGT locus used for the chromosome map (incl. chr8 GAME4 copy, SGT1 array, lineage-specific extras).",
     "scripts/76 (GFF3 gene coordinates); README #1.",
     [("species","Solanum species"),("gene_id","gene ID"),("family","GAME/SGT family"),("class","GAME or sterol"),
      ("kind","normal / chr8copy / arraydup / extradup"),("chrom","chromosome"),("start","gene start (bp)"),("end","gene end (bp)"),("midpoint","gene midpoint (bp)")]),
 22: (TAB/"Table_P1_mcscanx_tomato_confirm.tsv",
     "Formal MCScanX collinearity of the GAME/SGT loci vs tomato ITAG4.0, confirming the flanking-window synteny calls.",
     "scripts/80 (DIAMOND aeth+tomato all-vs-all + MCScanX -s 5 -m 25); README #2 confirmation.",
     [("locus","GAME/SGT locus"),("gene_id","S. aethiopicum gene ID"),("focal_anchor","is the focal gene an individual collinearity anchor"),
      ("block_id","MCScanX collinear block ID"),("n_anchors","anchor pairs in the block (n)"),
      ("mcscanx_tomato_chr","tomato chromosome of the block"),("flank_tom_chr","flanking-window tomato chromosome"),("agreement","AGREE / details")]),
}


# Replace internal working names with the published-dataset references in the
# data rows of specific datasets (headers are edited directly in DS above).
BODY_SUBST = {
    10: [("P1S5", "S5 Dataset"), ("Table_P1_game4_shared_sites", "S14 Dataset")],
    18: [("Table_P1_game4_shared_sites", "S14 Dataset")],
}

# S12 column order for the single, flattened (part A + part B) table.
S12_COLS = ["part", "locus", "gene_id", "aeth_chrom", "focal_tomato_chr",
            "neighbourhood_tomato_chr", "orthologed_window", "syntenic",
            "mcscanx_block", "duplication_class"]


def _s12_body(src):
    """Flatten the two-part synteny/duplication source into one 10-column table
    with a single header row and a `part` column (A = synteny, B = duplication)."""
    import re
    rows = [S12_COLS[:]]
    for raw in src.read_text().splitlines():
        if raw.startswith("#") or not raw.strip():
            continue
        f = raw.split("\t")
        if f[0] == "A":
            # A: locus gene_id aeth_chrom focal neighbourhood window syntenic block
            _, locus, gid, aeth, focal, nbhd, win, synt, block = f[:9]
            rows.append(["A", locus, gid, aeth, focal, nbhd, win, synt, block, ""])
        elif f[0] == "B":
            # B: duplicate-string duplication_class  ->  split locus / gene_id
            dup, cls = f[1], f[2]
            m = re.search(r"(Sol\w+)", dup)
            gid = m.group(1) if m else ""
            locus = dup.replace(gid, "").replace("()", "").strip().rstrip("(").strip()
            rows.append(["B", locus, gid, "", "", "", "", "", "", cls])
    return ["\t".join(r) for r in rows]


def main():
    manifest = []
    for n, (src, contents, source, cols) in sorted(DS.items()):
        if not src.exists():
            print(f"  MISSING S{n}: {src}"); continue
        if n == 12:
            body = _s12_body(src)
        else:
            body = [l for l in src.read_text().splitlines() if not l.startswith("#")]
            for old, new in BODY_SUBST.get(n, []):
                body = [l.replace(old, new) for l in body]
        dst = OUT / f"S{n}_Dataset.tsv"
        with dst.open("w") as fh:
            fh.write(f"# S{n} Dataset. {contents}\n")
            fh.write(f"# Source analysis: {source}\n")
            fh.write(f"# Columns:\n")
            for c, d in cols:
                fh.write(f"#   {c} — {d}\n")
            for l in body:
                fh.write(l + "\n")
        nrows = len(body) - 1  # minus header line
        manifest.append((f"S{n}_Dataset.tsv", nrows, contents))
        print(f"  S{n}_Dataset.tsv  ({nrows} data rows)")
    print(f"\nwrote {len(manifest)} datasets to {OUT}")
    return manifest


if __name__ == "__main__":
    main()
