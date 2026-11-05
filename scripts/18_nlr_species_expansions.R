#!/usr/bin/env Rscript
# Table 7 (Paper 2): per-species lineage-specific NLR expansion burden.
# Table 6 counted clades dominated by the aethiopicum+anguivi domestication lineage;
# this applies the SAME maximal-clade rule (>=8 tips, >=80% from the focal group)
# to each species on its own, so the four genomes can be compared directly: does
# the domestication lineage carry more private expansion than the wild rootstock
# donors (torvum, macrocarpon)? Tips that fall in no such clade are "dispersed"
# (shared/ancient context), reported as the complement.
suppressMessages({ library(treeio); library(ape) })

ROOT <- { a <- commandArgs(trailingOnly=FALSE); normalizePath(file.path(dirname(sub("^--file=","",a[grep("^--file=",a)])), "..")) }
TREE <- file.path(ROOT, "results/cluster_pull/nlr/tree/nlr_nbarc.treefile")
META <- file.path(ROOT, "results/cluster_pull/nlr/tree/nlr_tip_meta.tsv")
OUTT <- file.path(ROOT, "results/tables")
OUTS <- file.path(ROOT, "results/source_data")

sp_of <- function(x) sub("__.*", "", x)
SPP <- c("aethiopicum", "anguivi", "macrocarpon", "torvum")

td  <- tryCatch(read.iqtree(TREE), error = function(e) NULL)
phy <- if (is.null(td)) read.tree(TREE) else td@phylo
ntip <- length(phy$tip.label)

meta <- read.delim(META, header = FALSE,
                   col.names = c("tip", "species", "gene", "class"),
                   stringsAsFactors = FALSE)
meta <- meta[match(phy$tip.label, meta$tip), ]
meta$species[is.na(meta$species)] <- sp_of(phy$tip.label)[is.na(meta$species)]
meta$class[is.na(meta$class)]     <- "CNL/other"
sp_by_tip <- setNames(meta$species, meta$tip)

parent <- integer(ntip + phy$Nnode)
parent[phy$edge[, 2]] <- phy$edge[, 1]
ancestors_of <- function(nd) {
  out <- integer(0); p <- parent[nd]
  while (p != 0) { out <- c(out, p); p <- parent[p] }
  out
}

# precompute the tip set of every internal node once (extract.clade in a loop is slow)
clade_tips <- vector("list", ntip + phy$Nnode)
for (nd in (ntip + 1):(ntip + phy$Nnode)) {
  clade_tips[[nd]] <- tryCatch(extract.clade(phy, nd)$tip.label,
                               error = function(e) character(0))
}

# maximal clades with >=8 tips and >=80% from the focal species group
focal_clades <- function(focal) {
  cand <- integer(0)
  for (nd in (ntip + 1):(ntip + phy$Nnode)) {
    tips <- clade_tips[[nd]]
    if (length(tips) < 8) next
    if (mean(sp_by_tip[tips] %in% focal) >= 0.8) cand <- c(cand, nd)
  }
  keep <- vapply(cand, function(nd) !any(ancestors_of(nd) %in% cand), logical(1))
  cand[keep]
}

rows <- lapply(SPP, function(s) {
  nds  <- focal_clades(s)
  tips <- if (length(nds)) unique(unlist(clade_tips[nds])) else character(0)
  # tips of species s that sit inside one of its own expansion clades
  s_in <- sum(sp_by_tip[tips] == s)
  s_tot <- sum(sp_by_tip == s)
  data.frame(
    species          = s,
    NLR_total        = s_tot,
    expansion_clades = length(nds),
    tips_in_clades   = length(tips),
    focal_in_clades  = s_in,
    pct_focal_expand = round(100 * s_in / s_tot, 1),
    dispersed        = s_tot - s_in,
    stringsAsFactors = FALSE)
})
tab <- do.call(rbind, rows)

write.table(tab, file.path(OUTT, "Table7_NLR_species_expansions.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tab, file.path(OUTS, "Table7_NLR_species_expansions.csv"),
            sep = ",", quote = FALSE, row.names = FALSE)

message("wrote Table7_NLR_species_expansions")
print(tab, row.names = FALSE)
