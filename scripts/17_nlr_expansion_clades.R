#!/usr/bin/env Rscript
# Table 6 (Paper 2): composition of the domestication-lineage NLR expansion clades
# highlighted in Fig 9. Same maximal-clade rule as the figure (>=8 tips, >=80% of
# tips from the aethiopicum+anguivi domestication lineage), then for each clade we
# report species and NLR-class make-up plus the node's IQ-TREE support so the
# "lineage-specific expansion" claim is quantified, not just drawn.
suppressMessages({ library(treeio); library(ape) })

ROOT <- { a <- commandArgs(trailingOnly=FALSE); normalizePath(file.path(dirname(sub("^--file=","",a[grep("^--file=",a)])), "..")) }
TREE <- file.path(ROOT, "results/cluster_pull/nlr/tree/nlr_nbarc.treefile")
META <- file.path(ROOT, "results/cluster_pull/nlr/tree/nlr_tip_meta.tsv")
OUTT <- file.path(ROOT, "results/tables")
OUTS <- file.path(ROOT, "results/source_data")

sp_of <- function(x) sub("__.*", "", x)

td  <- tryCatch(read.iqtree(TREE), error = function(e) NULL)
phy <- if (is.null(td)) read.tree(TREE) else td@phylo
ntip <- length(phy$tip.label)

meta <- read.delim(META, header = FALSE,
                   col.names = c("tip", "species", "gene", "class"),
                   stringsAsFactors = FALSE)
meta <- meta[match(phy$tip.label, meta$tip), ]
meta$species[is.na(meta$species)] <- sp_of(phy$tip.label)[is.na(meta$species)]
meta$class[is.na(meta$class)]     <- "CNL/other"
sp_by_tip    <- setNames(meta$species, meta$tip)
class_by_tip <- setNames(meta$class,   meta$tip)

## ---------- node support lookup (SH-aLRT / UFBoot) ----------
# read.iqtree stores internal-node labels "SHaLRT/UFboot"; recover both columns
supp <- data.frame(node = integer(0), shalrt = numeric(0), ufboot = numeric(0))
if (!is.null(td)) {
  d <- as.data.frame(td@data)
  # column names vary by treeio version; find them defensively
  ncol_shalrt <- intersect(c("SH_aLRT", "SHaLRT"), names(d))
  ncol_ufboot <- intersect(c("UFboot", "UFBoot", "UFbootstrap"), names(d))
  if (length(ncol_shalrt) && length(ncol_ufboot)) {
    supp <- data.frame(node   = as.integer(d$node),
                       shalrt = suppressWarnings(as.numeric(d[[ncol_shalrt[1]]])),
                       ufboot = suppressWarnings(as.numeric(d[[ncol_ufboot[1]]])))
  }
}
supp_of <- function(nd) {
  r <- supp[supp$node == nd, ]
  if (nrow(r) == 0) c(NA_real_, NA_real_) else c(r$shalrt[1], r$ufboot[1])
}

## ---------- maximal domestication-lineage clades (same rule as Fig 9) ----------
parent <- integer(ntip + phy$Nnode)
parent[phy$edge[, 2]] <- phy$edge[, 1]
ancestors_of <- function(nd) {
  out <- integer(0); p <- parent[nd]
  while (p != 0) { out <- c(out, p); p <- parent[p] }
  out
}
dom <- c("aethiopicum", "anguivi")
cand <- integer(0)
for (nd in (ntip + 1):(ntip + phy$Nnode)) {
  tips <- tryCatch(extract.clade(phy, nd)$tip.label, error = function(e) character(0))
  if (length(tips) < 8) next
  if (mean(sp_by_tip[tips] %in% dom) >= 0.8) cand <- c(cand, nd)
}
keep <- vapply(cand, function(nd) !any(ancestors_of(nd) %in% cand), logical(1))
hl_nodes <- cand[keep]

## ---------- per-clade composition ----------
rows <- lapply(seq_along(hl_nodes), function(i) {
  nd   <- hl_nodes[i]
  tips <- extract.clade(phy, nd)$tip.label
  sp   <- sp_by_tip[tips]; cl <- class_by_tip[tips]
  s    <- supp_of(nd)
  data.frame(
    clade        = paste0("EXP", sprintf("%02d", i)),
    node         = nd,
    n_tips       = length(tips),
    aethiopicum  = sum(sp == "aethiopicum"),
    anguivi      = sum(sp == "anguivi"),
    macrocarpon  = sum(sp == "macrocarpon"),
    torvum       = sum(sp == "torvum"),
    dom_frac     = round(mean(sp %in% dom), 3),
    TNL          = sum(cl == "TNL"),
    RNL          = sum(cl == "RNL"),
    `CNL/other`  = sum(cl == "CNL/other"),
    SH_aLRT      = s[1],
    UFboot       = s[2],
    check.names  = FALSE, stringsAsFactors = FALSE)
})
tab <- do.call(rbind, rows)
tab <- tab[order(-tab$n_tips), ]
tab$clade <- paste0("EXP", sprintf("%02d", seq_len(nrow(tab))))  # renumber by size

write.table(tab, file.path(OUTT, "Table6_NLR_expansion_clades.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(tab, file.path(OUTS, "Table6_NLR_expansion_clades.csv"),
            sep = ",", quote = FALSE, row.names = FALSE)

message("wrote Table6_NLR_expansion_clades  (", nrow(tab), " clades, ",
        sum(tab$n_tips), " tips; ",
        sum(tab$aethiopicum + tab$anguivi), " domestication-lineage, ",
        sum(tab$macrocarpon + tab$torvum), " other)")
