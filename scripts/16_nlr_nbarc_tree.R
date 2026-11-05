#!/usr/bin/env Rscript
# Figure 9 (Paper 2): NB-ARC backbone phylogeny of the whole NLR immune repertoire
# across the four Solanum genomes. Every NLR carries the NB-ARC nucleotide-binding
# module, so a single tree over that domain (1,460 tips) shows how the receptor
# arsenal is partitioned: shared ancient clades vs lineage-specific expansions.
# Fan layout, tips coloured by species, outer ring encodes NLR class (TNL / RNL /
# CNL-other), deep well-supported nodes carry a support dot, and clades that are
# dominated by the domestication lineage (aethiopicum + anguivi) are highlighted to
# echo the organ-targeted expansion story from Paper 1 in an immunity context.
#
# Inputs (pull from cluster after HTCondor job nlr_tree.sh finishes):
#   results/cluster_pull/nlr/tree/nlr_nbarc.treefile   (IQ-TREE3, SH-aLRT/UFBoot labels)
#   results/cluster_pull/nlr/tree/nlr_tip_meta.tsv     (tip, species, gene, class)
suppressMessages({
  library(treeio); library(ggtree); library(ggplot2)
  library(ape); library(ggnewscale)
})

ROOT <- { a <- commandArgs(trailingOnly=FALSE); normalizePath(file.path(dirname(sub("^--file=","",a[grep("^--file=",a)])), "..")) }
TREE <- file.path(ROOT, "results/cluster_pull/nlr/tree/nlr_nbarc.treefile")
META <- file.path(ROOT, "results/cluster_pull/nlr/tree/nlr_tip_meta.tsv")
OUT  <- file.path(ROOT, "results/figures")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(TREE)) stop("tree not pulled yet: ", TREE)

OKABE <- c(aethiopicum = "#0072B2", anguivi = "#009E73",
           macrocarpon = "#E69F00", torvum = "#CC79A7")
SP_LAB <- c(aethiopicum = "S. aethiopicum", anguivi = "S. anguivi",
            macrocarpon = "S. macrocarpon", torvum = "S. torvum")
CLASS_FILL <- c(`TNL` = "#762A83", `RNL` = "#1B7837", `CNL/other` = "#B8B8B8")

sp_of <- function(x) sub("__.*", "", x)

## ---------- read tree + metadata ----------
td  <- tryCatch(read.iqtree(TREE), error = function(e) NULL)
phy <- if (is.null(td)) read.tree(TREE) else td@phylo
ntip <- length(phy$tip.label)

meta <- read.delim(META, header = FALSE,
                   col.names = c("tip", "species", "gene", "class"),
                   stringsAsFactors = FALSE)
# align metadata to the tips actually in the tree
meta <- meta[match(phy$tip.label, meta$tip), ]
meta$species[is.na(meta$species)] <- sp_of(phy$tip.label)[is.na(meta$species)]
meta$class[is.na(meta$class)]     <- "CNL/other"
rownames(meta) <- phy$tip.label

## ---------- find domestication-lineage expansion clades ----------
# parent lookup from the edge matrix for maximal-node filtering
parent <- integer(ntip + phy$Nnode)
parent[phy$edge[, 2]] <- phy$edge[, 1]
ancestors_of <- function(nd) {
  out <- integer(0); p <- parent[nd]
  while (p != 0) { out <- c(out, p); p <- parent[p] }
  out
}
dom <- c("aethiopicum", "anguivi")
sp_by_tip <- setNames(meta$species, meta$tip)
cand <- integer(0); cand_n <- integer(0)
for (nd in (ntip + 1):(ntip + phy$Nnode)) {
  tips <- tryCatch(extract.clade(phy, nd)$tip.label, error = function(e) character(0))
  n <- length(tips)
  if (n < 8) next
  frac <- mean(sp_by_tip[tips] %in% dom)
  if (frac >= 0.8) { cand <- c(cand, nd); cand_n <- c(cand_n, n) }
}
# keep only maximal clades (drop a node if an ancestor is also a candidate)
keep <- vapply(cand, function(nd) !any(ancestors_of(nd) %in% cand), logical(1))
hl_nodes <- cand[keep]

## ---------- base fan tree ----------
# build from the treedata (td) when available so UFBoot support is in the plot data
tree_input <- if (!is.null(td)) td else phy
p <- ggtree(tree_input, layout = "fan", open.angle = 12, size = 0.18, colour = "grey55")

# expansion-clade highlights (fixed fill, no legend/scale collision)
for (nd in hl_nodes) {
  p <- p + geom_hilight(node = nd, fill = "#F4C77E", alpha = 0.35, extend = 0)
}

# tips coloured by species
p <- p %<+% meta +
  geom_tippoint(aes(colour = species), size = 0.55, stroke = 0) +
  scale_colour_manual(values = OKABE, labels = SP_LAB, name = "species",
                      guide = guide_legend(order = 1, override.aes = list(size = 3))) +
  theme(legend.position = "right",
        legend.text = element_text(size = 7, face = "italic"),
        legend.title = element_text(size = 8),
        plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 8, colour = "grey35"))

## ---------- outer ring: NLR class ----------
# gheatmap reprojects the plot data and breaks the pre-existing tippoint layer
# on this ggplot2 4.x stack, so the class ring is drawn as an aligned point layer.
tipdat <- p$data[p$data$isTip, c("y", "label")]
tipdat$class <- factor(meta$class[match(tipdat$label, meta$tip)],
                       levels = names(CLASS_FILL))
# aligned ring at a constant radius just outside the deepest tip: encloses every
# tip, frames the fan, and keeps the radial envelope symmetric so ggtree centres
# the plot (a per-tip ring shrinks the envelope asymmetrically and off-centres it).
tipdat$xr <- max(p$data$x[p$data$isTip], na.rm = TRUE) * 1.02
p <- p + new_scale_colour() +
  geom_point(data = tipdat, aes(x = xr, y = y, colour = class),
             size = 0.7, stroke = 0, inherit.aes = FALSE) +
  scale_colour_manual(values = CLASS_FILL, name = "NLR class", na.translate = FALSE,
                      guide = guide_legend(order = 2, override.aes = list(size = 3)))

## ---------- titles ----------
counts <- table(meta$species)[c("aethiopicum","anguivi","macrocarpon","torvum")]
sub <- paste0(ntip, " NB-ARC domains  (",
              paste(sprintf("%s %d", c("aeth","ang","mac","tor"), counts), collapse = ", "),
              ")  ·  ", length(hl_nodes), " domestication-lineage expansion clades")
p <- p + ggtitle("NLR NB-ARC backbone phylogeny", subtitle = sub)

ggsave(file.path(OUT, "Fig9_nlr_nbarc_tree.pdf"), p, width = 8.2, height = 8.2)
ggsave(file.path(OUT, "Fig9_nlr_nbarc_tree.png"), p, width = 8.2, height = 8.2, dpi = 400)
ggsave(file.path(OUT, "Fig9_nlr_nbarc_tree.tiff"), p, width = 8.2, height = 8.2, dpi = 400)
message("wrote Fig9_nlr_nbarc_tree.{pdf,png,tiff}  (", ntip, " tips, ",
        length(hl_nodes), " expansion clades)")
