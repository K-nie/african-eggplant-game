#!/usr/bin/env Rscript
# Supplemental Figure S1: gene trees of the nine GAME/SGT families, panels a-i in the order
# GAME1, GAME2, GAME4, GAME6, GAME7, GAME11, SGT1, SGT2, SGT3. ggtree, same styling as
# scripts/12_ggtree_game_figures.R (species-coloured tips, graded UFBoot node points, the
# S. aethiopicum + S. anguivi expansion clade shaded). Panel letters only: no titles or text.
#   family trees : results/cluster_pull/game/family/<gene>/iqtree/<gene>.treefile
#                  (IQ-TREE, ModelFinder, SH-aLRT/UFBoot), rooted on the tomato reference
#   GAME4 (c)    : results/game4_identity/og0000319.treefile, the full OG0000319 tree with tomato
#                  and potato GAME4 (UFBoot only), drawn unrooted as in the earlier Fig S1
# Output: figures_G3/FigS1_gene_trees.{tif,pdf} (7.0 x 9.0 in, Arial, 600 dpi LZW TIFF).
suppressMessages({
  library(treeio); library(ggtree); library(ggplot2); library(ape); library(patchwork)
})

ROOT <- { a <- commandArgs(trailingOnly = FALSE); normalizePath(file.path(dirname(sub("^--file=", "", a[grep("^--file=", a)])), "..")) }
FAM  <- file.path(ROOT, "results/cluster_pull/game/family")
OUT  <- file.path(ROOT, "figures_G3", "FigS1_gene_trees")
FONT <- "Arial"

GENES <- c("GAME1", "GAME2", "GAME4", "GAME6", "GAME7", "GAME11", "SGT1", "SGT2", "SGT3")
# tomato gene of each family (ITAG4.0 gene the reference protein maps to at 100%,
# results/pathway_ortholog_audit/README.md); the REF tip is labelled with it
TOMATO <- c(GAME1 = "Solyc07g043490", GAME2 = "Solyc07g043410", GAME4 = "Solyc12g006460",
            GAME6 = "Solyc07g043460", GAME7 = "Solyc07g062520", GAME11 = "Solyc07g043420",
            SGT1 = "Solyc06g007980", SGT2 = "Solyc09g061860", SGT3 = "Solyc04g071540")
OKABE <- c(aethiopicum = "#0072B2", anguivi = "#009E73", macrocarpon = "#E69F00",
           torvum = "#CC79A7", tomato = "#111111", potato = "#7F7F7F")
SP_LAB <- c(aethiopicum = "S. aethiopicum", anguivi = "S. anguivi", macrocarpon = "S. macrocarpon",
            torvum = "S. torvum", tomato = "S. lycopersicum", potato = "S. tuberosum")
SUPP_FILL <- c(`80–95` = "#BDBDBD", `≥95` = "#2F2F2F")

# tip metadata for both naming schemes (family trees: species__gene; OG0000319: aet_/ang_/mac_/tor_)
meta_df <- function(labs, gene) {
  sp <- ifelse(grepl("^REF|^TOMATO", labs), "tomato",
        ifelse(grepl("^POTATO", labs), "potato",
        ifelse(grepl("__", labs), sub("__.*", "", labs),
               c(aet = "aethiopicum", ang = "anguivi", mac = "macrocarpon", tor = "torvum")[sub("_.*", "", labs)])))
  gid <- ifelse(sp == "tomato", TOMATO[[gene]],
         ifelse(sp == "potato", "XP_006351981",
                sub("\\.[0-9]+$", "", sub("^(.*__|aet_|ang_|mac_|tor_)", "", labs))))
  data.frame(label = labs, species = unname(sp), gid = unname(gid), stringsAsFactors = FALSE)
}

# node subtending a monophyletic S. aethiopicum + S. anguivi clade of >= 3 tips (as script 12)
expansion_node <- function(phy, md) {
  dom <- md$label[md$species %in% c("aethiopicum", "anguivi")]
  if (length(dom) < 3) return(NA_integer_)
  nd <- tryCatch(getMRCA(phy, dom), error = function(e) NA_integer_)
  if (is.na(nd)) return(NA_integer_)
  tips <- phy$tip.label[intersect(phytools::getDescendants(phy, nd), seq_along(phy$tip.label))]
  if (length(tips) < 3) return(NA_integer_)
  if (mean(md$species[match(tips, md$label)] %in% c("aethiopicum", "anguivi")) >= 0.8) nd else NA_integer_
}

read_family <- function(gene) {
  if (gene == "GAME4") {
    phy <- read.tree(file.path(ROOT, "results/game4_identity/og0000319.treefile"))
    sup <- suppressWarnings(as.numeric(phy$node.label))
  } else {
    td  <- read.iqtree(file.path(FAM, gene, "iqtree", paste0(gene, ".treefile")))
    ref <- grep("^REF", td@phylo$tip.label, value = TRUE)
    td  <- treeio::root(td, outgroup = ref, edgelabel = TRUE)
    phy <- td@phylo
    d   <- as_tibble(td)
    sup <- suppressWarnings(as.numeric(d$UFboot[match(seq_len(Nnode(phy)) + Ntip(phy), d$node)]))
  }
  list(phy = phy, sup = data.frame(node = seq_len(Nnode(phy)) + Ntip(phy), UFboot = sup))
}

one_tree <- function(gene, legend = FALSE) {
  ft  <- read_family(gene)
  phy <- ft$phy
  md  <- meta_df(phy$tip.label, gene)
  xmax <- max(node.depth.edgelength(phy))
  hl  <- expansion_node(phy, md)
  p <- ggtree(phy, size = 0.45, colour = "grey25", ladderize = TRUE)
  if (!is.na(hl)) p <- p + geom_hilight(node = hl, fill = "#F4C77E", alpha = 0.30, extend = xmax * 0.9)
  p <- p %<+% md %<+% ft$sup +
    geom_tiplab(aes(label = gid, colour = species), size = 2.15, family = FONT,
                offset = xmax * 0.03, show.legend = FALSE) +
    geom_tippoint(aes(colour = species), size = 1.3) +
    geom_point2(aes(subset = !isTip & !is.na(UFboot) & UFboot >= 80,
                    fill = cut(UFboot, c(79.9, 95, Inf), labels = names(SUPP_FILL))),
                shape = 21, size = 1.5, colour = "grey20", stroke = 0.3) +
    scale_colour_manual(values = OKABE, labels = lapply(SP_LAB, function(x) bquote(italic(.(x)))), breaks = names(OKABE), name = NULL, drop = FALSE,
                        limits = names(OKABE),
                        guide = guide_legend(order = 1, ncol = 1, override.aes = list(size = 2))) +
    scale_fill_manual(values = SUPP_FILL, name = "UFBoot", drop = FALSE, na.translate = FALSE,
                      limits = names(SUPP_FILL), guide = guide_legend(order = 2, ncol = 1, override.aes = list(size = 2))) +
    geom_treescale(width = signif(xmax / 4, 1), x = 0, y = -0.9, fontsize = 2.15, linesize = 0.4, offset = 0.35, family = FONT) +
    scale_y_continuous(expand = expansion(add = c(1.3, 0.6))) +
    coord_cartesian(clip = "off") +
    xlim(0, xmax * 1.75) +
    theme_tree() +
    theme(text = element_text(family = FONT), plot.margin = margin(2, 4, 2, 2))
  if (!legend) p <- p + guides(colour = "none", fill = "none")
  p
}

panels <- lapply(GENES, function(g) one_tree(g, legend = g == "GAME4"))  # GAME4 has all six species and both UFBoot classes
names(panels) <- GENES
# rows sized to tip count: GAME4 (17 tips) and SGT1 (12) get the taller slots
design <- "
AB
CD
CE
FG
HG
IJ
"
fig <- wrap_plots(A = panels$GAME1, B = panels$GAME2, C = panels$GAME4, D = panels$GAME6,
                  E = panels$GAME7, F = panels$GAME11, G = panels$SGT1, H = panels$SGT2,
                  I = panels$SGT3, J = guide_area(), design = design) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 9, family = FONT),
        legend.position = "right", legend.box = "horizontal", legend.box.just = "top",
        legend.text = element_text(size = 6.5, family = FONT),
        legend.title = element_text(size = 6.5, family = FONT),
        legend.key.size = unit(0.7, "lines"), legend.margin = margin(0, 0, 0, 0))

ragg::agg_tiff(paste0(OUT, ".tif"), width = 7.0, height = 9.0, units = "in", res = 600,
               compression = "lzw", background = "white")
print(fig); invisible(dev.off())
# vector PDF through the macOS Quartz device (cairo is unavailable in this R build); Arial embedded as TrueType
quartz(file = paste0(OUT, ".pdf"), type = "pdf", width = 7.0, height = 9.0, family = FONT, bg = "white")
print(fig); invisible(dev.off())
cat("wrote", basename(OUT), "{tif,pdf}\n")
