#!/usr/bin/env Rscript
# GAME/SGT phylogeny figures with ggtree (publication styling).
#   (a) per-gene single-gene tree: IQ-TREE (ModelFinder + UFBoot/SH-aLRT), rooted
#       on the tomato reference, tips coloured by species, graded UFBoot node
#       points, aethiopicum+anguivi expansion clade highlighted when monophyletic.
#   (b) per-gene ggtree tanglegram RAxML-NG vs IQ-TREE (two panels + connectors).
#   (c) per-gene ggtree tanglegram gene tree vs RQ0 species tree.
#   (d) composite facet of all gene trees.
# Numeric congruence (cophenetic r, RF) is computed elsewhere (script 11).
suppressMessages({
  library(treeio); library(ggtree); library(ggplot2)
  library(ape); library(patchwork); library(phytools)
})

ROOT <- { a <- commandArgs(trailingOnly=FALSE); normalizePath(file.path(dirname(sub("^--file=","",a[grep("^--file=",a)])), "..")) }
FAM  <- file.path(ROOT, "results/cluster_pull/game/family")
OUT  <- file.path(ROOT, "results/figures/genetrees")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

GENES <- c("GAME1","GAME2","GAME4","GAME6","GAME7","GAME11",
           "GAME18","SGT1","SGT2","SGT3")
OKABE <- c(aethiopicum="#0072B2", anguivi="#009E73",
           macrocarpon="#E69F00", torvum="#CC79A7", tomato="#111111")
SP_LAB <- c(aethiopicum="S. aethiopicum", anguivi="S. anguivi",
            macrocarpon="S. macrocarpon", torvum="S. torvum",
            tomato="S. lycopersicum (ref)")
SUPP_FILL <- c(`80–95`="#BDBDBD", `≥95`="#2F2F2F")

sp_of <- function(lab) ifelse(grepl("^REF", lab), "tomato", sub("__.*", "", lab))
gid_of <- function(lab) ifelse(grepl("^REF", lab), "S. lycopersicum ref",
                               sub(".*__", "", lab))

SPECIES_NWK <- "((aethiopicum:0.0022,anguivi:0.0017):0.0105,macrocarpon:0.0129,torvum:0.0542);"

meta_df <- function(labs) data.frame(
  label = labs, species = sp_of(labs), gid = gid_of(labs),
  stringsAsFactors = FALSE)

# node subtending a monophyletic aethiopicum+anguivi clade of >= 3 tips (the
# tandem-expansion signature); NA when the domesticated copies are not a clade.
expansion_node <- function(phy, md) {
  dom <- md$label[md$species %in% c("aethiopicum", "anguivi")]
  if (length(dom) < 3) return(NA_integer_)
  nd <- tryCatch(getMRCA(phy, dom), error = function(e) NA_integer_)
  if (is.na(nd)) return(NA_integer_)
  desc <- tryCatch(getDescendants(phy, nd), error = function(e) integer(0))
  tips <- desc[desc <= length(phy$tip.label)]
  if (length(tips) < 3) return(NA_integer_)
  labs <- phy$tip.label[tips]
  frac <- mean(md$species[match(labs, md$label)] %in% c("aethiopicum", "anguivi"))
  if (frac >= 0.8) nd else NA_integer_
}

base_theme <- theme_tree() +
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.margin = margin(0, 0, 0, 0),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7),
        legend.key.size = unit(0.9, "lines"),
        plot.title = element_text(face = "bold.italic", size = 11),
        plot.subtitle = element_text(size = 7.5, colour = "grey35"),
        plot.margin = margin(6, 10, 4, 6))

## ---------- (a) single-gene ggtree ----------
one_tree <- function(gene) {
  tf <- file.path(FAM, gene, "iqtree", paste0(gene, ".treefile"))
  if (!file.exists(tf)) return(invisible(NULL))
  td  <- read.iqtree(tf)
  phy <- td@phylo
  md  <- meta_df(phy$tip.label)
  n   <- length(phy$tip.label)
  xmax <- max(node.depth.edgelength(phy))
  hl  <- expansion_node(phy, md)

  p <- ggtree(td, size = 0.75, colour = "grey25", ladderize = TRUE)
  if (!is.na(hl)) {
    p <- p + geom_hilight(node = hl, fill = "#F4C77E", alpha = 0.28,
                          extend = xmax * 1.55)
  }
  p <- p %<+% md +
    geom_tiplab(aes(label = gid, colour = species), size = 2.5,
                fontface = "italic", offset = xmax * 0.02) +
    geom_tippoint(aes(colour = species), size = 2.6) +
    geom_point2(aes(subset = !isTip & !is.na(as.numeric(UFboot)) &
                      as.numeric(UFboot) >= 80,
                    fill = cut(as.numeric(UFboot), c(79.9, 95, Inf),
                               labels = names(SUPP_FILL))),
                shape = 21, size = 2.3, colour = "grey20", stroke = 0.35) +
    scale_colour_manual(values = OKABE, labels = SP_LAB, name = NULL,
                        breaks = names(OKABE),
                        guide = guide_legend(order = 1, override.aes =
                                               list(label = "", size = 3))) +
    scale_fill_manual(values = SUPP_FILL, name = "UFBoot", drop = FALSE,
                      na.translate = FALSE,
                      guide = guide_legend(order = 2, override.aes =
                                             list(size = 3))) +
    geom_treescale(width = signif(xmax / 3, 2), fontsize = 2.2,
                   linesize = 0.5, offset = 0.5) +
    ggtitle(gene) +   # per-panel subtitle removed: keep only the panel letter + gene name
    base_theme +
    coord_cartesian(clip = "off") +
    xlim(0, xmax * 1.95)
  h <- max(2.6, 0.36 * n + 1.1)
  ggsave(file.path(OUT, paste0(gene, "_ggtree.pdf")), p, width = 5.6, height = h)
  ggsave(file.path(OUT, paste0(gene, "_ggtree.png")), p, dpi = 300,
         width = 5.6, height = h)
  invisible(p)
}

## ---------- ggtree tanglegram (two panels + connector strip) ----------
tip_y <- function(p) { d <- p$data[p$data$isTip, ]; setNames(d$y, d$label) }

panel_tree <- function(tr, title, reverse = FALSE) {
  md <- meta_df(tr$tip.label)
  xm <- max(node.depth.edgelength(tr))
  g <- ggtree(tr, size = 0.6, colour = "grey25") %<+% md +
    geom_tippoint(aes(colour = species), size = 1.9) +
    geom_tiplab(aes(label = gid, colour = species), size = 1.9,
                fontface = "italic", hjust = if (reverse) 1 else 0,
                offset = xm * (if (reverse) -0.02 else 0.02)) +
    scale_colour_manual(values = OKABE, guide = "none") +
    ggtitle(title) +
    theme_tree() +
    theme(plot.title = element_text(size = 8.5, hjust = if (reverse) 0.95 else 0.05,
                                    face = "bold", colour = "grey25"))
  if (reverse) {
    g <- g + scale_x_reverse(limits = c(xm * 2.0, 0))
  } else {
    g <- g + xlim(0, xm * 2.0)
  }
  g
}

tanglegram <- function(gene, tL, tR, labL, labR, assoc = NULL, fname) {
  nL <- length(tL$tip.label); nR <- length(tR$tip.label)
  ymax <- max(nL, nR)
  pL <- panel_tree(tL, labL, reverse = FALSE) + ylim(0.5, ymax + 0.5)
  pR <- panel_tree(tR, labR, reverse = TRUE)  + ylim(0.5, ymax + 0.5)
  yL <- tip_y(pL); yR <- tip_y(pR)
  if (is.null(assoc)) {
    keys <- intersect(names(yL), names(yR))
    seg <- data.frame(lab = keys, y1 = yL[keys], y2 = yR[keys])
  } else {
    seg <- do.call(rbind, lapply(names(yL), function(l) {
      r <- assoc[[l]]
      if (is.null(r) || !(r %in% names(yR))) return(NULL)
      data.frame(lab = l, y1 = yL[[l]], y2 = yR[[r]])
    }))
  }
  seg$species <- sp_of(seg$lab)
  mid <- ggplot(seg) +
    geom_segment(aes(x = 0, xend = 1, y = y1, yend = y2, colour = species),
                 linewidth = 0.5, alpha = 0.75, lineend = "round") +
    scale_colour_manual(values = OKABE, guide = "none") +
    xlim(0, 1) + ylim(0.5, ymax + 0.5) + theme_void()
  comb <- pL + mid + pR + plot_layout(widths = c(4, 1.3, 4)) +
    plot_annotation(title = gene,
                    theme = theme(plot.title =
                                    element_text(face = "bold.italic", size = 10)))
  ggsave(fname, comb, width = 6.8, height = max(2.6, 0.34 * ymax + 1.1))
  invisible(comb)
}

## ---------- run ----------
sptree <- read.tree(text = SPECIES_NWK)
for (gene in GENES) {
  message("ggtree: ", gene)
  one_tree(gene)
  tf <- file.path(FAM, gene, "iqtree", paste0(gene, ".treefile"))
  rf <- file.path(FAM, gene, "raxml", paste0(gene, ".raxml.support"))
  if (!file.exists(tf) || !file.exists(rf)) next
  iqp <- read.iqtree(tf)@phylo
  rxp <- read.tree(rf)
  ref <- grep("^REF", iqp$tip.label, value = TRUE)[1]
  iqp <- root(iqp, outgroup = ref, resolve.root = TRUE)
  rxp <- root(rxp, outgroup = ref, resolve.root = TRUE)
  tanglegram(gene, rxp, iqp, "RAxML-NG", "IQ-TREE", assoc = NULL,
             fname = file.path(OUT, paste0(gene, "_tangle_raxml_iqtree.pdf")))
  amap <- as.list(setNames(sp_of(iqp$tip.label), iqp$tip.label))
  amap <- lapply(amap, function(s) if (s == "tomato") NULL else s)
  tanglegram(gene, iqp, sptree, "gene tree", "species tree", assoc = amap,
             fname = file.path(OUT, paste0(gene, "_tangle_gene_species.pdf")))
}

## ---------- (d) composite facet ----------
tds <- lapply(GENES, function(g) {
  tf <- file.path(FAM, g, "iqtree", paste0(g, ".treefile"))
  if (!file.exists(tf)) return(NULL)
  t <- read.iqtree(tf)@phylo
  t$tip.label <- sp_of(t$tip.label)   # collapse to species for the overview
  t
})
names(tds) <- GENES
tds <- tds[!sapply(tds, is.null)]
class(tds) <- "multiPhylo"
pc <- ggtree(tds, size = 0.5, colour = "grey25") +
  facet_wrap(~.id, scales = "free", ncol = 4) +
  theme_tree2() +
  theme(strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text = element_text(face = "bold", size = 8.5),
        panel.spacing = unit(0.6, "lines"))
ggsave(file.path(OUT, "GAME_genetrees_composite.pdf"), pc, width = 9, height = 6)
ggsave(file.path(OUT, "GAME_genetrees_composite.png"), pc, dpi = 300,
       width = 9, height = 6)

message("done -> ", OUT)
