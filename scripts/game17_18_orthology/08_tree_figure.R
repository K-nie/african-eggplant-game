#!/usr/bin/env Rscript
# Step 1c figure: ML gene tree (IQ-TREE, rooted on Solyc11g010760), tips coloured by species, ggtree.
# Node labels: UFBoot, shown where >= 70. No in-figure title. Arial.
suppressPackageStartupMessages({library(ggtree); library(treeio); library(ggplot2); library(ape)})
T <- "results/game17_18_orthology/1c_tree"
tr <- read.tree(file.path(T, "game17_18.treefile"))
tr <- root(tr, outgroup = "tomato|Solyc11g010760", resolve.root = TRUE)
tr <- ladderize(tr, right = FALSE)
sp  <- sub("\\|.*", "", tr$tip.label)
gid <- sub(".*\\|", "", tr$tip.label)
named <- c(Solyc07g043490 = "GAME1", Solyc07g043410 = "GAME2", Solyc07g043480 = "GAME17", Solyc07g043500 = "GAME18",
           Solyc11g010760 = "outgroup")
lab <- ifelse(gid %in% names(named), paste0(gid, " (", named[gid], ")"), gid)
lab <- sub("_UniProt_A0A3Q7EZV4", " (UniProt A0A3Q7EZV4)", lab)
# candidate loci used as GAME17 / GAME18 in the manuscript tables
cand <- c("Solaet3_07g008740","Solang8_07g008430","Solmac3_04g007640","Soltor1_04g008260",
          "Solaet3_12g007260","Solang8_12g006750","Solmac3_12g006910","Soltor1_04g028260")
lab <- ifelse(gid %in% cand, paste0(lab, " *"), lab)
td <- data.frame(label = tr$tip.label, species = factor(sp, levels = c("tomato","aethiopicum","anguivi","macrocarpon","torvum")),
                 lab = lab, bold = gid %in% c(names(named)[1:4], "Solyc02g065670", "Solyc02g065670_UniProt_A0A3Q7EZV4"))
# Okabe-Ito
pal <- c(tomato = "#000000", aethiopicum = "#E69F00", anguivi = "#56B4E9", macrocarpon = "#009E73", torvum = "#CC79A7")
spl <- c(tomato = "S. lycopersicum", aethiopicum = "S. aethiopicum", anguivi = "S. anguivi", macrocarpon = "S. macrocarpon", torvum = "S. torvum")
nl <- tr$node.label; uf <- suppressWarnings(as.numeric(sub(".*/", "", nl)))
nd <- data.frame(node = Ntip(tr) + seq_along(nl), uf = uf)
p <- ggtree(tr, linewidth = 0.3) %<+% td
p$data <- merge(p$data, nd, by = "node", all.x = TRUE, sort = FALSE)
p <- p + geom_tiplab(aes(label = lab, colour = species, fontface = ifelse(bold, "bold", "plain")),
                     size = 1.9, family = "Arial", offset = 0.01, show.legend = FALSE) +
  geom_tippoint(aes(colour = species), size = 0.9) +
  geom_text(data = subset(p$data, !isTip & !is.na(uf) & uf >= 70), aes(label = uf),
            size = 1.5, family = "Arial", hjust = 1.15, vjust = -0.45, colour = "grey30") +
  scale_colour_manual(values = pal, labels = spl, name = NULL, drop = FALSE) +
  geom_treescale(x = 0, y = -2, width = 0.2, fontsize = 2, family = "Arial", linesize = 0.3) +
  coord_cartesian(clip = "off") + xlim(0, max(p$data$x) * 1.45) +
  theme_tree() +
  theme(text = element_text(family = "Arial"), legend.position = c(0.08, 0.93),
        legend.text = element_text(size = 6, face = "italic"), legend.key.size = unit(3, "mm"),
        plot.margin = margin(2, 2, 2, 2, "mm")) +
  guides(colour = guide_legend(override.aes = list(size = 2)))
# optional args: output stem (default 1c_tree/Fig_game17_18_gene_tree) and dpi (default 300).
# The supplemental-figure build (scripts/game17_18_removal/10_figS_gene_tree.sh) writes figures_G3/ at 600 dpi.
args <- commandArgs(trailingOnly = TRUE)
stem <- if (length(args) >= 1) args[1] else file.path(T, "Fig_game17_18_gene_tree")
dpi  <- if (length(args) >= 2) as.numeric(args[2]) else 300
W <- if (length(args) >= 3) as.numeric(args[3]) else 183   # mm
H <- if (length(args) >= 4) as.numeric(args[4]) else 247   # mm
ggsave(paste0(stem, ".pdf"), p, width = W, height = H, units = "mm", device = cairo_pdf)
if (length(args) >= 1) {
  ggsave(paste0(stem, ".tif"), p, width = W, height = H, units = "mm", dpi = dpi, device = "tiff",
         compression = "lzw", type = "cairo")
} else {
  ggsave(paste0(stem, ".png"), p, width = 183, height = 247, units = "mm", dpi = dpi)
}
write.tree(tr, file.path(T, "game17_18.rooted.nwk"))
