#!/usr/bin/env Rscript
# Main-text tree + gene-map panels on the established pipeline, rendered at their
# EXACT final print size so R font sizes are true printed sizes (composited 1:1 in
# Python; journal limit 7.0 x 9.0 in).
#   ggtree  -> Fig 2 species tree, Fig 4b GAME4 tree, Fig 4c SGT1 tree,
#              Fig 6a GAME4 9-tip pruned tree, Supp Fig S6a gCF 4-taxon tree
#   gggenes -> Fig 5 SGT1 tandem array, Fig 6b GAME4 neighbourhoods
# Text sizes: geom sizes are mm (1 mm = 2.845 pt); tip labels 2.1 mm = 6.0 pt,
# node labels 1.8 mm = 5.1 pt, treescale 1.9 mm = 5.4 pt (all >= 5 pt printed).
suppressMessages({
  library(ggtree); library(ggplot2); library(ape); library(gggenes)
})
ROOT <- { a <- commandArgs(trailingOnly=FALSE); normalizePath(file.path(dirname(sub("^--file=","",a[grep("^--file=",a)])), "..")) }
OUT  <- file.path(ROOT, "results/figures/rebuild"); dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
FAM  <- "Arial"
TIP <- 2.1; NODE <- 1.8; SCL <- 1.9

OKABE <- c(aethiopicum="#0072B2", anguivi="#009E73", macrocarpon="#E69F00",
           torvum="#CC79A7", tomato="#111111", potato="#D55E00")
SP_LAB <- c(aethiopicum="S. aethiopicum", anguivi="S. anguivi", macrocarpon="S. macrocarpon",
            torvum="S. torvum", tomato="S. lycopersicum", potato="S. tuberosum")
SUPP_FILL <- c(`80–95`="#BDBDBD", `≥95`="#2F2F2F")

# ragg renders Arial via systemfonts; final TIFF/PDF are composited from these
# 600-dpi PNGs in Python at 1:1 scale.
ggsv <- function(p, stem, w, h) {
  ragg::agg_png(file.path(OUT, paste0(stem, ".png")), width=w, height=h, units="in",
                res=600, background="white"); print(p); invisible(dev.off())
  message(sprintf("%-32s %.2f x %.2f in", stem, w, h))
}
ub <- function(lab) suppressWarnings(as.numeric(sub(".*/", "", lab)))
ufboot_layer <- function() geom_point2(
  aes(subset = !isTip & !is.na(ub(label)) & ub(label) >= 80,
      fill = cut(ub(label), c(79.9, 95, Inf), labels = names(SUPP_FILL))),
  shape = 21, size = 1.6, colour = "grey20", stroke = 0.25)
col_scale  <- scale_colour_manual(values = OKABE, guide = "none")
fill_scale <- scale_fill_manual(values = SUPP_FILL, guide = "none", drop = FALSE, na.translate = FALSE)
tree_theme <- theme_tree() + theme(text = element_text(family = FAM, size = 6),
                                   plot.margin = margin(2, 2, 2, 2))

############################## Fig 2  species tree ##############################
sp <- read.tree(file.path(ROOT,"results/cluster_pull/phylo/supermatrix/sco_supermatrix.named.treefile"))
sp <- root(sp, outgroup="torvum", resolve.root=TRUE)
spd <- data.frame(label=sp$tip.label, species=sp$tip.label)
xm <- max(node.depth.edgelength(sp))
p2 <- ggtree(sp, linewidth=0.8, colour="grey25", ladderize=TRUE) %<+% spd +
  geom_tiplab(aes(label=SP_LAB[species], colour=species), size=3.2, fontface="italic",
              family=FAM, offset=xm*0.02) +
  geom_tippoint(aes(colour=species), size=3) +
  # UFBoot/SH-aLRT and gene concordance factor on the one informative branch
  geom_nodelab(aes(label=ifelse(grepl("/",label), paste0(label, "; gCF 90"), "")),
               size=2.4, hjust=1.08, vjust=-0.6, colour="grey30", family=FAM) +
  col_scale + geom_treescale(width=0.01, fontsize=2.4, linesize=0.5, offset=0.3, family=FAM) +
  coord_cartesian(clip="off") + xlim(0, xm*1.9) + tree_theme
ggsv(p2, "Fig2_species_tree", 5.2, 2.8)

############################## Supp Fig S6a  gCF 4-taxon tree ##############################
anc <- getMRCA(sp, c("aethiopicum","anguivi"))
p6s <- ggtree(sp, linewidth=0.7, colour="grey25", ladderize=TRUE, branch.length="none") %<+% spd +
  geom_tiplab(aes(label=SP_LAB[species], colour=species), size=2.5, fontface="italic",
              family=FAM, offset=0.08) +
  geom_tippoint(aes(colour=species), size=2.2) +
  geom_point2(aes(subset=(node==anc)), shape=21, size=1.9, fill="#238B45", colour="grey20") +
  geom_text2(aes(subset=(node==anc), label="gCF 90.0% (1,800/2,000)"),
             size=2.1, hjust=1.06, vjust=-0.7, colour="#238B45", family=FAM) +
  col_scale + coord_cartesian(clip="off") + xlim(-0.05, 4.6) + tree_theme
ggsv(p6s, "FigS6a_gcf_tree", 3.3, 2.4)

############################## Fig 4b / 4c orthogroup trees ##############################
sp_of2  <- function(lab) ifelse(grepl("^REF", lab), "tomato", sub("__.*","",lab))
gid_of2 <- function(lab) ifelse(grepl("^REF", lab), "S. lycopersicum ref",
                                sub("\\.\\d+$", "", sub(".*__","",lab)))   # full gene ID, isoform dropped
family_tree <- function(treefile, stem, w, h) {
  phy <- read.tree(treefile)                                   # node.label = "SH_aLRT/UFboot"
  ref <- grep("^REF", phy$tip.label, value=TRUE)[1]
  phy <- ape::root(phy, outgroup=ref, resolve.root=TRUE)      # ape keeps branch lengths
  md  <- data.frame(label=phy$tip.label, species=sp_of2(phy$tip.label), gid=gid_of2(phy$tip.label))
  xm  <- max(node.depth.edgelength(phy))
  p <- ggtree(phy, linewidth=0.45, colour="grey25", ladderize=TRUE) %<+% md +
    geom_tiplab(aes(label=gid, colour=species), size=TIP, fontface="italic", family=FAM,
                offset=xm*0.03) +
    geom_tippoint(aes(colour=species), size=1.3) +
    ufboot_layer() + col_scale + fill_scale +
    geom_treescale(width=signif(xm/4,1), fontsize=SCL, linesize=0.4, offset=0.35, family=FAM) +
    coord_cartesian(clip="off") + xlim(0, xm*1.62) + tree_theme
  ggsv(p, stem, w, h)
}
family_tree(file.path(ROOT,"results/cluster_pull/game/family/GAME4/iqtree/GAME4.treefile"),
            "Fig4b_GAME4_tree", 3.45, 3.70)
family_tree(file.path(ROOT,"results/cluster_pull/game/family/SGT1/iqtree/SGT1.treefile"),
            "Fig4c_SGT1_tree", 3.45, 3.70)

############################## Fig 6a  GAME4 9-tip pruned tree ##############################
# pruned to the monophyletic MRCA of the chr10 + chr8 GAME4 lineages + tomato + potato GAME4
KEEP <- c("aet_Solaet3_08g005700.1","ang_Solang8_08g006260.1","mac_Solmac3_08g005930.1",
          "tor_Soltor1_08g005850.1","aet_Solaet3_10g021600.1","ang_Solang8_10g021550.1",
          "mac_Solmac3_10g020950.1","TOMATO_GAME4_NP001352903","POTATO_GAME4_XP006351981")
og  <- read.tree(file.path(ROOT,"results/game4_identity/og0000319.treefile"))
sub <- extract.clade(og, getMRCA(og, KEEP))
sp6 <- function(l) ifelse(grepl("^TOMATO",l),"tomato", ifelse(grepl("^POTATO",l),"potato",
         c(aet="aethiopicum",ang="anguivi",mac="macrocarpon",tor="torvum")[sub("_.*","",l)]))
lab6 <- function(l) {
  if (grepl("^TOMATO",l)) return("tomato GAME4"); if (grepl("^POTATO",l)) return("potato GAME4")
  paste0(SP_LAB[sp6(l)], " ", ifelse(grepl("_08g",l),"chr8","chr10")) }
md6 <- data.frame(label=sub$tip.label, species=sp6(sub$tip.label),
                  gid=sapply(sub$tip.label, lab6), stringsAsFactors=FALSE)
xm6 <- max(node.depth.edgelength(sub))
p6 <- ggtree(sub, linewidth=0.5, colour="grey25", ladderize=TRUE) %<+% md6 +
  geom_tiplab(aes(label=gid, colour=species), size=TIP, fontface="italic", family=FAM,
              offset=xm6*0.03) +
  geom_tippoint(aes(colour=species), size=1.4) +
  geom_nodelab(aes(label=label), size=NODE, hjust=1.25, vjust=-0.5, colour="grey35", family=FAM) +
  col_scale +
  geom_treescale(width=signif(xm6/4,1), fontsize=SCL, linesize=0.4, offset=0.3, family=FAM) +
  coord_cartesian(clip="off") + xlim(0, xm6*1.35) + tree_theme
ggsv(p6, "Fig6a_GAME4_9tip_tree", 6.90, 2.45)   # full-width top row of Fig 6

############################## Fig 5  SGT1 tandem array (gggenes) ##############################
sgt <- read.csv(file.path(ROOT,"results/source_data/Fig6_SGT1_array.csv"), stringsAsFactors=FALSE)
ORDER <- c("aethiopicum","anguivi","macrocarpon","torvum"); PAD <- 40000
spans <- tapply(seq_len(nrow(sgt)), sgt$species, function(i) max(sgt$end[i])-min(sgt$start[i]))
win <- max(spans) + 2*PAD                                  # common window width (script 13 `win`)
sgt2 <- do.call(rbind, lapply(ORDER, function(s){
  g <- sgt[sgt$species==s,]; centre <- (min(g$start)+max(g$end))/2; lo <- centre - win/2
  g$xmin <- g$start - lo; g$xmax <- g$end - lo; g$forward <- g$strand=="+"; g }))
sgt2$species <- factor(sgt2$species, levels=ORDER, labels=SP_LAB[ORDER])
sgt2$track <- "locus"                                      # single y-track -> one baseline per facet
p5 <- ggplot(sgt2, aes(xmin=xmin, xmax=xmax, y=track, forward=forward, fill=species)) +
  geom_gene_arrow(arrowhead_height=unit(3.5,"mm"), arrowhead_width=unit(2.5,"mm"),
                  arrow_body_height=unit(2.6,"mm"), colour="grey20", size=0.25) +
  facet_wrap(~species, ncol=1, scales="fixed") +           # fixed x width per facet (not free)
  scale_fill_manual(values=setNames(OKABE[ORDER], SP_LAB[ORDER]), guide="none") +
  scale_x_continuous(name="position within locus window (kb)", labels=function(x) round(x/1000)) +
  theme_genes() +
  theme(text=element_text(family=FAM), strip.text=element_text(face="italic", size=8, hjust=0),
        strip.background=element_blank(), axis.title.y=element_blank(),
        axis.text.y=element_blank(), axis.ticks.y=element_blank(),
        axis.title.x=element_text(size=7), axis.text.x=element_text(size=6),
        panel.spacing=unit(0.3,"lines"))
ggsv(p5, "Fig5_SGT1_tandem_array", 6.8, 3.6)

############################## Fig 6b  GAME4 neighbourhoods (gggenes) ##############################
nb <- read.csv(file.path(ROOT,"results/source_data/Fig6b_game4_neighbourhoods.csv"), stringsAsFactors=FALSE)
TCOL <- c(chr12="#0072B2", chr8="#D55E00", other="#999999", none="#d9d9d9")
nb2 <- do.call(rbind, lapply(c("chr10","chr8"), function(r){
  g <- nb[nb$row==r,]; fc <- g[g$is_focal==1,]; centre <- (fc$start+fc$end)/2
  g$xmin <- g$start - centre; g$xmax <- g$end - centre; g$forward <- g$strand=="+"; g }))
nb2$row <- factor(nb2$row, levels=c("chr10","chr8"), labels=c("chr10 copy","chr8 copy"))
nb2$tomato_chr <- factor(nb2$tomato_chr, levels=names(TCOL))
nb2$track <- "w"
# each row on its own x range (the two windows span 0.35 vs 1.5 Mb); arrows keep real
# lengths and intergenic gaps within a row; genes shorter than the arrowhead draw as a head.
p6b <- ggplot(nb2, aes(xmin=xmin, xmax=xmax, y=track, forward=forward, fill=tomato_chr)) +
  geom_gene_arrow(arrowhead_height=unit(3.2,"mm"), arrowhead_width=unit(1.3,"mm"),
                  arrow_body_height=unit(2.2,"mm"), size=0.2, colour="grey40") +
  geom_gene_arrow(data=subset(nb2, is_focal==1),
                  arrowhead_height=unit(3.2,"mm"), arrowhead_width=unit(1.3,"mm"),
                  arrow_body_height=unit(2.2,"mm"), size=0.7, colour="black", show.legend=FALSE) +
  facet_wrap(~row, ncol=1, scales="free_x", strip.position="left") +
  scale_fill_manual(values=TCOL, name="tomato chromosome of neighbor",
                    labels=c(chr12="tomato chr12", chr8="tomato chr8", other="other chromosome", none="no tomato tag"),
                    drop=FALSE, guide=guide_legend(nrow=1)) +
  scale_x_continuous(name="distance from GAME4 candidate (kb)", labels=function(x) round(x/1000)) +
  theme_genes() +
  theme(text=element_text(family=FAM, size=6), axis.title.y=element_blank(),
        axis.text.y=element_blank(), axis.ticks.y=element_blank(),
        strip.placement="outside", strip.background=element_blank(),
        strip.text.y.left=element_text(angle=0, size=7, hjust=1),
        legend.position="bottom", legend.text=element_text(size=6), legend.title=element_text(size=6),
        legend.key.size=unit(3,"mm"), legend.margin=margin(0,0,0,0),
        axis.title.x=element_text(size=6.5), axis.text.x=element_text(size=6),
        panel.spacing=unit(2,"mm"), plot.margin=margin(2,4,2,2))
ggsv(p6b, "Fig6b_GAME4_neighbourhoods", 7.0, 2.25)

message("done -> ", OUT)
