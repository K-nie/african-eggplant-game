#!/usr/bin/env Rscript
# Fig 1 a-d: chromosome maps of the GAME / sterol GT loci with RIdeogram (2026-12-08).
# Per genome: karyotype from docs/manuscript/tbtools_inputs/chromosome_map/<sp>.chrlen.txt (chromosomes to scale),
# gene density in 1 Mb windows (GFFex on <sp>.genes.gff3) in gray, loci from results/tables/Table_P1_locus_coordinates.tsv.
# Markers: GAME = blue circle (#0072B2), sterol glucosyltransferase = orange square (#E69F00), chromosome-8 GAME4 copy =
# vermilion triangle (#D55E00). Loci on the same chromosome within 1 Mb of each other share one marker (single-linkage
# on midpoints). Writes results/figures/fig1_rideogram/<sp>.svg and <sp>.markers.tsv (marker table incl. text label);
# text labels and assembly with panel e are done by scripts/fig1_assemble.py.
suppressMessages(library(RIdeogram))
ana <- { a <- commandArgs(trailingOnly=FALSE); normalizePath(file.path(dirname(sub("^--file=","",a[grep("^--file=",a)])), "..")) }
tin <- file.path(ana, "docs/manuscript/tbtools_inputs/chromosome_map")
loci <- read.delim(file.path(ana, "results/tables/Table_P1_locus_coordinates.tsv"), comment.char="#")
outdir <- file.path(ana, "results/figures/fig1_rideogram"); dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
COL <- c(GAME="0072B2", sterol="E69F00", chr8="D55E00")
num <- function(x) as.integer(sub("^chr", "", x))

for (sp in c("aethiopicum","anguivi","macrocarpon","torvum")) {
  cl <- read.delim(file.path(tin, paste0(sp, ".chrlen.txt")))
  cl <- cl[grepl("^chr([1-9]|1[0-2])$", cl$Chr), ]; cl <- cl[order(num(cl$Chr)), ]
  kary <- data.frame(Chr=sub("^chr", "", cl$Chr), Start=0, End=cl$Length)
  karyf <- file.path(outdir, paste0(sp, ".kary.txt")); write.table(kary, karyf, sep="\t", row.names=FALSE, quote=FALSE)
  # gene density: GFFex needs chromosome names matching the karyotype
  g <- read.delim(file.path(tin, paste0(sp, ".genes.gff3")), header=FALSE, comment.char="#")
  g$V1 <- sub("^chr", "", g$V1); g <- g[g$V1 %in% kary$Chr, ]
  gffn <- file.path(outdir, paste0(sp, ".genes.renamed.gff3")); write.table(g, gffn, sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)
  dens <- GFFex(input=gffn, karyotype=karyf, feature="gene", window=1000000)
  # loci -> clusters within 1 Mb
  s <- loci[loci$species == sp, ]; s <- s[order(num(s$chrom), s$midpoint), ]
  cid <- integer(nrow(s)); k <- 0
  for (i in seq_len(nrow(s))) {
    if (i == 1 || s$chrom[i] != s$chrom[i-1] || s$midpoint[i] - s$midpoint[i-1] > 1e6) k <- k + 1
    cid[i] <- k
  }
  s$cluster <- cid
  mk <- do.call(rbind, lapply(split(s, s$cluster), function(d) {
    kind <- if (any(d$kind == "chr8copy")) "chr8" else if (all(d$class == "sterol")) "sterol" else "GAME"
    fams <- unique(d$family)
    lab <- if (nrow(d) >= 3 && length(fams) >= 3) paste0("GAME", paste(sort(as.integer(sub("GAME", "", fams))), collapse=", "))
           else if (length(fams) == 1 && nrow(d) > 1) paste0(fams, " ×", nrow(d))
           else if (any(d$kind == "extradup")) paste0(fams[1], " (extra copy)") else ""
    data.frame(Chr=sub("^chr", "", d$chrom[1]), Start=min(d$start), End=max(d$end), kind=kind,
               Shape=c(GAME="circle", sterol="box", chr8="triangle")[kind], color=COL[kind], members=paste(d$family, collapse=","),
               n=nrow(d), label=lab, stringsAsFactors=FALSE)
  }))
  write.table(mk, file.path(outdir, paste0(sp, ".markers.tsv")), sep="\t", row.names=FALSE, quote=FALSE)
  label <- data.frame(Type=mk$kind, Shape=mk$Shape, Chr=mk$Chr, Start=mk$Start, End=mk$End, color=mk$color, stringsAsFactors=FALSE)
  ideogram(karyotype=kary, overlaid=dens, label=label, label_type="marker", colorset1=c("#f0f0f0", "#4d4d4d"),
           output=file.path(outdir, paste0(sp, ".svg")))
  cat("rendered", sp, nrow(mk), "markers\n")
}
cat("RIdeogram", as.character(packageVersion("RIdeogram")), "\n")
