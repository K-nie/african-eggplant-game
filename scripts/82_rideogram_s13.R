#!/usr/bin/env Rscript
# Paper 1 S13 Fig — chromosome map of the GAME/SGT loci via RIdeogram (reproduces TBtools gene-location style).
# One ideogram per genome (aeth/anguivi/macrocarpon/torvum): karyotype from <sp>.chrlen.txt, gene-density
# background (1 Mb windows from the gene-only GFF via GFFex), loci marked (GAME blue, sterol GT orange,
# chr8 GAME4 copy a distinct triangle). SVGs -> PNG @600 dpi; the four combined into one a-d figure by PIL.
suppressMessages(library(RIdeogram))
ana <- { a <- commandArgs(trailingOnly=FALSE); normalizePath(file.path(dirname(sub("^--file=","",a[grep("^--file=",a)])), "..")) }
tin <- file.path(ana, "docs/manuscript/tbtools_inputs/chromosome_map")
loci <- read.delim(file.path(ana, "results/tables/Table_P1_locus_coordinates.tsv"), comment.char="#")
outdir <- file.path(ana, "results/figures/rideogram"); dir.create(outdir, showWarnings=FALSE, recursive=TRUE)

sps <- c("aethiopicum","anguivi","macrocarpon","torvum")
colmap <- c(GAME="0072b2", sterol="e69f00")

for (sp in sps) {
  cl <- read.delim(file.path(tin, paste0(sp, ".chrlen.txt")))          # Chr, Length
  kary <- data.frame(Chr=cl$Chr, Start=0, End=cl$Length)
  karyf <- file.path(outdir, paste0(sp, ".kary.txt")); write.table(kary, karyf, sep="\t", row.names=FALSE, quote=FALSE)
  gff <- file.path(tin, paste0(sp, ".genes.gff3"))
  dens <- tryCatch(GFFex(input=gff, karyotype=karyf, feature="gene", window=1000000),
                   error=function(e){message("GFFex failed: ", e$message); NULL})
  sub <- loci[loci$species==sp, ]
  shp <- ifelse(sub$kind=="chr8copy", "triangle", "circle")
  cls <- ifelse(sub$class=="GAME", "GAME", "sterol")
  label <- data.frame(Type=sub$family, Shape=shp, Chr=sub$chrom,
                      Start=sub$start, End=sub$end, color=colmap[cls], stringsAsFactors=FALSE)
  svg <- file.path(outdir, paste0(sp, ".svg"))
  if (!is.null(dens)) {
    ideogram(karyotype=kary, overlaid=dens, label=label, label_type="marker", output=svg)
  } else {
    ideogram(karyotype=kary, label=label, label_type="marker", output=svg)
  }
  convertSVG(svg, device="png", dpi=600, file=file.path(outdir, paste0(sp, ".png")))
  cat("rendered", sp, "\n")
}
cat("RIdeogram version:", as.character(packageVersion("RIdeogram")), "\n")
