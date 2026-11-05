#!/usr/bin/env Rscript
# Identify ortholog-clean subclades within a GAME family gene tree so codon
# selection tests run on single-copy ortholog sets, not a paralog mixture.
# A clade is "ortholog-clean" if it has >=3 tips and no species appears twice.
# We keep the MAXIMAL such clades (largest clean clade at each locus). For each,
# emit a pruned Newick, a RELAX-tagged Newick (aeth+mac domesticated tips -> {Test}), and
# a tip list; scripts/21_game_subtree_seqs.py then builds the codon inputs.
suppressMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
FAM  <- if (length(args) >= 1) args[1] else "GAME4"
ROOT <- { a <- commandArgs(trailingOnly=FALSE); normalizePath(file.path(dirname(sub("^--file=","",a[grep("^--file=",a)])), "..")) }
IN   <- file.path(ROOT, "results/game_selection", FAM, paste0(FAM, ".ingroup.nwk"))
OUT  <- file.path(ROOT, "results/game_selection", FAM, "subtrees")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
TEST_SPP <- c("aethiopicum", "macrocarpon")   # CORRECTED 2026-10-09: domesticated tips

t   <- read.tree(IN)
sp  <- sub("__.*", "", t$tip.label); names(sp) <- t$tip.label
ntip <- length(t$tip.label)
nodes <- (ntip + 1):(ntip + t$Nnode)
tipset <- lapply(nodes, function(nd) extract.clade(t, nd)$tip.label)
names(tipset) <- nodes

clean <- sapply(tipset, function(tips) length(tips) >= 3 && all(table(sp[tips]) <= 1))
cn <- nodes[clean]
tips_of <- tipset[as.character(cn)]
# maximal: not strictly contained in a larger clean clade
keep <- vapply(seq_along(cn), function(i) {
  ti <- tips_of[[i]]
  !any(vapply(seq_along(cn), function(j)
    j != i && all(ti %in% tips_of[[j]]) && length(tips_of[[j]]) > length(ti),
    logical(1)))
}, logical(1))
maximal <- cn[keep]

tag_test <- function(nwk, tips) {
  for (tp in tips[sp[tips] %in% TEST_SPP]) nwk <- sub(paste0(tp, ":"),
                                                      paste0(tp, "{Test}:"), nwk, fixed = TRUE)
  nwk
}

man <- data.frame(subtree = character(0), n_tips = integer(0),
                  n_test = integer(0), n_ref = integer(0), species = character(0),
                  stringsAsFactors = FALSE)
for (i in seq_along(maximal)) {
  nd   <- maximal[i]
  tips <- tipset[[as.character(nd)]]
  sid  <- sprintf("%s_sub%02d", FAM, i)
  sd   <- file.path(OUT, sid); dir.create(sd, showWarnings = FALSE)
  st   <- keep.tip(t, tips); st$node.label <- NULL
  writeLines(write.tree(st),            file.path(sd, paste0(sid, ".tree.nwk")))
  writeLines(tag_test(write.tree(st), tips), file.path(sd, paste0(sid, ".relax.nwk")))
  writeLines(tips,                      file.path(sd, paste0(sid, ".tips.txt")))
  man <- rbind(man, data.frame(subtree = sid, n_tips = length(tips),
    n_test = sum(sp[tips] %in% TEST_SPP), n_ref = sum(!sp[tips] %in% TEST_SPP),
    species = paste(sort(unique(sp[tips])), collapse = ","), stringsAsFactors = FALSE))
}
write.table(man, file.path(OUT, "subtree_manifest.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("[", FAM, "] ", nrow(man), " ortholog-clean subtrees\n", sep = "")
print(man, row.names = FALSE)
