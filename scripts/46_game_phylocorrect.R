#!/usr/bin/env Rscript
# Phylogenetic correction for GAME/SGT copy-number departures (Paper 1).
#
# Why: the raw copy-number table treats each of the four genomes as an
# independent observation. It is not: aethiopicum and its wild progenitor
# anguivi are sister taxa, so a copy-number state they share may be one
# ancestral event counted twice (pseudoreplication). We map copy number onto
# the species tree by maximum parsimony (ordered Sankoff, cost = |i - j| so one
# gained/lost copy = one event) and report per-branch events. This polarises
# each departure to the branch where it arose and shows which "domesticated"
# signals are in fact shared ancestral states predating domestication.
#
# Inputs:
#   results/source_data/Fig3_species_tree.nwk   4-taxon species tree (torvum outgroup)
#   results/cluster_pull/game/out/game_inventory.tsv   copy-number trait table
# Outputs (results/game_phylocorrect/):
#   ancestral_states.tsv   tip + internal-node MPR copy-number states per gene
#   branch_events.tsv      per-branch copy-number changes (gains/losses)
# GAME4 is forced to the true 1:1:1:0 ortholog count (chr10 Solaet3_10g021600 present in
# aethiopicum/anguivi/macrocarpon, ABSENT in S. torvum, which carries only the chr8-lineage
# transposed paralog; README 26). The raw OG count (5:4:5:1) is inflated by dispersed P450
# paralogs. Like GAME18 (0:1:1:1), torvum=0 leaves the root state unresolved under parsimony,
# so the single event is an ambiguous gain (eggplant-clade ancestor) or loss (torvum branch).

suppressMessages(library(ape))

ROOT <- { a <- commandArgs(trailingOnly=FALSE); normalizePath(file.path(dirname(sub("^--file=","",a[grep("^--file=",a)])), "..")) }
OUT  <- file.path(ROOT, "results", "game_phylocorrect")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

tree <- read.tree(file.path(ROOT, "results", "source_data", "Fig3_species_tree.nwk"))
inv  <- read.delim(file.path(ROOT, "results", "cluster_pull", "game", "out", "game_inventory.tsv"),
                   stringsAsFactors = FALSE, check.names = FALSE)

TIPS <- c("aethiopicum", "anguivi", "macrocarpon", "torvum")

# GAME4 OG count is inflated by dispersed P450 paralogs; the true steroidal ortholog is the
# chr10 copy, single-copy in aethiopicum/anguivi/macrocarpon and ABSENT in S. torvum (whose
# only orthogroup member is the chr8-lineage transposed paralog). Use the corrected 1:1:1:0
# count so the reconstruction reflects biology, not annotation artefact.
inv[inv$gene == "GAME4", c("aethiopicum", "anguivi", "macrocarpon")] <- 1L
inv[inv$gene == "GAME4", "torvum"] <- 0L
# 2026-12-23: GAME17 and GAME18 removed (no ortholog; results/game17_18_orthology). Ortholog counts for GAME6 and GAME2:
# the second orthogroup members (S. macrocarpon Solmac3_04g017210, S. torvum Soltor1_10g021360) are not at the syntenic
# position and are not the pathway ortholog (results/pathway_ortholog_audit).
inv <- inv[!inv$gene %in% c("GAME17", "GAME18"), ]
inv[inv$gene == "GAME6", "macrocarpon"] <- 1L
inv[inv$gene == "GAME2", "torvum"] <- 1L

# ---- ordered Sankoff parsimony on the fixed rooted 4-taxon tree ----
# Tree is rooted with torvum as outgroup, which polarises gain vs loss.
# Nodes: (n_tips+1) = root N0; children resolved from tree$edge.
ntip <- length(tree$tip.label)
root <- ntip + 1L

# child lists per internal node
children <- lapply(seq_len(max(tree$edge)), function(nd)
  tree$edge[tree$edge[, 1] == nd, 2])

sankoff_gene <- function(counts) {
  states <- 0:max(counts, 1)
  ns <- length(states)
  cost <- outer(states, states, function(i, j) abs(i - j))  # |i-j| ordered

  # downpass: cost vector per node
  cv <- matrix(NA_real_, nrow = max(tree$edge), ncol = ns)
  postord <- rev(unique(c(tree$edge[, 2], root)))  # tips-first ordering
  # build a proper post-order via ape's reorder
  ord <- reorder(tree, "postorder")$edge
  # initialise tips
  for (t in seq_len(ntip)) {
    v <- rep(Inf, ns); v[which(states == counts[tree$tip.label[t]])] <- 0
    cv[t, ] <- v
  }
  # internal nodes in post-order (children before parents)
  internal <- unique(ord[, 1])
  for (nd in internal) {
    ch <- children[[nd]]
    tot <- rep(0, ns)
    for (c in ch) tot <- tot + apply(cost, 1, function(cr) min(cr + cv[c, ]))
    cv[nd, ] <- tot
  }
  # uppass: assign MPR states root-down (pick min; record ties as interval)
  anc <- integer(max(tree$edge))
  ancmin <- integer(max(tree$edge)); ancmax <- integer(max(tree$edge))
  # root
  best <- which(cv[root, ] == min(cv[root, ]))
  anc[root] <- states[best[1]]; ancmin[root] <- min(states[best]); ancmax[root] <- max(states[best])
  preord <- rev(internal)
  for (nd in preord) {
    for (c in children[[nd]]) {
      if (c <= ntip) {
        anc[c] <- counts[tree$tip.label[c]]
        ancmin[c] <- anc[c]; ancmax[c] <- anc[c]
      } else {
        # choose child state minimising cost(parent->child) + downpass
        pc <- cost[which(states == anc[nd]), ] + cv[c, ]
        b <- which(pc == min(pc))
        anc[c] <- states[b[1]]; ancmin[c] <- min(states[b]); ancmax[c] <- max(states[b])
      }
    }
  }
  list(anc = anc, min = ancmin, max = ancmax, treecost = min(cv[root, ]))
}

node_name <- function(nd) {
  if (nd <= ntip) return(tree$tip.label[nd])
  lbl <- tree$node.label[nd - ntip]
  if (is.null(lbl) || lbl == "") paste0("node", nd) else lbl
}

anc_rows <- list(); ev_rows <- list()
for (i in seq_len(nrow(inv))) {
  g <- inv$gene[i]
  counts <- setNames(as.integer(inv[i, TIPS]), TIPS)
  r <- sankoff_gene(counts)

  # ancestral-states row
  arow <- data.frame(gene = g, class = inv$class[i], enzyme = inv$enzyme[i],
                     stringsAsFactors = FALSE)
  for (nd in seq_len(max(tree$edge))) {
    nm <- node_name(nd)
    st <- if (r$min[nd] == r$max[nd]) as.character(r$anc[nd])
          else paste0(r$min[nd], "-", r$max[nd])
    arow[[nm]] <- st
  }
  anc_rows[[i]] <- arow

  # per-branch events (parent -> child), only where a change occurs
  for (e in seq_len(nrow(tree$edge))) {
    p <- tree$edge[e, 1]; c <- tree$edge[e, 2]
    d <- r$anc[c] - r$anc[p]
    if (d != 0) {
      ev_rows[[length(ev_rows) + 1]] <- data.frame(
        gene = g, class = inv$class[i],
        branch = paste0(node_name(p), "->", node_name(c)),
        parent_state = r$anc[p], child_state = r$anc[c],
        delta = d, event = if (d > 0) "gain" else "loss",
        ambiguous = (r$min[c] != r$max[c]) | (r$min[p] != r$max[p]),
        stringsAsFactors = FALSE)
    }
  }
}

anc_df <- do.call(rbind, anc_rows)
ev_df  <- if (length(ev_rows)) do.call(rbind, ev_rows) else
  data.frame(gene = character(), class = character(), branch = character(),
             parent_state = integer(), child_state = integer(),
             delta = integer(), event = character(), ambiguous = logical())

write.table(anc_df, file.path(OUT, "ancestral_states.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(ev_df, file.path(OUT, "branch_events.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("wrote", file.path(OUT, "ancestral_states.tsv"), "\n")
cat("wrote", file.path(OUT, "branch_events.tsv"), "\n\n")
cat("Per-branch copy-number events (parsimony):\n")
print(ev_df, row.names = FALSE)
