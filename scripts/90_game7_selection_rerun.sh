#!/bin/bash
# GAME7 selection re-run with the correct 3-taxon design (misanchoring correction).
# S. torvum lacks a GAME7 ortholog (tandem CYP72 array of fragments), so — like GAME4/GAME18 —
# GAME7 is tested on the three eggplant-clade taxa only; substitutions polarised with tomato GAME7.
# Validated codon alignment (CDS x3, no internal stops, translation==protein, pal2nal clean).
# Tools: HyPhy 2.5.101, pal2nal, MAFFT (eggplant-phase1 env). Repo-relative paths.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
HY="${HYPHY:-hyphy}"            # HyPhy 2.5.101
OUT="$ROOT/results/game_selection/_pathway/GAME7_rerun_tomato3taxon"
# ingroup GAME7 CDS: Solaet3_07g036450, Solang8_07g033970, Solmac3_07g026310 (translate->MAFFT->pal2nal)
# tree: (aethiopicum{Test},anguivi,macrocarpon{Test});  test=aeth+mac, reference=anguivi
ALN="$OUT/ingroup.codon.fasta"; TREE="$OUT/game7_main.nwk"
"$HY" relax  --alignment "$ALN" --tree "$TREE" --test Test --output "$OUT/relax.json"  ENV=TOLERATE_NUMERICAL_ERRORS=1
"$HY" busted --alignment "$ALN" --tree "$TREE"              --output "$OUT/busted.json" ENV=TOLERATE_NUMERICAL_ERRORS=1
"$HY" absrel --alignment "$ALN" --tree "$TREE"              --output "$OUT/absrel.json" ENV=TOLERATE_NUMERICAL_ERRORS=1
# Results: RELAX K=1.00 p=1.00 ; BUSTED p=0.2970 ; aBSREL 0/3.  (old paralog-polarised: RELAX p=0.70 k=1.32, BUSTED p=0.1027)
