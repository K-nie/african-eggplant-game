#!/usr/bin/env bash
# (26) GAME2-chr7 versions of the no-GAME18 fits (scripts 25 + this file). GAME-only supermatrix fits without GAME18, HyPhy 2.5.101, settings of _pathway_GAMEonly/game_pathway_GAMEonly.sh and
# game_perbranch_dnds.sh: RELAX --test Test on species.relax.nwk; BUSTED --srv Yes on species.nwk (plus the doc-41
# multi-start: --starting-points 10, seeds 11 23 37 49 101, best alternative LnL kept); FitMG94.bf --type local --lrt Yes
# --frequencies CF3x4. Control: the same fits on the GAME7-corrected 7-family matrix WITH GAME18.
set -uo pipefail
HY=${HY:-$HOME/miniconda3/envs/eggplant-phase1/bin/hyphy}
O=results/game17_18_removal/supermatrix; cd $O
E="ENV=TOLERATE_NUMERICAL_ERRORS=1"
for tag in GAMEonly_noGAME18_GAME2chr7; do
  $HY relax --alignment ${tag}_supermatrix.fasta --tree species.relax.nwk --test Test --output $tag.RELAX.json $E > $tag.RELAX.log 2>&1 &
  $HY busted --alignment ${tag}_supermatrix.fasta --tree species.nwk --srv Yes --output $tag.BUSTED.json $E > $tag.BUSTED.log 2>&1 &
  wait
  for s in 11 23 37 49 101; do
    $HY busted --alignment ${tag}_supermatrix.fasta --tree species.nwk --srv Yes --starting-points 10 --seed $s \
       --output $tag.BUSTED.seed$s.json $E > $tag.BUSTED.seed$s.log 2>&1 &
  done; wait
done
for tag in GAMEonly_noGAME18_GAME2chr7 GAMEnoGAME4_noGAME18_GAME2chr7; do
  $HY FitMG94.bf --alignment ${tag}_supermatrix.fasta --tree species.nwk --type local --lrt Yes --frequencies CF3x4 \
     --output $tag.FitMG94.local.json $E > $tag.FitMG94.log 2>&1 &
done; wait
echo done
