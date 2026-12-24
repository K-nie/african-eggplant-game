#!/usr/bin/env bash
# Put the no-GAME18 supermatrix fits where scripts/26 and the record expect them; the committed (with-GAME18) files are
# kept beside them with the suffix .withGAME18 (gitignored directory; originals also copied to inputs_before/).
set -euo pipefail
G=results/game_selection/_pathway_GAMEonly; O=results/game17_18_removal/supermatrix; B=results/game17_18_removal/inputs_before/_pathway_GAMEonly
mkdir -p $B
for f in GAMEonly.RELAX.json GAMEonly.BUSTED.json GAMEonly.FitMG94.local.json GAMEnoGAME4.FitMG94.local.json GAMEonly_supermatrix.fasta GAMEnoGAME4_supermatrix.fasta; do
  [ -e $B/$f ] || cp $G/$f $B/$f
  [ -e $G/${f%.*}.withGAME18.${f##*.} ] || cp $G/$f $G/${f%.*}.withGAME18.${f##*.}
done
cp $O/GAMEonly_noGAME18.RELAX.json $G/GAMEonly.RELAX.json
cp $O/$(python3 -c "
import json,glob,os; fs=glob.glob('$O/GAMEonly_noGAME18.BUSTED.seed*.json')
print(os.path.basename(max(fs,key=lambda f: json.load(open(f))['fits']['Unconstrained model']['Log Likelihood'])))") $G/GAMEonly.BUSTED.json
cp $O/GAMEonly_noGAME18.FitMG94.local.json $G/GAMEonly.FitMG94.local.json
cp $O/GAMEnoGAME4_noGAME18.FitMG94.local.json $G/GAMEnoGAME4.FitMG94.local.json
cp $O/GAMEonly_noGAME18_supermatrix.fasta $G/GAMEonly_supermatrix.fasta
cp $O/GAMEnoGAME4_noGAME18_supermatrix.fasta $G/GAMEnoGAME4_supermatrix.fasta
echo installed
