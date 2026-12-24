#!/usr/bin/env bash
# GAME6 subtree with the S. macrocarpon chromosome-7 ortholog (Solmac3_07g016120) in place of the chromosome-4
# paralog (Solmac3_04g017210, kept in GAME6_sub01). Same construction as scripts 20/21 + cluster/game_selection_subtrees.sh:
# tips subset from the family protein alignment, all-gap columns dropped, pal2nal codon alignment, tree = the family
# gene tree (GAME6.ingroup.nwk) pruned to the four tips, RELAX test = aethiopicum + macrocarpon.
# HyPhy 2.5.101 (eggplant-phase1): BUSTED --srv Yes, multi-start as doc 41 (--starting-points 10, seeds 11 23 37 49 101,
# keep the highest alternative log-likelihood); RELAX --test Test; aBSREL defaults; ENV=TOLERATE_NUMERICAL_ERRORS=1.
set -euo pipefail
BIN=${BIN:-$HOME/miniconda3/envs/eggplant-phase1/bin}
FAM=results/game_selection/GAME6
SID=GAME6_sub02_chr7ortholog
D=$FAM/subtrees/$SID; mkdir -p $D
TIPS="aethiopicum__Solaet3_07g025820.1 anguivi__Solang8_07g023940.1 macrocarpon__Solmac3_07g016120.1 torvum__Soltor1_07g014630.1"
printf "%s\n" $TIPS > $D/$SID.tips.txt
python3 - "$FAM" "$D" "$SID" <<'PY'
import sys, re
fam, d, sid = sys.argv[1:4]
tips = [l.strip() for l in open(f"{d}/{sid}.tips.txt")]
def rd(p):
    s = {}; n = None
    for l in open(p):
        if l.startswith(">"): n = l[1:].split()[0]; s[n] = []
        else: s[n].append(l.strip())
    return {k: "".join(v) for k, v in s.items()}
aln = rd(f"{fam}/GAME6.pep.aln.faa")
sub = {t: aln[t] for t in tips}
keep = [i for i in range(len(next(iter(sub.values())))) if any(s[i] != "-" for s in sub.values())]
with open(f"{d}/{sid}.pep.aln.faa", "w") as fh:
    for t in tips: fh.write(f">{t}\n{''.join(sub[t][i] for i in keep)}\n")
cds = rd(f"{fam}/GAME6.cds.fna")
with open(f"{d}/{sid}.cds.fna", "w") as fh:
    for t in tips: fh.write(f">{t}\n{cds[t]}\n")
PY
# family gene tree pruned to the four tips (ape::drop.tip, node labels removed), then the RELAX labelling of sub01
RS=${RSCRIPT:-$HOME/miniconda3/envs/asrfig_r45_ggtree405/bin/Rscript}
$RS -e 'suppressMessages(library(ape)); t<-read.tree(commandArgs(TRUE)[1]); t<-drop.tip(t,"macrocarpon__Solmac3_04g017210.1"); t$node.label<-NULL; write.tree(t,commandArgs(TRUE)[2])' $FAM/GAME6.ingroup.nwk $D/$SID.tree.nwk
sed -E 's/(aethiopicum__[^:]+)/\1{Test}/; s/(macrocarpon__[^:]+)/\1{Test}/' $D/$SID.tree.nwk > $D/$SID.relax.nwk
cd $D
$BIN/pal2nal.pl $SID.pep.aln.faa $SID.cds.fna -output fasta > $SID.codon.fasta 2> $SID.pal2nal.err
HY=$BIN/hyphy
for s in 11 23 37 49 101; do
  $HY busted --alignment $SID.codon.fasta --tree $SID.tree.nwk --srv Yes --starting-points 10 --seed $s \
     --output $SID.BUSTED.seed$s.json ENV=TOLERATE_NUMERICAL_ERRORS=1 > $SID.BUSTED.seed$s.log 2>&1
done
$HY relax  --alignment $SID.codon.fasta --tree $SID.relax.nwk --test Test --output $SID.RELAX.json ENV=TOLERATE_NUMERICAL_ERRORS=1 > $SID.RELAX.log 2>&1
$HY absrel --alignment $SID.codon.fasta --tree $SID.tree.nwk --output $SID.aBSREL.json ENV=TOLERATE_NUMERICAL_ERRORS=1 > $SID.aBSREL.log 2>&1
