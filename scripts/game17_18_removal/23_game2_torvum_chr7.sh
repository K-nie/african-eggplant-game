#!/usr/bin/env bash
# Per-family GAME2 codon tests with the syntenic S. torvum chromosome-7 copy Soltor1_07g014590 in place of the chr10
# gene Soltor1_10g021360 (results/pathway_ortholog_audit). Ingroup proteins translated from the CDS, MAFFT 7.526
# L-INS-i, pal2nal codon alignment, species tree ((aeth,ang),mac,tor). HyPhy 2.5.101, settings of
# cluster/game_pathway_perfamily.sh (RELAX --test Test; BUSTED --srv Yes) + the doc-41 BUSTED multi-start
# (--starting-points 10, seeds 11 23 37 49 101, best alternative LnL) + aBSREL defaults. The same three tests are
# also run on the committed chr10 alignment so old and new are on the same HyPhy settings.
set -euo pipefail
BIN=${BIN:-$HOME/miniconda3/envs/eggplant-phase1/bin}; HY=$BIN/hyphy
P=results/game_selection/_pathway/GAME2; O=results/game2_torvum_chr7
python3 - <<'PY'
import itertools
P="results/game_selection/_pathway/GAME2"; O="results/game2_torvum_chr7"
def rf(p):
    d={};n=None
    for l in open(p):
        l=l.strip()
        if l.startswith(">"): n=l[1:].split()[0]; d[n]=""
        elif n: d[n]+=l
    return d
old=rf(f"{P}/GAME2.cds.fna")
tor=rf("data/genomes/torvum/Storvum_cds.fasta")
k=[x for x in tor if x.startswith("mRNA:Soltor1_07g014590.")]
assert len(k)>=1, k
k=max(k,key=lambda x:len(tor[x])); new=dict(old); new["torvum"]=tor[k].upper()
CODE={"".join(c):"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[i] for i,c in enumerate(itertools.product("TCAG",repeat=3))}
tr=lambda s:"".join(CODE.get(s[i:i+3],"X") for i in range(0,len(s)-2,3))
with open(f"{O}/GAME2_chr7.cds.fna","w") as fh:
    for s in ("aethiopicum","anguivi","macrocarpon","torvum"): fh.write(f">{s}\n{new[s]}\n")
with open(f"{O}/GAME2_chr7.pep.faa","w") as fh:
    for s in ("aethiopicum","anguivi","macrocarpon","torvum"):
        p=tr(new[s]); assert "*" not in p.rstrip("*"), (s,"internal stop"); fh.write(f">{s}\n{p.rstrip('*')}\n")
print("torvum transcript", k, len(tor[k]), "nt;", "old chr10 torvum", len(old["torvum"]), "nt")
PY
$BIN/mafft --localpair --maxiterate 1000 --quiet $O/GAME2_chr7.pep.faa > $O/GAME2_chr7.pep.aln.faa
$BIN/pal2nal.pl $O/GAME2_chr7.pep.aln.faa $O/GAME2_chr7.cds.fna -output fasta > $O/GAME2_chr7.codon.fasta 2> $O/GAME2_chr7.pal2nal.err
cp $P/GAME2.tree.nwk $O/species.nwk; cp $P/GAME2.relax.nwk $O/species.relax.nwk; cp $P/GAME2.codon.fasta $O/GAME2_chr10.codon.fasta
E="ENV=TOLERATE_NUMERICAL_ERRORS=1"
for tag in GAME2_chr7 GAME2_chr10; do
  ( $HY relax --alignment $O/$tag.codon.fasta --tree $O/species.relax.nwk --test Test --output $O/$tag.RELAX.json $E > $O/$tag.RELAX.log 2>&1
    $HY busted --alignment $O/$tag.codon.fasta --tree $O/species.nwk --srv Yes --output $O/$tag.BUSTED.json $E > $O/$tag.BUSTED.log 2>&1
    for s in 11 23 37 49 101; do $HY busted --alignment $O/$tag.codon.fasta --tree $O/species.nwk --srv Yes --starting-points 10 --seed $s --output $O/$tag.BUSTED.seed$s.json $E > $O/$tag.BUSTED.seed$s.log 2>&1; done
    $HY absrel --alignment $O/$tag.codon.fasta --tree $O/species.nwk --output $O/$tag.aBSREL.json $E > $O/$tag.aBSREL.log 2>&1 ) &
done
wait; echo done
