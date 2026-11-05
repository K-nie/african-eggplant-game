#!/bin/bash
PROJECT_DIR="${PROJECT_DIR:-$HOME/african-eggplant-game}"
# Preflight for the NLR load-metric chain: one ssh round-trip that checks, on the
# the HTCondor cluster side, that every input and tool the chain needs is actually there BEFORE
# you submit anything. Prints a per-item checklist and a final GO / NO-GO, so you
# don't queue nlr_scan_y11 / pull_variants only to have them die on a missing
# annotation or an un-produced VCF. Read-only: submits nothing, moves nothing.
set -uo pipefail
HOST="${CLUSTER_HOST:-cluster}"
REMOTE="$PROJECT_DIR"

echo "== preflight against ${HOST}:${REMOTE}"
ssh "$HOST" REMOTE="$REMOTE" 'bash -s' <<'RSH'
set -u
B="$REMOTE"
G="$B/data/genomes"
HMM="$B/nlr/hmm"
VCF="$B/data/vcf/reseq.snps.filtered.vcf.gz"
HMMSEARCH=$HOME/.conda/envs/myconote/bin/hmmsearch
GFFREAD="${GFFREAD:-$HOME/.conda/envs/myconote/bin/gffread}"

pass=0; warn=0; fail=0
ok(){   printf "  [ OK   ] %s\n" "$1"; }
miss(){ printf "  [ MISS ] %s\n" "$1"; }
note(){ printf "  [ NOTE ] %s\n" "$1"; }

echo "-- Y11 reference + annotation"
if [ -f "$G/Y11.fna" ]; then ok "Y11.fna"; pass=$((pass+1)); else miss "Y11.fna (required)"; fail=$((fail+1)); fi

prot=""
for c in Y11.faa Y11.pep.fa Y11_proteins.fasta Y11.protein.fa Y11_pep.fasta; do
    [ -f "$G/$c" ] && prot="$G/$c" && break
done
gff=""
for c in Y11.gff3 Y11.gff Y11_genes.gff3; do
    [ -f "$G/$c" ] && gff="$G/$c" && break
done
if [ -n "$prot" ]; then
    ok "Y11 proteome present ($prot) -> gffread not needed"; pass=$((pass+1))
elif [ -n "$gff" ]; then
    note "no shipped proteome, but $gff present -> will derive with gffread"
    if command -v "$GFFREAD" >/dev/null 2>&1; then ok "gffread ($GFFREAD)"; pass=$((pass+1))
    else miss "gffread not found at $GFFREAD (set \$GFFREAD)"; fail=$((fail+1)); fi
else
    miss "no Y11 proteome AND no Y11 GFF -> cannot get gene models (required)"; fail=$((fail+1))
fi
if [ -n "$gff" ]; then ok "Y11 gene annotation ($gff) -> gene models for pi(N)/pi(S)"; pass=$((pass+1))
else miss "Y11 GFF3 (required: script 33 assigns SNPs to genes via it)"; fail=$((fail+1)); fi

echo "-- NLR scan tooling (nlr_scan_y11.sh)"
if command -v "$HMMSEARCH" >/dev/null 2>&1; then ok "hmmsearch"; pass=$((pass+1)); else miss "hmmsearch ($HMMSEARCH)"; fail=$((fail+1)); fi
missing_hmm=0
for acc in PF00931 PF01582 PF05659 PF00560 PF12799 PF13855; do
    [ -f "$HMM/$acc.hmm" ] || { missing_hmm=$((missing_hmm+1)); printf "        missing HMM: %s\n" "$HMM/$acc.hmm"; }
done
if [ "$missing_hmm" -eq 0 ]; then ok "all 6 domain HMMs (NB-ARC/TIR/RPW8/LRRx3)"; pass=$((pass+1))
else miss "$missing_hmm of 6 domain HMMs absent under $HMM"; fail=$((fail+1)); fi

echo "-- resequencing panel VCF (variants.dag output)"
if [ -f "$VCF" ]; then
    n=$( (zcat "$VCF" 2>/dev/null | grep -m1 -v '^##' | head -1 | tr '\t' '\n' | grep -cvE '^(#CHROM|POS|ID|REF|ALT|QUAL|FILTER|INFO|FORMAT)$') || echo "?")
    ok "VCF present ($VCF)"; pass=$((pass+1))
    note "sample columns in VCF: ${n}"
    [ -f "$VCF.csi" ] && ok "VCF index (.csi)" || note "no .csi index yet (bcftools index it)"
else
    miss "VCF not produced yet: $VCF"; fail=$((fail+1))
    echo "        queue snapshot:"; condor_q -nobatch 2>/dev/null | tail -8 | sed 's/^/        /'
fi

echo
echo "== summary: ${pass} ok, ${fail} blocking"
if [ "$fail" -eq 0 ]; then
    echo "== GO: submit nlr_scan_y11.sub, then bash cluster/pull_variants.sh"
else
    echo "== NO-GO: resolve the [MISS] items above before submitting."
fi
RSH
rc=$?
[ "$rc" -ne 0 ] && echo "(ssh exited $rc -- check the $HOST connection / kerberos ticket)"
exit "$rc"
