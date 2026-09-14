#!/bin/bash
# Map one biosample's resequencing runs to Saethiopicum: fastp trim -> bwa mem (with @RG)
# -> sort -> merge runs -> markdup -> index. Output: data/bam/<sample>.bam(+.bai).
# Reads fastq from shared cephfs; all scratch work in the Condor job sandbox.
#
# Per-sample failure is NON-FATAL by design: a bad sample is recorded in
# config/failed_samples.txt and the job exits 0, so one sample cannot abort the whole
# panel DAG node (the call node's PRE script rebuilds bam_list from whatever BAMs exist).
# Tool stderr is written to logs/samples/<sample>/ on the shared FS -- NOT the sandbox --
# so a failure stays diagnosable after Condor wipes the scratch dir.
set -uo pipefail

SAMPLE="${1:?usage: map_sample.sh <sample_accession>}"
B=/home/glbrc.org/narhmadey/projects/eggplant
BWA=/home/glbrc.org/narhmadey/.conda/envs/comparegenome_env/bin/bwa
ST=/home/glbrc.org/narhmadey/.conda/envs/nordic_barley_phylo/bin/samtools
FASTP=/home/glbrc.org/narhmadey/.conda/envs/myconote/bin/fastp
REF=$B/data/genomes/Saethiopicum.fasta
THREADS="${OMP_NUM_THREADS:-8}"
MANI=$B/config/dna_samples.tsv

WORK="${_CONDOR_SCRATCH_DIR:-/tmp}/${SAMPLE}.work"; mkdir -p "$WORK"
OUT=$B/data/bam; mkdir -p "$OUT"
LOGDIR=$B/logs/samples/$SAMPLE; mkdir -p "$LOGDIR"

# record a non-fatal per-sample failure, clean partials, and exit 0
skip() {
    echo "SKIP_MAP $SAMPLE: $* ($(date))" | tee -a "$LOGDIR/skip.txt" >&2
    printf '%s\t%s\n' "$SAMPLE" "$*" >> "$B/config/failed_samples.txt"
    rm -f "$OUT/${SAMPLE}.bam" "$OUT/${SAMPLE}.bam.bai" 2>/dev/null
    rm -rf "$WORK" 2>/dev/null
    exit 0
}

row=$(awk -F'\t' -v s="$SAMPLE" '$1==s{print;exit}' "$MANI")
[ -n "$row" ] || skip "not in manifest $MANI"
alias=$(printf '%s' "$row" | cut -f2)
runs=$(printf '%s' "$row" | cut -f5)

bams=()
IFS=',' read -ra RUNS <<< "$runs"
for run in "${RUNS[@]}"; do
    d=$B/data/resequencing/$run
    R1=$d/${run}_1.fastq.gz; R2=$d/${run}_2.fastq.gz
    { [ -f "$R1" ] && [ -f "$R2" ]; } || skip "missing paired fastq for $run"
    t1=$WORK/${run}_1.tr.fastq.gz; t2=$WORK/${run}_2.tr.fastq.gz
    "$FASTP" -i "$R1" -I "$R2" -o "$t1" -O "$t2" \
        -j "$LOGDIR/${run}.fastp.json" -h "$LOGDIR/${run}.fastp.html" -w "$THREADS" \
        2> "$LOGDIR/${run}.fastp.log" \
        || skip "fastp failed on $run (see logs/samples/$SAMPLE/${run}.fastp.log)"
    rg="@RG\tID:${run}\tSM:${SAMPLE}\tLB:${SAMPLE}\tPL:ILLUMINA"
    if ! "$BWA" mem -t "$THREADS" -R "$rg" "$REF" "$t1" "$t2" 2> "$LOGDIR/${run}.bwa.log" \
        | "$ST" sort -@ 4 -m 2G -T "$WORK/srt.$run" -o "$WORK/${run}.sort.bam" - 2> "$LOGDIR/${run}.sort.log"; then
        skip "bwa/sort failed on $run (see logs/samples/$SAMPLE/${run}.bwa.log)"
    fi
    rm -f "$t1" "$t2"
    bams+=("$WORK/${run}.sort.bam")
done

if [ "${#bams[@]}" -gt 1 ]; then
    "$ST" merge -@ "$THREADS" -f "$WORK/merged.bam" "${bams[@]}" 2> "$LOGDIR/merge.log" \
        || skip "merge failed (see logs/samples/$SAMPLE/merge.log)"
    MB="$WORK/merged.bam"
else
    MB="${bams[0]}"
fi

# duplicate marking: collate -> fixmate -m -> coord sort -> markdup
if ! "$ST" collate -@ "$THREADS" -O "$MB" "$WORK/coll" 2> "$LOGDIR/markdup.log" \
    | "$ST" fixmate -m -@ "$THREADS" - - 2>> "$LOGDIR/markdup.log" \
    | "$ST" sort -@ 4 -m 2G -T "$WORK/mdsrt" - 2>> "$LOGDIR/markdup.log" \
    | "$ST" markdup -@ "$THREADS" - "$OUT/${SAMPLE}.bam" 2>> "$LOGDIR/markdup.log"; then
    skip "markdup pipeline failed (see logs/samples/$SAMPLE/markdup.log)"
fi
"$ST" index -@ "$THREADS" "$OUT/${SAMPLE}.bam" 2> "$LOGDIR/index.log" \
    || skip "index failed (see logs/samples/$SAMPLE/index.log)"
"$ST" flagstat "$OUT/${SAMPLE}.bam" > "$OUT/${SAMPLE}.flagstat.txt"

rm -rf "$WORK"
echo "DONE_MAP $SAMPLE ($alias) $(date)"
