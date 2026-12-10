# Mappability of the two GAME4-labelled copies (chr8 vs chr10)

**Question.** The chr8 copy (Solaet3_08g005700) has 0 MAPQ>=20 reads in the real leaf and
fruit libraries, while the chr10 copy (Solaet3_10g021600) has 713 in fruit. Could the chr8
copy's silence be a mappability artefact (reads lost or captured by the paralog)?

**Inputs.** `data/genomes/aethiopicum/Saethiopicum.fasta`; transcripts built from the GFF
(`Saethiopicum_genes.gff3`) exon records of each `.1` mRNA, spliced in genome order
(both genes are + strand). chr8: 8 exons, 1,467 bp — exons equal the CDS (no UTRs
annotated). chr10: 8 exons, 1,942 bp — includes the annotated 5' and 3' UTRs. Written to
`*_transcript.fa`.

**Simulation** (`scripts/mappability_game4_simulate.py`, seed 20261207). Paired-end,
matching the real libraries (SRR8640119/SRR8640171 are paired-end, 251 bp). Read lengths
100 and 150 bp (requested) plus 251 bp (the real length). 20x depth per transcript:
pairs = round(20·L / (2·read length)). Fragment length ~ Normal(350, 50), truncated to
[read length, transcript length]. Two error models: error-free, and uniform random
substitutions at 0.3% per base (no indels, flat qualities).

**Mapping** — identical to the real libraries (`scripts/59_game4_identity.py`, logged in
`results/game4_identity/minimap2.err`): `minimap2 -t 12 -ax sr Saethiopicum.fasta R1.fq R2.fq`.
minimap2 2.28-r1209 (same version as the real run), samtools 1.23.1.

**Scoring.** Primary alignments only (flags 0x100/0x800 excluded), each mate counted.
"True locus" / "other copy" = primary alignment start within the source / other gene span
±500 bp. MAPQ>=20 is the same filter as the real coverage (`samtools view -q 20`).

**Outputs.** `mappability_summary.tsv` (fractions per copy x read length x error model);
simulated FASTQs `rl*_R{1,2}.fq`; `minimap2.err`.

## Result (fractions of simulated reads)

| copy | read len | errors | reads | true locus MAPQ>=20 | other copy (any MAPQ) | elsewhere | unmapped |
|---|---|---|---|---|---|---|---|
| chr8  | 100 | none | 294 | 0.997 | 0 | 0 | 0 |
| chr10 | 100 | none | 388 | 1.000 | 0 | 0 | 0 |
| chr8  | 100 | 0.3% | 294 | 0.993 | 0 | 0 | 0 |
| chr10 | 100 | 0.3% | 388 | 0.995 | 0 | 0 | 0.003 |
| chr8  | 150 | none | 196 | 0.995 | 0 | 0 | 0 |
| chr10 | 150 | none | 258 | 1.000 | 0 | 0 | 0 |
| chr8  | 150 | 0.3% | 196 | 1.000 | 0 | 0 | 0 |
| chr10 | 150 | 0.3% | 258 | 1.000 | 0 | 0 | 0 |
| chr8  | 251 | none | 116 | 0.983 | 0 | 0 | 0 |
| chr10 | 251 | none | 154 | 0.994 | 0 | 0 | 0 |
| chr8  | 251 | 0.3% | 116 | 0.983 | 0 | 0 | 0 |
| chr10 | 251 | 0.3% | 154 | 0.987 | 0 | 0 | 0 |

Every read aligned at its own locus (true_locus_any = 1.0 except 1 unmapped chr10 read);
no read from either copy aligned to the other copy at any MAPQ. The few non-MAPQ>=20
reads are low-MAPQ alignments at the true locus.

## Caveats
- 20x gives 116–388 reads per condition, so fractions resolve to ~0.3–0.9%.
- `-ax sr` is not splice-aware (same as the real run): junction-spanning reads align
  partially (soft-clipped) at the true locus; they are counted by primary-alignment start.
- Uniform substitutions only; no indels, quality-dependent errors, adapters or RNA-seq
  coverage bias. Allelic variation between the sequenced accession and the reference
  assembly is not modelled.
