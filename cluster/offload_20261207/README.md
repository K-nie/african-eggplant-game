# GLBRC HTCondor offload, 2026-12-07

Submit node `<submit-node>`, working directory `~/projects/eggplant/offload_20261207`.
Environments: `~/.conda/envs/eggplant_offload` (DIAMOND 2.1.24, MCScanX 1.0.0, HyPhy 2.5.101, bcftools 1.24,
Python 3.10.22, numpy 1.26.4, scipy 1.15.2, Biopython 1.88) and `~/.conda/envs/hmmer34` (HMMER 3.4).
Every job requires `has_avx2 == true`: the conda HyPhy build stops with "Illegal instruction" on the x86-64-v2 nodes
(scarcity-7 to -10). Inputs ship with `transfer_input_files`; jobs return result tables and logs only.
Each job log records host, CPU model, AVX2 and tool versions.

| submit file | what | HTCondor cluster | result |
|---|---|---|---|
| `h3_fst.sub` + `h3_fst.sh` | A5 H3 gene FST (pg_a5_h3_fst.py) on the cluster copy of the resequencing VCF (md5-identical to the local copy) | 155027 | identical to the published run (SNPs, genes, threshold, every gene's FST) |
| `power.sub` + `power.sh`, `make_power_jobs.py`, `power_jobs.txt` | job 4a codon-test power, SimulateMG94 → BUSTED + RELAX, one job per family × cell × 5 replicates | 155029 (pilot, 2 jobs), 155031 (182 jobs) | 920 replicates; `results/power_analysis/` |
| `pfam_scan.sub` + `pfam_scan.sh`, `hmm_chunks.txt` | Pfam-A hmmsearch --cut_ga, 16 protein chunks + GAME4 hmmscan | 155034 | `results/phase1b_pangenome/README_label_audit_fix.md` |
| `synteny_c.sub` + `synteny_c.sh`, `genomes_c.txt` | uniform-recipe synteny (DIAMOND 2.1.24 all-vs-all + MCScanX), all four genomes, raw hits returned: platform check of chain C | 155096 | `results/phase1b_pangenome/README_label_audit_fix.md` (Platform check) |
| `audit_rebuild.sub` + `audit_rebuild.sh` | first synteny rebuild, **superseded**: longest isoforms and chr1–12 tomato proteins, not the recipe of the committed aeth file | 155028 | not used for any result |

Requests were lowered with `condor_qedit` where only 2-CPU gaps were free (audit_rebuild, pfam_scan); the submit
files record the values that ran. Removed before running: 155021 (DAG), 155022, 155023, 155024.
