"""S24 Dataset write, ORIGINAL code (session 2026-11-15 22:08:41 UTC, recovered verbatim from the run transcript;
committed in b6b45ae without its script): header block + the Table_A5b body. Run with cwd = analysis root."""
src="results/phase1b_pangenome/Table_A5b_label_choice.tsv"
dst="docs/manuscript/PLOS_supporting_datasets/S24_Dataset.tsv"
data=[l for l in open(src) if not l.startswith("#")]  # header row + data, has syn_block_class
hdr=("# S24 Dataset. Label-choice test: for each sollyc4.0_ID on >=2 S. aethiopicum genes with exactly one syntenic (CONCORDANT) copy, DIAMOND best-hit copy vs the syntenic copy.\n"
"# Columns:\n"
"#   label — sollyc4.0_ID\n"
"#   copies — aeth genes sharing the label\n"
"#   syntenic_copy — the CONCORDANT (MCScanX-syntenic) copy\n"
"#   best_hit_copy — the highest-DIAMOND-bitscore copy to the labelled tomato protein\n"
"#   bit_syntenic / bit_best — DIAMOND bitscores\n"
"#   best!=syntenic — mismatch (best hit is not the syntenic copy)\n"
"#   best_maxTPM / syn_maxTPM — max TPM of each copy\n"
"#   best_fulllen / syn_fulllen — length>=0.8x tomato AND a Pfam domain\n"
"#   syn_block_class — ORTHOLOGOUS / PARALOGOUS / NA: the MCScanX ae<->tomato block carrying the syntenic copy, classed by its median Ks against the A5d orthologous/paralogous cutoff (Ks=0.367); NA = syntenic copy not placed in an ae<->tomato block.\n")
with open(dst,"w") as o:
    o.write(hdr); o.writelines(data)
# verify
import csv,collections
rows=[l for l in open(dst) if not l.startswith("#")]
r=list(csv.reader(rows,delimiter="\t")); h=r[0]
i=h.index("syn_block_class")
print("S24 cols:",h)
print("syn_block_class:",dict(collections.Counter(row[i] for row in r[1:] if len(row)>i)),"| data rows",len(r)-1)
