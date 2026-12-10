# SNP counts of the 54-accession resequencing call set (2026-12-08)

Commands as recorded in the VCF headers (`##bcftools_*Command`); counts by `bcftools view -H | wc -l` on GLBRC
HTCondor (cluster 155118; `cluster/snp_counts_20261208/`, bcftools 1.23.1), or from the index (`bcftools index -n`).

| step | SNPs | command |
|---|---|---|
| biallelic SNPs, before filters | 19,457,858 | `bcftools view -m2 -M2 -v snps reseq.raw.vcf.gz` (raw VCF md5 `4502749b637925dc98f820405e019f6a`) |
| after QUAL ≥ 30 and F_MISSING ≤ 0.2 | 15,463,578 | `… \| bcftools filter -e 'QUAL<30 \|\| F_MISSING>0.2' -Oz -o reseq.snps.filtered.vcf.gz` (bcftools 1.23.1, 2026-09-10, `cluster/merge_filter.sh`; `bcftools stats`: 54 samples, no multiallelic sites; md5 `8bcd6e8b63bf7b0aeecce3a12dd38c78`) |
| after MAF ≥ 0.05 and F_MISSING ≤ 0.2, before thinning | 10,061,328 | `bcftools view -e 'F_MISSING>0.2' -q 0.05:minor reseq.snps.filtered.vcf.gz` (recorded run: bcftools 1.24, 2026-09-21; recounted with 1.23.1) |
| after thinning to one SNP per 10 kb | 102,959 | `… \| bcftools +prune -w 10000bp -n 1 -Oz -o reseq.thinned_maf05_10kb.vcf.gz` |

The filter step removed 3,994,280 of 19,457,858 biallelic SNPs (20.5%); MAF ≥ 0.05 kept 10,061,328 of
15,463,578 (65.1%); thinning kept 102,959.
