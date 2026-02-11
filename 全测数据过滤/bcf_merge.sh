#!/bin/bash
#SBATCH -p normal
#SBATCH -J lyh_bmerge
#SBATCH --time=2000:00:00
#SBATCH -n 1
#SBATCH -o bcf_merge.log
#SBATCH -e bcf_merge.err

# 保留所有出现过的位点（并集）
bcftools merge \
  --output-type z \
  --output merged_all_samples.vcf.gz \
  --threads 4 \
  yuwenyong.g.vcf.gz Nanjing_1381.indel.lowq.het.vcf

