#!/bin/bash
#BATCH -p normal
#SBATCH -J lyh_format
#SBATCH --time 2000:00:00
#SBATCH -n 1
#SBATCH -o format.log
#SBATCH -e format.err
bcftools annotate -x FORMAT,INFO,QUAL -Oz -o 7049_sexbi.indel.lowq.het.dp2.mis0.05.mM2.format.vcf.gz 7049_sexbi.indel.lowq.het.dp2.mis0.05.mM2.vcf