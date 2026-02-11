### 第一步：合并所有Gvcf为大的vcf
##以下是wgs.1.sh代码

#!/bin/bash
#SBATCH -p normal
#SBATCH -J gvcf_merge
#SBATCH --time 2000:00:00
#SBATCH -n 1
#SBATCH -o gvcf_merge.log
#SBATCH -e gvcf_merge.err.log
i=$1
rdir=/public/home/heguanglin/08.fengyuhang/00.bam
ref=Y.fa
gvcf_dir=/public/home/heguanglin/01.wangzhiyong/10k-1kg-HGDP
output_dir=/public/home/heguanglin/01.wangzhiyong/10k-1kg-HGDP.merge
gatk --java-options "-Xmx120G -XX:+UseParallelGC" CombineGVCFs -R $rdir/$ref $(ls $gvcf_dir/*/*vcf.gz | awk '{print " --variant " $1}') -L $output_dir/$i.bed -O $output_dir/haplo.mult.hc.g.$i.vcf.gz


## 执行脚本wgs.1.sh
for a in `cat list4`;do sbatch wgs.1.sh $a; sleep 3s ;done
