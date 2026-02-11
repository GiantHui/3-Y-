bcftools stats Nanjing_1439.indel.lowq.het.mis0.05.mM2.vcf > Nanjing_1439.stats.txt

# 统计缺失位点数目(按位点统计)
vcftools --vcf Nanjing_1439.indel.lowq.het.mis0.05.mM2.vcf --missing-site --out 1439_site
# 统计缺失位点数目(按个体统计)
vcftools  --vcf Nanjing_1439.indel.lowq.het.mis0.05.mM2.vcf --missing-indv --out 1439_ind

# 提取vcf文件中的样本列表
bcftools query -l haplo.mult.hc.gall.all.binary.noindel.nolowq.het_AD.missing.vcf.gz > sample_names.txt