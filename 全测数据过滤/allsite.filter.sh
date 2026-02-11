
#按照指定区域，将你的目标文件分成若干个区域，不然速度会很慢，
rdir=/home/reference
ref=human_g1k_v37.fasta
for i in list; do
    gatk --java-options "-Xmx20G -XX:+UseParallelGC" GenotypeGVCFs -include-non-variant-sites -R /home/reference/human_g1k_v37.fasta -L ${i}.bed -V haplo.mult.hc.g.${i}.vcf.gz -O haplo.mult.hc.gall.${i}.vcf.gz > ${i}.log

#去除indel和mnp
for i in `cat list`;do nohup  bcftools view --threads 5 -V mnps haplo.mult.hc.gall.$i.vcf  |bcftools view --threads 5 -V indels -o haplo.mult.hc.gall.$i.snps.noindels.vcf &done

#去除模糊位点，带* 会影响异质性的过滤
for i in $(cat list); do nohup awk -F'\t' '$5 !~ /\*/ { print }' haplo.mult.hc.gall.$i.snps.noindels.vcf > haplo.mult.hc.gall.$i.snps.noindels.awk.vcf & done


#去除异质性0.15的位点
for i in `cat list`; do nohup perl /home/zhiyongwang/perl/het.pl haplo.mult.hc.gall.$i.snps.noindels.awk.vcf haplo.mult.hc.gall.$i.snps.noindels.awk.het0.15.vcf $i.output_changed_lines $i.multi_changed_lines $i.multi_out 0.15 >$i.log & done

#去除GQ小于30的位点
for i in $(cat list); do nohup awk -F'\t' '$7 !~ /LowQual/ { print }' haplo.mult.hc.gall.$i.snps.noindels.awk.het0.15.vcf > haplo.mult.hc.gall.$i.snps.noindels.awk.het0.15.GQ30.vcf & done

#将少于2个read支持的位点转换为缺失,这个脚本我是按照上面的het.pl修改过来的，可以看$i.output_changed_line中的内容，就是转换的位点
for i in `cat list`; do nohup perl /home/zhiyongwang/perl/AD2_filter.pl haplo.mult.hc.gall.$i.snps.noindels.awk.het0.15.GQ30.vcf haplo.mult.hc.gall.$i.snps.noindels.awk.het0.15.GQ30.AD2.vcf $i.output_changed_lines $i.multi_changed_lines $i.multi_out 0.15 >$i.log & done

#按照0.05进行过滤，这一步讲就是整体的把变异的和为变异的位点进行过滤
for i in `cat list`; do bcftools view  -i "F_MISSING < 0.05" haplo.mult.hc.gall$i.snps.noindels.awk.het0.15.GQ30.AD2.vcf.gz -Oz -o haplo.mult.hc.gall.$i.snps.noindels.awk.het0.15.GQ30.AD2.missing0.05.vcf.gz --threads 20


#将分开的区域进行合并
bcftools concat -a -d all 1.vcf 2.vcf 3.vcf -Oz -o haplo.mult.hc.gall.all.snps.noindels.awk.het0.15.GQ30.AD2.missing0.05.vcf.gz

#统计变异和未变异位点数量,这里的就可以清楚哪些位点变异，哪些位点没有变异，从而统计的百分比
bcftools +counts haplo.mult.hc.gall.all.snps.noindels.awk.het0.15.GQ30.AD2.missing0.05.vcf.gz

#选择只变异的位点进行下游的分析
bcftools view -m2 -M2 -v snps haplo.mult.hc.gall.all.snps.noindels.awk.het0.15.GQ30.AD2.missing0.05.vcf.gz |bcftools view -i 'INFO/AC > 0' -Oz -o haplo.mult.hc.gall.all.snps.noindels.awk.het0.15.GQ30.AD2.missing0.05.Mm2.AC0.vcf.gz --threads 20
