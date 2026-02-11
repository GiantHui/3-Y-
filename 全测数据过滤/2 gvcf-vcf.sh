


------------------------------------超算--------------------------------------------------------------------------------
### 以过滤脚本为例，每一行的内容解释如下
# #!/bin/bash：指定使用Bash解释器执行脚本。
# #SBATCH：这些指令用于SLURM工作负载管理器，以便在集群上提交任务。
# -p normal：指定任务使用的分区（队列）为normal。
# -J filter：设置任务名称为filter。
# --time 2000:00:00：设置任务的最大运行时间为2000小时。
# -n 32：分配32个CPU核心给该任务。
# -o 10k-1kg-HGDP-925-SGDP.filter.log：将标准输出重定向到10k-1kg-HGDP-925-SGDP.filter.log文件。
# -e err_filter.log：将标准错误重定向到err_filter.log文件。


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




### 第二步：进行genotype，获得变异和非变异位点
##以下是wgs.2.sh代码

#!/bin/bash  
#SBATCH -p normal  
#SBATCH -J all  
#SBATCH --time 2000:00:00
#SBATCH -n 1
#SBATCH -o 10k-1kg-HGDP-925-SGDP.all.log
#SBATCH -e err_all.log
i=$1
rdir=/public/home/heguanglin/08.fengyuhang/00.bam
ref=Y.fa
gvcf_dir=/public/home/heguanglin/01.wangzhiyong/10k-1kg-HGDP
output_dir=/public/home/heguanglin/01.wangzhiyong/10k-1kg-HGDP.merge
gatk --java-options "-Xmx120G -XX:+UseParallelGC" GenotypeGVCFs -include-non-variant-sites -R $rdir/$ref -L $gvcf_dir/$i.bed -V $output_dir/haplo.mult.hc.g.$i.vcf.gz -O $output_dir/haplo.mult.hc.gall.${i}.vcf.gz > ${i}.all.log

## 执行脚本wgs.2.sh
for i in `cat list4`; do sbatch wgs.2.sh $i ;sleep 3s;done


### 第三步：进行过滤，包括：保留被择等位基因为1个或为未变异(形式为.)，去除indels和mnp，去除含*的低质量点，去除标记lowqual的位点
## 以下为wgs.3.sh脚本

#!/bin/bash
#SBATCH -p normal
#SBATCH -J filter
#SBATCH --time 2000:00:00
#SBATCH -n 1
#SBATCH -o 10k-1kg-HGDP-925-SGDP.filter.log
#SBATCH -e err_filter.log
i=$1
bcftools view --threads 200 -i 'N_ALT=1 || ALT="."' haplo.mult.hc.gall.$i.vcf.gz | bcftools view --threads 50 -V indels |awk -F '\t' '$5 !~ /\*/ { print }' |awk -F '\t' '$7 !~ /LowQual/ { print }' |bcftools view -Oz --threads 200 -o haplo.mult.hc.gall.$i.binary.noindel.nolowq.vcf.gz > ${i}.filter.log

## 执行脚本wgs.3.sh
for i in `cat list4`; do sbatch wgs.3.sh $i ;sleep 3s;done



### 第四步：第二部分过滤，由于perl处理的是vcf，所以需要先解压
for i in `cat list4`; do bgzip -c -d haplo.mult.hc.gall.$i.binary.noindel.nolowq.vcf.gz >haplo.mult.hc.gall.$i.binary.noindel.nolowq.vcf ;done
## 以下为wgs.4.sh脚本

#!/bin/bash
#SBATCH -p normal
#SBATCH -J het_perl
#SBATCH --time 2000:00:00
#SBATCH -n 1
#SBATCH -o 10k-1kg-HGDP-925-SGDP.het_perl.log
#SBATCH -e err_het_perl.log
i=$1
perl /public/home/heguanglin/01.wangzhiyong/10k-1kg-HGDP.merge/het.ver1.pl haplo.mult.hc.gall.$i.binary.noindel.nolowq.vcf haplo.mult.hc.gall.$i.binary.noindel.nolowq.het_AD.vcf $i.het_AD2.output_changed_lines $i.multi_changed_lines $i.multi_out 0.15 $i.non_variant_changed_lines> $i.hetperl.log

## 执行脚本wgs.4.sh
for i in `cat list4`; do sbatch wgs.4.sh $i ;sleep 3s;done



### 第五步：按0.05缺失位点过滤
## 以下为wgs.5.sh脚本

#!/bin/bash
#SBATCH -p normal
#SBATCH -J 0.05_mis
#SBATCH --time 2000:00:00
#SBATCH -n 1
#SBATCH -o 10k-1kg-HGDP-925-SGDP.0.05_mis.log
#SBATCH -e err_0.05_mis.log
i=$1
bcftools view  -i "F_MISSING < 0.05" haplo.mult.hc.gall.$i.binary.noindel.nolowq.het_AD.nowoman.vcf -Oz -o haplo.mult.hc.gall.$i.binary.noindel.nolowq.het_AD.nowoman.missing.vcf.gz --threads 50 > ${i}.0.05_mis.log

## 执行脚本wgs.5.sh
for i in `cat list4`; do sbatch wgs.5.sh $i ;sleep 3s;done



### 第六步：将分开的21个区域进行合并，并统计位点数
#在此之前需要先建立索引
for file in *nowoman.missing.vcf.gz; do
    bcftools index $file
done
#合并
ls *nowoman.missing.vcf.gz | xargs bcftools concat -a -d all -Oz -o haplo.mult.hc.gall.all.binary.noindel.nolowq.het_AD.missing.nowoman.vcf.gz > bcftools_all_21.log
# 统计现有位点数量
bcftools +counts haplo.mult.hc.gall.all.binary.noindel.nolowq.het_AD.missing.nowoman.vcf.gz > bcftools_all21count.log


### 第七步：选择变异的位点进行下游的分析
bcftools view -m2 -M2 -v snps haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.vcf.gz |bcftools view -i 'INFO/AC > 0' -Oz -o haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.vcf.gz --threads 20 > Mm2.AC0.log
# 统计现有位点数量
bcftools +counts haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.vcf.gz > bcftools_AC0_snpcount.log
------------------------------------超算-------------------------------------------------------------------------------

# 统计缺失位点数目(按位点统计)
vcftools --vcf haplo.mult.hc.gall.xaf.binary.noindel.nolowq.het.vcf --missing-site --out xaf.het
# 统计缺失位点数目(按个体统计)
vcftools  --vcf haplo.mult.hc.gall.xab.binary.noindel.nolowq.het_AD.nowoman.vcf --missing-indv --out xab.het_AD.ind.txt

# 提取vcf文件中的样本列表
bcftools query -l haplo.mult.hc.gall.all.binary.noindel.nolowq.het_AD.missing.vcf.gz > sample_names.txt


# 检查bam文件的覆盖度
samtools depth -b 10M.bed Y_NA18507_hg19.Y.bam > NA18507.depth
# 用awk提取某列
awk '{print $3}' NA18507.depth > third_column.txt

awk '{print $3}' data.txt | grep -c '^0$'
awk '{print $3}' data.txt | grep -c '^1$'


# 提取已知ID的样本

#!/bin/bash
#SBATCH -p normal
#SBATCH -J extr_woman
#SBATCH --time 2000:00:00
#SBATCH -n 32
#SBATCH -o 10k-1kg-HGDP-925-SGDP.extr_woman.log
#SBATCH -e err_extr_woman.log
i=$1
bcftools view -S Nowoman.txt haplo.mult.hc.gall.$i.binary.noindel.nolowq.het.vcf -o haplo.mult.hc.gall.$i.binary.noindel.nolowq.het.nowoman.vcf > ${i}.extr_woman.log

for i in `cat list4`; do sbatch woman_list.sh $i ;sleep 3s;done


# 检查文件的完整性
gzip -t haplo.mult.hc.gall.all.binary.noindel.nolowq.het_AD.missing.nowoman.vcf.gz
























-----以下是未简化的代码，暂时不用了----------------------------------------------------------------------------------------------------------

##第一部分，把单个bam文件合并成多人的vcf文件
# 移动前缀为list1的bam文件到相应文件夹
while IFS= read -r filename; do
    mkdir -p "$filename"
    mv "${filename}.chrY.bam" "$filename/"
done < list1

# 将bam文件中的chrY修改为Y,并得到后缀为Y.bam的文件
for i in $(cat list1); do
    (cd "$i"; samtools view -@ 30 -h "$i.chrY.bam" | sed "s/chr//g" | samtools view -@ 30 -b - > "$i.Y.bam"; cd ..)
done

# 在当前路径下以及其子目录中的所有文件（包括子目录中的文件）中查找以 .Y.bam 为后缀的 BAM 文件，并为它们建立索引
find . -type f -name "*.Y.bam" -execdir samtools index -@ 10 {} \;


# call出gvcf的脚本，命名为wgs.1.sh
rdir=/home/reference
ref=human_g1k_v37.fasta
gatk  --java-options "-Xmx10G -XX:+UseParallelGC"   HaplotypeCaller --emit-ref-confidence GVCF -R  $rdir/$ref -I ${PWD##*/}.Y.bam -pairHMM AVX_LOGLESS_CACHING -L Y -ploidy 1 --native-pair-hmm-threads 1 -O hc.haplo.${PWD##*/}.gvcf.gz -stand-call-conf 10
tabix -p vcf hc.haplo.${PWD##*/}.gvcf.gz
# 对list1中包含的每个目录进行wgs.1.sh操作
cat list1 | xargs -I {} -P 10 bash -c '(cd {} && bash ../wgs.1.sh > e.haplo.log)'
# 操作完后说索引需要更新，所以用一下代码查找所有.gvcf.gz后缀的文件并更新索引
find . -type f -name "*.gvcf.gz" -exec bash -c 'tabix -f -p vcf "$1" && echo "索引已更新: $1"' _ {} \;


# 首先需要将new.region.bed分成9个区域，最后获得分区域的vcf文件
# 分成9个区域来合并gvcf，并genotype的代码
rdir=/home/reference
ref=chrY_hs37d5.fa
for i in {00..08}; do
    nohup sh -c "
        gatk --java-options \"-Xmx120G -XX:+UseParallelGC\" CombineGVCFs -R $rdir/$ref \$(ls gvcf_MOVE0425/*vcf.gz | awk '{print \" --variant \" \$1}') -L x${i}.bed -O haplo.mult.hc.g.${i}.vcf.gz && 
        gatk --java-options \"-Xmx120G -XX:+UseParallelGC\" GenotypeGVCFs -R $rdir/$ref -V haplo.mult.hc.g.${i}.vcf.gz -O haplo.mult.genotype.${i}.vcf.gz
    " > nohup_${i}.out 2>&1 &
done



------------------------------------使用过但是被遗弃了--------------------------------------------------------------
# （速度非常慢）不分区来合并所有gvcf，然后分别进行SNP和indels的genotyping，以下为一个脚本wgs2.haplo.sh
rdir=/home/reference
ref=chrY_hs37d5.fa
#joint calling
gatk --java-options "-Xmx120G -XX:+UseParallelGC"  CombineGVCFs  -R  $rdir/$ref `ls /home/liuyunhui/2_yunnan/gvcf/*vcf.gz |awk '{print " --variant  "$1}'`  -L new.region.bed -O haplo.mult.hc.g.vcf.gz
#genotyping
gatk  --java-options "-Xmx120G -XX:+UseParallelGC"  GenotypeGVCFs -R  $rdir/$ref -V haplo.mult.hc.g.vcf.gz -O haplo.mult.genotype.vcf.gz
#SNP
gatk  --java-options "-Xmx20G -XX:+UseParallelGC"  VariantRecalibrator  -R $rdir/$ref -L Y -V  haplo.mult.genotype.vcf.gz  --resource:hapmap,known=false,training=true,truth=true,prior=15.0 /home/reference/bundle/b37/hapmap_3.3.b37.vcf.bg.gz --resource:omni,known=false,training=true,truth=false,prior=12.0 /home/reference/bundle/b37/1000G_omni2.5.b37.vcf.bg.gz --resource:1000G,known=false,training=true,truth=false,prior=10.0 /home/reference/bundle/b37/1000G_phase1.snps.high_confidence.b37.vcf.bg.gz --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 /home/reference/bundle/b37/dbsnp_138.b37.vcf.bg.gz  -tranche 100.0 -tranche 99.9 -tranche 99.0 -tranche 90.0  --an QD -an MQ -an MQRankSum -an ReadPosRankSum -an FS -an SOR -mode SNP -O snp.recal   --tranches-file snp.tranches

gatk  --java-options "-Xmx20G -XX:+UseParallelGC" ApplyVQSR -V haplo.mult.genotype.vcf.gz -O haplo.mult.genotype.vqsr.modelsnp.vcf.gz --recal-file snp.recal --tranches-file snp.tranches  -mode SNP --truth-sensitivity-filter-level 99.5 --create-output-variant-index true --exclude-filtered
gatk --java-options "-Xmx20G -XX:+UseParallelGC" SelectVariants -select-type SNP -V haplo.mult.genotype.vqsr.modelsnp.vcf.gz  -O haplo.multi.genotype.vqsr.snp.vcf.gz
#indel
gatk  --java-options "-Xmx10G -XX:+UseParallelGC"  VariantRecalibrator  -R $rdir/$ref -L Y -V haplo.mult.genotype.vcf.gz  --resource:mills,known=true,training=true,truth=true,prior=12.0 /home/reference/bundle/b37/Mills_and_1000G_gold_standard.indels.b37.bg.vcf.gz --resource:1000G,known=false,training=true,truth=false,prior=10.0 /home/reference/bundle/b37/1000G_phase1.indels.b37.vcf.gz --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 /home/reference/bundle/b37/dbsnp_138.b37.vcf.bg.gz -tranche 100.0 -tranche 99.9 -tranche 99.0 -tranche 90.0  --an QD -an MQ -an MQRankSum -an ReadPosRankSum -an FS -an SOR -mode INDEL -O indel.recal --tranches-file indel.tranches
gatk  --java-options "-Xmx10G -XX:+UseParallelGC" ApplyVQSR -V haplo.mult.genotype.vcf.gz -O haplo.mult.genotype.vqsr.modelindel.vcf.gz   --recal-file indel.recal --tranches-file indel.tranches  -mode INDEL --truth-sensitivity-filter-level 99.5 --create-output-variant-index true --exclude-filtered
gatk --java-options "-Xmx20G -XX:+UseParallelGC" SelectVariants -select-type INDEL -V haplo.mult.genotype.vqsr.modelindel.vcf.gz  -O haplo.multi.genotype.vqsr.indel.vcf.gz
# 开始合并的代码
nohup sh wgs2.haplo.sh > e.log 2>&1 &
------------------------------------使用过但是被遗弃了--------------------------------------------------------------



##第二部分，对call出来的vcf进行过滤操作
# 包含未变异位点的分型。将目标文件分成若干个区域，不然速度会很慢，
#写入一个脚本Include_nonvaviants.sh
#!/bin/bash
rdir=/home/reference
ref=human_g1k_v37.fasta
for i in {00..08}; do
    gatk --java-options "-Xmx20G -XX:+UseParallelGC" GenotypeGVCFs -include-non-variant-sites -R $rdir/$ref -L x${i}.bed -V haplo.mult.hc.g.${i}.vcf.gz -O haplo.mult.hc.gall.${i}.vcf.gz > x${i}.log 2>&1
done
#授权
chmod +x Include_nonvaviants.sh
#后台运行
nohup ./Include_nonvaviants.sh > Include_nonvariants.log 2>&1 &



# 去除indel和mnp
for i in {00..08};do nohup  bcftools view --threads 5 -V mnps haplo.mult.hc.gall.$i.vcf.gz  |bcftools view --threads 5 -V indels -o haplo.mult.hc.gall.$i.snps.noindels.vcf &done

# 去除模糊位点，带* 会影响异质性的过滤
for i in {00..08}; do nohup awk -F'\t' '$5 !~ /\*/ { print }' haplo.mult.hc.gall.$i.snps.noindels.vcf > haplo.mult.hc.gall.$i.snps.noindels.awk.vcf & done

# 删除多等位基因，否则无法进行下一步去除异质性位点
for i in {00..08}; do nohup awk '$1 ~ /^#/ || $5 !~ /,/' haplo.mult.hc.gall.$i.snps.noindels.awk.vcf > haplo.mult.hc.gall.$i.snps.noindels.nomultiallele.awk.vcf

# 去除异质性0.15的位点
for i in {00..08}; do nohup perl /home/zhiyongwang/perl/het.pl haplo.mult.hc.gall.$i.snps.noindels.nomultiallele.awk.vcf haplo.mult.hc.gall.$i.snps.noindels.nomultiallele.awk.het0.15.vcf $i.output_changed_lines $i.multi_changed_lines $i.multi_out 0.15 >$i.log & done

# 去除GQ小于30的位点
for i in {00..08}; do nohup awk -F'\t' '$7 !~ /LowQual/ { print }' haplo.mult.hc.gall.$i.snps.noindels.nomultiallele.awk.het0.15.vcf > haplo.mult.hc.gall.$i.snps.noindels.nomultiallele.awk.het0.15.GQ30.vcf & done


# 将少于2个read支持的位点转换为缺失,这个脚本是按照上面的het.pl修改过来的，可以看$i.output_changed_line中的内容，就是转换的位点
for i in {00..08}; do nohup perl /home/zhiyongwang/perl/AD2_filter.pl haplo.mult.hc.gall.$i.snps.noindels.nomultiallele.awk.het0.15.GQ30.vcf haplo.mult.hc.gall.$i.snps.noindels.nomultiallele.awk.het0.15.GQ30.AD2.vcf $i.output_changed_lines $i.multi_changed_lines $i.multi_out 0.15 >$i.log & done

# 压缩文件
for i in {00..08}; do
    bgzip -c haplo.mult.hc.gall.$i.snps.noindels.nomultiallele.awk.het0.15.GQ30.AD2.vcf > haplo.mult.hc.gall.$i.snps.noindels.nomultiallele.awk.het0.15.GQ30.AD2.vcf.gz
done
# 去除东南亚样本,因为东南亚样本位点太少
for file in haplo.mult.hc.gall.*.snps.noindels.nomultiallele.awk.het0.15.GQ30.AD2.vcf.gz
do
  output_file="${file%.vcf.gz}.noSEA.vcf.gz"
  bcftools view -S ^remove.list "$file" -o "$output_file" --threads 50
done

# 按照0.05进行过滤（保留缺失率低于 0.05 位点）
nohup bash -c '
for i in {00..08}; do
    bcftools view -i "F_MISSING < 0.05" haplo.mult.hc.gall.$i.snps.noindels.nomultiallele.awk.het0.15.GQ30.AD2.noSEA.vcf.gz -Oz --threads 20 -o haplo.mult.hc.gall.$i.snps.noindels.nomultiallele.awk.het0.15.GQ30.AD2.noSEA.missing0.05.vcf.gz
done
' > bcftools_0.05.log 2>&1 &

# 将分开的9个区域进行合并
#在此之前需要先建立索引
for file in *AD2.noSEA.missing0.05.vcf.gz; do
    bcftools index $file
done
#合并
nohup sh -c 'ls *AD2.noSEA.missing0.05.vcf.gz | xargs bcftools concat -a -d all -Oz -o haplo.mult.hc.gall.all.snps.noindels.nomultiallele.awk.het0.15.GQ30.AD2.noSEA.missing0.05.vcf.gz' > bcftools_all0_8.log 2>&1 &

# 统计变异和未变异位点数量,在终端中显示
bcftools +counts haplo.mult.hc.gall.all.snps.noindels.nomultiallele.awk.het0.15.GQ30.AD2.noSEA.missing0.05.vcf.gz

#选择只变异的位点进行下游的分析
bcftools view -m2 -M2 -v snps haplo.mult.hc.gall.all.snps.noindels.awk.het0.15.GQ30.AD2.missing0.05.vcf.gz |bcftools view -i 'INFO/AC > 0' -Oz -o haplo.mult.hc.gall.all.snps.noindels.awk.het0.15.GQ30.AD2.missing0.05.Mm2.AC0.vcf.gz --threads 20

