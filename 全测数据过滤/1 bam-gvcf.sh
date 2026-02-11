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

# 首先需要将new.region.bed分成9个区域
# 分成9个区域来合并的代码
rdir=/home/reference
ref=chrY_hs37d5.fa
for i in {00..08}; do
    nohup sh -c "
        gatk --java-options \"-Xmx120G -XX:+UseParallelGC\" CombineGVCFs -R $rdir/$ref \$(ls gvcf_MOVE0425/*vcf.gz | awk '{print \" --variant \" \$1}') -L x${i}.bed -O haplo.mult.hc.g.${i}.vcf.gz && 
        gatk --java-options \"-Xmx120G -XX:+UseParallelGC\" GenotypeGVCFs -R $rdir/$ref -V haplo.mult.hc.g.${i}.vcf.gz -O haplo.mult.genotype.${i}.vcf.gz
    " > nohup_${i}.out 2>&1 &
done

