#!/bin/bash
# 说明：将当前目录下所有gvcf文件合并成一个包含所有样本的gvcf文件
# 注意：所有待合并的gvcf文件需放在当前目录下

# 设置参考基因组文件（确保文件路径正确）
ref=/public/home/heguanglin/08.fengyuhang/00.bam/Y.fa
gatk --java-options "-Xmx120G -XX:+UseParallelGC" CombineGVCFs \
    -R $ref \
    $(ls *.gvcf.gz | awk '{print "--variant "$1}') \
    -O 4555.gvcf.gz
