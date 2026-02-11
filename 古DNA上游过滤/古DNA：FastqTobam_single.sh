#!/bin/bash

# 1 基本质控
fastp -i ERR10833072.fastq.gz -o ERR10833072.clean.fastq.gz \
  --length_required 30 -h fastp.html -j fastp.json

# 2 比对到参考基因组
# Step 1: 比对前缀生成 .sai 文件
bwa aln -l 1024 -n 0.01 -t 4 /mnt/f/参考序列/hg19.fa ERR10833072.clean.fastq.gz > ERR10833072.sai
# Step 2: 生成 SAM 并立即转为 BAM
bwa samse -r "@RG\tID:ERR10833072\tLB:lib1\tSM:ERR10833072\tPL:Illumina" \
    /mnt/f/参考序列/hg19.fa ERR10833072.sai ERR10833072.clean.fastq.gz | \

samtools view -Shb -o ERR10833072.bam -

# 3 评估原始 BAM 比对质量
samtools flagstat ERR10833072.bam > ERR10833072.flagstats

# 4 排序（为去重做准备）
samtools sort ERR10833072.bam -o ERR10833072.sorted.bam

# 5 去除 PCR duplicates
samtools rmdup ERR10833072.sorted.bam ERR10833072.rmdup.bam
samtools index ERR10833072.rmdup.bam
# 生成详细 mapping 质量报告（非常丰富）
samtools stats ERR10833072.rmdup.bam > ERR10833072.rmdup.stats
# 输出每条染色体的 mapped read 数量
samtools idxstats ERR10833072.rmdup.bam > ERR10833072.rmdup.idxstats


# 6 提取 mapped 且位于 chrY 的 reads
# 查看染色体比对情况及表示方法
samtools view ERR10833072.rmdup.bam | cut -f 3 | sort | uniq -c
# 提取Y染色体
samtools view -F 0x4 -b ERR10833072.rmdup.bam chrY > ERR10833072.Y.bam
# 排序并索引
samtools sort -o ERR10833072.Y.sorted.bam ERR10833072.Y.bam
samtools index ERR10833072.Y.sorted.bam
# 可选：统计信息
samtools idxstats ERR10833072.Y.sorted.bam > ERR10833072.Y.idxstats
samtools stats ERR10833072.Y.sorted.bam > ERR10833072.Y.stats

# 7 修剪 5’ 端（C→T / G→A 损伤）
bam trimBam ERR10833072.Y.sorted.bam ERR10833072.Y.trim.bam 10
samtools index ERR10833072.Y.trim.bam
# 质量统计
samtools idxstats ERR10833072.Y.trim.bam > ERR10833072.Y.trim.idxstats
samtools stats ERR10833072.Y.trim.bam > ERR10833072.Y.trim.stats
