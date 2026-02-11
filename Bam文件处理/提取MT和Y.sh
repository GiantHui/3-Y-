#!/bin/bash

# 输入列表文件（每行一个BAM文件的路径）
male_list="male_bam_list.txt"
female_list="female_bam_list.txt"

# 设置输出目录
outdir="extracted_bams"
mkdir -p "$outdir"

# 处理男性样本：提取 chrY 和 chrM
while read bam; do
  name=$(basename "$bam" .bam)
  samtools view -b -o "$outdir/${name}.bam" "$bam" Y MT
  echo "提取男性样本：$bam → ${name}.bam"
done < "$male_list"

# 处理女性样本：只提取 chrM
while read bam; do
  name=$(basename "$bam" .bam)
  samtools view -b -o "$outdir/${name}.bam" "$bam" MT
  echo "提取女性样本：$bam → ${name}.bam"
done < "$female_list"
