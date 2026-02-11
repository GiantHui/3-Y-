#!/bin/bash

# 定义文件夹路径
folder="./list"

# 获取文件列表
files=("$folder"/*)

# 对文件进行两两配对
for ((i = 0; i < ${#files[@]}; i++)); do
  for ((j = i + 1; j < ${#files[@]}; j++)); do
    file1="${files[i]}"
    file2="${files[j]}"
    filename1=$(basename "$file1")
    filename2=$(basename "$file2")
    output_file="${filename1}_${filename2}.txt"
    perl /home/zhiyongwang/perl/pairwise-sample-diffs-VCF.pl haplo.mult.hc.gall.all.snps.noindels.awk.het0.15.GQ30.AD2.choose.missing0.05.Mm2.AC0.vcf "$file1" "$file2" > "$output_file"
  done
done

