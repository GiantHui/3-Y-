#!/bin/bash

# 定义文件列表
list1="list1"
list2="list2"

# 检查文件是否存在
if [[ ! -f "$list1" ]]; then
  echo "错误：文件 $list1 不存在。"
  exit 1
fi

if [[ ! -f "$list2" ]]; then
  echo "错误：文件 $list2 不存在。"
  exit 1
fi

# 读取 list1 和 list2 的内容到数组
mapfile -t array1 < "$list1"
mapfile -t array2 < "$list2"

# 遍历数组，依次选择 $1 和 $2 并执行 Perl 脚本
for item1 in "${array1[@]}"; do
  for item2 in "${array2[@]}"; do
    # 检查名字是否相同
    if [[ "$item1" == "$item2" ]]; then
      echo "跳过相同名字的组合：$item1 和 $item2"
      continue
    fi
    
    output_file="${item1}_${item2}.txt"
    perl /home/zhiyongwang/perl/pairwise-sample-diffs-VCF.pl \
      haplo.mult.hc.gall.all.snps.noindels.awk.het0.15.GQ30.AD2.choose.missing0.05.Mm2.AC0.vcf \
      "$item1" "$item2" > "$output_file"
  done
done

