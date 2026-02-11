#!/bin/bash

# 设置输入BAM文件目录和输出目录
BAM_DIR="/home/liuyunhui/All_SLE_hs37d5"
OUTPUT_DIR="/home/liuyunhui/All_SLE_hs37d5/Coverage"
BED_FILE="/home/liuyunhui/All_SLE_hs37d5/1.bed"
BAMDST_BIN="/home/zhiyongwang/software/bamdst/bamdst"
LIST_FILE="/home/liuyunhui/All_SLE_hs37d5/list/list_all.txt"
BAM2COVERAGE_DIR="/home/liuyunhui/All_SLE_hs37d5/bam2coverage"

# 检查 list 文件是否存在
if [[ ! -f "$LIST_FILE" ]]; then
    echo "Error: List file $LIST_FILE not found."
    exit 1
fi

# 创建 bam2coverage 目录（如果不存在）
mkdir -p "$BAM2COVERAGE_DIR"

echo "Processing list: $LIST_FILE"

# 使用 parallel 并行处理，每一行的 {} 替换为 BAM 文件名，设置并行任务数为16
cat "$LIST_FILE" | parallel -j 16 --line-buffer '
    bam_file="{}"
    if [[ -f "'$BAM_DIR'/$bam_file" ]]; then
        # 提取文件名前缀
        filename=$(basename "$bam_file")
        prefix="${filename%.chrY_sorted.bam}"
        output_subdir="'$OUTPUT_DIR'/${prefix}_coverage"

        # 创建输出子目录
        mkdir -p "$output_subdir"

        # 运行 bamdst 并指定输出目录
        "'$BAMDST_BIN'" -p "'$BED_FILE'" -o "$output_subdir" "'$BAM_DIR'/$bam_file"

        echo "Processed: $bam_file -> $output_subdir"

        # 移动处理完的 bam 文件到 bam2coverage 目录
        mv "'$BAM_DIR'/$bam_file" "'$BAM2COVERAGE_DIR'/"
    else
        echo "Warning: BAM file not found - '$BAM_DIR'/$bam_file"
    fi
'

# 统计当前 list 处理的 BAM 文件深度信息，并排序输出
coverage_summary="$OUTPUT_DIR/$(basename "$LIST_FILE")_coverage_summary_sorted.txt"
echo -e "BAM_File\tAverage_Depth" > "$coverage_summary"

# 针对每个 _coverage 目录下的 depth 文件计算平均深度
for depth_file in "$OUTPUT_DIR"/*_coverage/*.depth
do
    if [[ -f "$depth_file" ]]; then
        avg_depth=$(awk '{sum+=$3} END {if (NR>0) print sum/NR; else print 0}' "$depth_file")
        bam_name=$(basename "$depth_file" | sed 's/_coverage.depth//')
        echo -e "$bam_name\t$avg_depth" >> "$coverage_summary"
    fi
done

# 按深度降序排列结果
sort -k2,2nr "$coverage_summary" -o "$coverage_summary"
