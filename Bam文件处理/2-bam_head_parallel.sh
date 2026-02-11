#!/bin/bash

# 设置输入输出路径
input_dir="/home/liuyunhui/All_SLE_hs37d5/Original_Bam"  # 输入 BAM 文件夹路径

# 创建文件夹：成功和失败的 BAM 文件夹
mkdir -p /home/liuyunhui/All_SLE_hs37d5/Rh_done_bam 
mkdir -p /home/liuyunhui/All_SLE_hs37d5/Rh_failed_bam

# 确保 parallel 可用
command -v parallel >/dev/null 2>&1 || { echo "parallel is not installed. Exiting."; exit 1; }

# 使用 parallel 并行执行 AddOrReplaceReadGroups
ls $input_dir/*.chrY_sorted.bam | parallel --jobs 10 '
    bam_file={};  # 输入 BAM 文件路径
    base_name=$(basename $bam_file .chrY_sorted.bam);  # 提取文件的 ID 部分（去除后缀）

    # 对应的 bai 文件路径
    bai_file="/home/liuyunhui/All_SLE_hs37d5/Original_Bam/$base_name.chrY_sorted.bai";  # 构建 .bai 文件的路径

    # 使用 Picard 命令进行读组添加
    java -jar /home/anaconda3/envs/picard/share/picard-2.27.4-0/picard.jar \
        AddOrReplaceReadGroups \
        I=$bam_file \
        O=/home/liuyunhui/All_SLE_hs37d5/Bam_rh_Done/$base_name.rh.bam \
        RGID=1 RGLB=lib1 RGPL=illumina RGPU=unit1 RGSM=$base_name \
        CREATE_INDEX=true \
    && mv $bam_file /home/liuyunhui/All_SLE_hs37d5/Rh_done_bam/$base_name.chrY_sorted.bam && mv $bai_file /home/liuyunhui/All_SLE_hs37d5/Rh_done_bam/$base_name.chrY_sorted.bai \
    || { echo "Error processing $bam_file"; mv $bam_file /home/liuyunhui/All_SLE_hs37d5/Rh_failed_bam/$base_name.chrY_sorted.bam; mv $bai_file /home/liuyunhui/All_SLE_hs37d5/Rh_failed_bam/$base_name.chrY_sorted.bai; }
'

echo "任务完成"
