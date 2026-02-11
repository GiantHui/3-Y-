#!/bin/bash
# 功能：批量处理从 CRAM -> FASTQ -> 单端比对 -> 排序 BAM
# 用法：./batch_cram2bam.sh <CRAM列表文件>

#################### 配置部分：定义目录、参考序列、线程数等 ####################
NTHREADS=4

CRAM_IN_DIR="/home/liuyunhui/All_SLE_hs37d5/Cram_hg38"             # CRAM 文件所在目录
REF_CRAM="/home/liuyunhui/Reference/Homo_sapiens_assembly38.fasta"
REF_ALIGN="/home/liuyunhui/Reference/human_g1k_v37.fasta"

FASTQ_OUT_DIR="/home/liuyunhui/All_SLE_hs37d5/Fastq_hs37d5"         # 输出解码后的 FASTQ
BAM_OUT_DIR="/home/liuyunhui/All_SLE_hs37d5/37_Bam"             # 输出比对与排序后的 BAM
DONE_DIR="/home/liuyunhui/All_SLE_hs37d5/37_Cram"                      # 存放已处理完成的 CRAM
DONE_TXT="/home/liuyunhui/All_SLE_hs37d5/37_Bam/done.txt"                           # 记录处理完成的文件列表

#################### 参数检查：确保正确传入 CRAM 列表 ####################
if [ $# -ne 1 ]; then
  echo "用法: $0 <CRAM列表文件>"
  exit 1
fi

LIST_FILE=$1
[ ! -f "$LIST_FILE" ] && echo "找不到文件 $LIST_FILE" && exit 2

mkdir -p "$FASTQ_OUT_DIR" "$BAM_OUT_DIR" "$DONE_DIR"

#################### 主流程：逐个样本处理并输出结果 ####################
while read -r CRAM_BASENAME; do
  # 跳过空行和注释行
  [[ -z "$CRAM_BASENAME" || "$CRAM_BASENAME" =~ ^# ]] && continue

  # 拼出完整 CRAM 路径并检查
  CRAMFILE="${CRAM_IN_DIR}/${CRAM_BASENAME}"
  [ ! -f "$CRAMFILE" ] && echo "找不到 $CRAMFILE" && continue

  SAMPLE=$(basename "$CRAM_BASENAME" .cram)
  echo "处理: $SAMPLE"

  # 设置输出文件路径
  FQ="${FASTQ_OUT_DIR}/${SAMPLE}_SE.fastq.gz"
  SAM="${BAM_OUT_DIR}/${SAMPLE}.sam"
  BAM_SORTED="${BAM_OUT_DIR}/${SAMPLE}_sorted.bam"

  # 1) CRAM -> FASTQ
  samtools fastq --reference "$REF_CRAM" -@ "$NTHREADS" -o "$FQ" "$CRAMFILE"

  # 2) FASTQ -> SAM (单端比对)
  bwa mem -t "$NTHREADS" "$REF_ALIGN" "$FQ" > "$SAM"

  # 3) SAM -> BAM 并排序
  samtools view -bS "$SAM" | samtools sort -@ "$NTHREADS" -o "$BAM_SORTED"

  # 4) 建立 BAM 索引
  samtools index "$BAM_SORTED"

  # 记录已处理文件
  echo "$CRAMFILE" >> "$DONE_TXT"

  # 移动 CRAM 及其索引到 Done 目录
  CRAI_FILE_1="${CRAM_IN_DIR}/${SAMPLE}.crai"
  CRAI_FILE_2="${CRAMFILE}.crai"
  if [ -f "$CRAI_FILE_1" ]; then
    mv "$CRAMFILE" "$CRAI_FILE_1" "$DONE_DIR/"
  elif [ -f "$CRAI_FILE_2" ]; then
    mv "$CRAMFILE" "$CRAI_FILE_2" "$DONE_DIR/"
  else
    mv "$CRAMFILE" "$DONE_DIR/"
    echo "未找到 $CRAMFILE 的索引文件"
  fi

  echo
done < "$LIST_FILE"

echo "全部处理完成！"
