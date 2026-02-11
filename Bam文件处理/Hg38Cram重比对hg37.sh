#!/bin/bash
# 批量处理从 CRAM -> FASTQ -> 单端比对 -> 排序 BAM
# 使用方式：./batch_cram2bam.sh cram_list_1.txt
#           ./batch_cram2bam.sh cram_list_2.txt
# 等等（可以在多个会话/窗口并行执行）

###################################
# 0) 参数检查
###################################
if [ $# -ne 1 ]; then
  echo "用法: $0 <CRAM列表文件>"
  echo "例如: $0 cram_list_1.txt"
  exit 1
fi

LIST_FILE=$1
if [ ! -f "$LIST_FILE" ]; then
  echo "错误：找不到文件 $LIST_FILE"
  exit 2
fi

###################################
# 1) 配置部分，根据实际环境修改
###################################
# (a) 解码 CRAM 的参考序列（与 CRAM 内部MD5等信息一致）
REF_CRAM="/home/liuyunhui/Reference/Homo_sapiens_assembly38.fasta"

# (b) 单端比对使用的参考序列
REF_ALIGN="/home/liuyunhui/Reference/human_g1k_v37.fasta"

# (c) 线程数
NTHREADS=4

###################################
# 2) 脚本主体
###################################
echo ">>> 开始批量处理，列表文件: $LIST_FILE"
while read -r CRAMFILE
do
  # 如果读到空行或以#开头的注释行，跳过
  [[ -z "$CRAMFILE" ]] && continue
  [[ "$CRAMFILE" =~ ^#.* ]] && continue
  
  # 检查文件是否存在
  if [ ! -f "$CRAMFILE" ]; then
    echo "警告：找不到文件 $CRAMFILE，跳过"
    continue
  fi
  
  # 提取样本前缀名(去掉后缀.cram)
  SAMPLE=$(basename "$CRAMFILE" .cram)

  echo "===> 开始处理: $SAMPLE"

  # 第一步：从 CRAM 解码得到单端 FASTQ
  samtools fastq \
    --reference "$REF_CRAM" \
    -@ "$NTHREADS" \
    -o "${SAMPLE}_SE.fastq.gz" \
    "$CRAMFILE"

  # 第二步：用 BWA 对单端 FASTQ 进行比对，输出 SAM
  bwa mem -t "$NTHREADS" "$REF_ALIGN" "${SAMPLE}_SE.fastq.gz" \
    > "${SAMPLE}.sam"

  # 第三步：将 SAM 转换为 BAM 并排序
  samtools view -bS "${SAMPLE}.sam" \
    | samtools sort -@ "$NTHREADS" -o "${SAMPLE}_sorted.bam"

  # 第四步：建立 BAM 索引
  samtools index "${SAMPLE}_sorted.bam"

  echo "===> 处理完成: $SAMPLE"
  echo
done < "$LIST_FILE"

echo ">>> 全部处理完成！"