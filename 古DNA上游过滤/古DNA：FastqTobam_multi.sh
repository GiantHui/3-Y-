# 这是提交脚本
# nohup parallel -j 8 \
#        -a list.txt \
#        /home/liuyunhui/Script/aDNA_fastqTobam.sh {} \
#        > /home/liuyunhui/Script/aDNA_fastqTobam.log 2>&1 &

#!/bin/bash
set -euo pipefail

# 1. 获取 fastq 全路径 & 样本名（不含路径、不含扩展名）
FASTQ_FILE="$1"
BASENAME=$(basename "$FASTQ_FILE" .fastq.gz)

# 2. 创建以样本名为名的工作目录并移动 fastq 文件
mkdir -p "$BASENAME"
mv "$FASTQ_FILE" "$BASENAME/"
cd "$BASENAME"

# 3. 定义日志文件：所有输出写入 log
LOGFILE="${BASENAME}.log"
exec > >(tee -i "$LOGFILE") 2>&1

echo "[$(date)] 开始处理样本：$BASENAME"

# 4. 质控清洗
fastp -i "${BASENAME}.fastq.gz" -o "${BASENAME}.clean.fastq.gz" \
  --length_required 30 -h "${BASENAME}.fastp.html" -j "${BASENAME}.fastp.json"

# 5. 比对到参考基因组
bwa aln -l 1024 -n 0.01 -t 4 /mnt/f/参考序列/hg19.fa "${BASENAME}.clean.fastq.gz" > "${BASENAME}.sai"

bwa samse -r "@RG\tID:${BASENAME}\tLB:lib1\tSM:${BASENAME}\tPL:Illumina" \
  /mnt/f/参考序列/hg19.fa "${BASENAME}.sai" "${BASENAME}.clean.fastq.gz" | \
  samtools view -Shb -o "${BASENAME}.bam" -

# 6. 原始比对统计
samtools flagstat "${BASENAME}.bam" > "${BASENAME}.flagstats"

# 7. 排序 & 去重
samtools sort "${BASENAME}.bam" -o "${BASENAME}.sorted.bam"
samtools rmdup "${BASENAME}.sorted.bam" "${BASENAME}.rmdup.bam"
samtools index "${BASENAME}.rmdup.bam"
samtools stats "${BASENAME}.rmdup.bam" > "${BASENAME}.rmdup.stats"
samtools idxstats "${BASENAME}.rmdup.bam" > "${BASENAME}.rmdup.idxstats"

# 8. 提取 chrY
samtools view -F 0x4 -b "${BASENAME}.rmdup.bam" chrY > "${BASENAME}.Y.bam"
samtools sort -o "${BASENAME}.Y.sorted.bam" "${BASENAME}.Y.bam"
samtools index "${BASENAME}.Y.sorted.bam"
samtools idxstats "${BASENAME}.Y.sorted.bam" > "${BASENAME}.Y.idxstats"
samtools stats "${BASENAME}.Y.sorted.bam" > "${BASENAME}.Y.stats"

# 9. 古DNA末端修剪（去 C->T / G->A 损伤）
bam trimBam "${BASENAME}.Y.sorted.bam" "${BASENAME}.Y.trim.bam" 10
samtools index "${BASENAME}.Y.trim.bam"
samtools idxstats "${BASENAME}.Y.trim.bam" > "${BASENAME}.Y.trim.idxstats"
samtools stats "${BASENAME}.Y.trim.bam" > "${BASENAME}.Y.trim.stats"

echo "[$(date)] 样本 ${BASENAME} 处理完成 ✅"
cd ..
