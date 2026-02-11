#!/bin/bash
#SBATCH -p normal
#SBATCH -J lyh_name
#SBATCH --time=2000:00:00
#SBATCH -n 1
#SBATCH -o name.log
#SBATCH -e name.err

mapfile="map.txt"         # 文件格式：oldID<tab>newID,无表头
outdir="./Nanjing"
mkdir -p "$outdir"

while IFS=$'\t' read -r oldID newID; do
    inbam="${oldID}.bam"
    outbam="${outdir}/${newID}.bam"

    echo "🔄 处理样本：$oldID → $newID"

    if [[ ! -f "$inbam" ]]; then
        echo "❌ 未找到输入文件：$inbam"
        continue
    fi

    # 提取 header 并替换 ID
    samtools view -H "$inbam" > tmp_header.sam
    sed -i "s/${oldID}.bam/${newID}.bam/g; s/${oldID}/${newID}/g" tmp_header.sam

    # 删除所有 @PG 行
    sed -i '/^@PG/d' tmp_header.sam

    # 用干净 header 构建 BAM（注意：这里 samtools 仍可能偷偷加一条 PG）
    samtools reheader tmp_header.sam "$inbam" | samtools view -b - > "$outbam"

    # 再清一次 header，删除 reheader/view 加入的新 @PG
    samtools view -H "$outbam" | grep -v '^@PG' > clean_header.sam
    samtools reheader clean_header.sam "$outbam" > "${outbam}.tmp" && mv "${outbam}.tmp" "$outbam"

    # 索引
    samtools index "$outbam"

    # 验证
    samtools quickcheck "$outbam" && echo "✅ 成功生成：$outbam" || echo "⚠️ 错误处理：$inbam"

done < "$mapfile"

# 清理
rm -f tmp_header.sam clean_header.sam

