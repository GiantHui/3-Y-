#!/bin/bash
plink --vcf Nanjing_1439.indel.lowq.het.mis0.05.mM2.vcf \
    --recode compound-genotypes \
    --double-id  \
    --out Nanjing_1439

# 定义输入 PED 文件路径
INPUT_PED="/mnt/c/Users/victo/Desktop/825.AC0.ped"
# 提取目录
DIR=$(dirname "$INPUT_PED")
# 提取文件基本名，去除扩展名 .AC0.ped
BASE=$(basename "$INPUT_PED" .AC0.ped)
# 构造 FASTA 文件及重命名后的 FASTA 文件路径
FASTA="${DIR}/${BASE}.fasta"
FINISHED="${DIR}/${BASE}_rename.fasta"

# 利用 awk 将 PED 文件转换为 FASTA 格式：
awk '{
    # 打印 ">" 加上第一列（ID），然后换行
    printf(">%s\n", $1);
    # 从第7列到最后一列，每列只取第一个字符并连续打印
    for(i = 7; i <= NF; i++) {
        printf("%s", substr($i, 1, 1));
    }
    # 打印换行符，表示一条 FASTA 记录结束
    printf("\n");
}' "$INPUT_PED" > "$FASTA"

# 调用 Python 脚本更新 FASTA 文件中的 ID
/home/luolintao/miniconda3/bin/python rename_fasta.py \
    --mapping /mnt/c/Users/victo/Desktop/825_haplogroup.txt \
    --input_fasta "$FASTA" \
    --output_fasta "$FINISHED"
