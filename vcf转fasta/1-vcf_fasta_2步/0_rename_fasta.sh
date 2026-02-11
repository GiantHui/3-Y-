#!/bin/bash
# plink --vcf /mnt/f/Nanjing_Y/Nanjing_389_AC0.vcf \
#     --recode compound-genotypes \
#     --double-id  \
#     --out /mnt/f/Nanjing_Y/Nanjing_389

# 定义输入 PED 文件路径
INPUT_PED="/mnt/d/Sex_biased_project/Baiyunnan_AC0.ped"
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
python /mnt/f/OneDrive/科研/4_代码/shell/vcf文件转换/1-vcf_fasta_2步/ped_fasta_N.py \
    --mapping /mnt/d/Sex_biased_project/7049_sexbi.indel.lowq.het.dp2.mis0.05.mM2.format.list.haploGrouper2 \
    --input_fasta "$FASTA" \
    --final_fasta "$FINISHED"
