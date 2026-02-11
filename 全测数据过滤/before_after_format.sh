#!/bin/bash
#SBATCH -p normal                 # 使用的分区
#SBATCH -J lyh_field_compare     # 作业名称
#SBATCH --time=2000:00:00        # 最大运行时间
#SBATCH -n 1                     # 使用1个CPU核
#SBATCH -o field_compare.log     # 标准输出日志文件
#SBATCH -e field_compare.err     # 错误输出日志文件

# === 用户配置区 ===
vcf_before="xibei.Tibetan.gsrd.iScience.illumina.1722.gall.indel.lowq.vcf.gz"  # 合并前VCF文件
vcf_after="7305_sexbi.indel.lowq.het.vcf.gz"                                    # 合并后VCF文件
sample="GSRD008319A01_BB1_01"                                                   # 要比较的样本ID
region="chrY:2655441,chrY:2655471"                                              # 指定比较的位点，可留空表示全基因组
output="field_compare.txt"                                                      # 输出结果文件名

# 输出表头（使用TAB分隔）
echo -e "Sample\tCHROM\tPOS\tFORMAT_before\tVALUE_before\tFORMAT_after\tVALUE_after" > "$output"

# 解析region参数（非空则加到bcftools命令中）
region_opt=""
if [ -n "$region" ]; then
    region_opt="-r $region"
fi

# 从vcf_before提取CHROM、POS、FORMAT列（第9列）和样本值列（第10列）
bcftools view $region_opt -s "$sample" "$vcf_before" | grep -v '^#' | \
awk -v OFS="\t" '{print $1, $2, $9, $10}' > before.txt

# 从vcf_after提取CHROM、POS、FORMAT列（第9列）和样本值列（第10列）
bcftools view $region_opt -s "$sample" "$vcf_after" | grep -v '^#' | \
awk -v OFS="\t" '{print $1, $2, $9, $10}' > after.txt

# 合并前后文件的信息，对比相同位点的字段和值是否一致
awk -v sample="$sample" 'BEGIN{OFS="\t"} 
FNR==NR {
    key = $1"\t"$2;              # 以 CHROM+POS 为键保存 before 文件的 FORMAT 和 VALUE
    fmt_b[key] = $3;
    val_b[key] = $4;
    next;
}
{
    key = $1"\t"$2;              # 查找 after 文件是否有相同位点并输出对比信息
    if (key in fmt_b) {
        print sample, $1, $2, fmt_b[key], val_b[key], $3, $4
    }
}' before.txt after.txt >> "$output"

echo "✅ 完成：结果写入 $output"
