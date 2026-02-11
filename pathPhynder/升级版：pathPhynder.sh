## 个人目录中无pathPhynder，需要先source一下，才能开始使用
vim ~/.bash_profile
alias pathPhynder="Rscript /home/zhiyongwang/pathPhynder/pathPhynder.R"
source ~/.bash_profile
## pathPhynder路径
/home/zhiyongwang/pathPhynder/pathPhynder.R
## phynder路径
/home/zhiyongwang/phynder/phynder



#!/bin/bash
# =============================================================================
# 脚本说明：
# 1. 使用 phynder 生成包含每个树枝上 SNP 信息的文件 (branches.snp)；
# 2. 调用 pathPhynder 的 prepare 模块，生成用于变异调用的 BED 文件和系统发育定位表格，
#    输出文件以指定前缀命名；
# 3. 利用 pathPhynder.R 对 aDNA 样本进行系统发育定位，采用多线程并行运行，并记录日志。
# =============================================================================

# -------------------------------
# 变量定义：输入文件、输出文件及目录
# -------------------------------

# 可执行程序及脚本路径
PHYNDER_BIN="/home/zhiyongwang/phynder/phynder"         # phynder 程序
PATHPHYNDER_R="/home/zhiyongwang/pathPhynder/pathPhynder.R"  # pathPhynder 的 R 脚本

# 数据文件及目录
TREE_FILE="/home/liuyunhui/Illumina_WGS/ML_tree/Illumina_700_8M.raxml.bestTree"           # 现代人树文件
VCF_FILE="/home/liuyunhui/Illumina_WGS/vcf/Illumina_700.8M.noindel.nolowq.het.mis.mM2.rename.vcf"  # 样本 VCF 文件
BAM_LIST="/home/liuyunhui/Illumina_WGS/list/Southeast_ID_dir.txt"  # aDNA 样本 BAM 文件列表
CURATED_SNP="/home/zhiyongwang/pathPhynder/data/210513.snps_isogg_curated.txt"  # 已整理的 SNP 文件

# 输出文件及前缀
BRANCH_SNP="/home/liuyunhui/Illumina_WGS/ML_tree/branches.snp"  # Step 1 输出：各树枝 SNP 信息文件
PREFIX="SE_Asia"                         # Step 2/3 输出文件前缀
OUTPUT_DIR="tree_data"                   # Step 3 输出目录前缀，生成类似 "tree_data/SE_Asia" 的目录
LOG_FILE="SE_Asia.log"                   # Step 3 日志文件

# -------------------------------
# Step 1：生成 branches.snp 文件
# 输入：TREE_FILE 和 VCF_FILE
# 输出：BRANCH_SNP 文件
# -------------------------------
echo "Step 1: Running phynder to generate branch SNP file..."
$PHYNDER_BIN -B -o "$BRANCH_SNP" "$TREE_FILE" "$VCF_FILE"

# /home/zhiyongwang/phynder/phynder -B -o /home/liuyunhui/Illumina_WGS/ML_tree/branches.snp /home/liuyunhui/Illumina_WGS/ML_tree/Illumina_700_8M.raxml.bestTree /home/liuyunhui/Illumina_WGS/vcf/Illumina_700.8M.noindel.nolowq.het.mis.mM2.rename.vcf

# -------------------------------
# Step 2：利用 pathPhynder 生成变异调用所需的 BED 文件和定位表格
# 输入：TREE_FILE、BRANCH_SNP、CURATED_SNP
# 输出：以 PREFIX 为前缀的 BED 文件和表格
# 在哪里执行该代码，就会在哪里生成结果文件
# -------------------------------
echo "Step 2: Preparing BED file and placement table using pathPhynder..."
pathPhynder -s prepare -i "$TREE_FILE" -p "$PREFIX" -f "$BRANCH_SNP" -G "$CURATED_SNP"

# pathPhynder -s prepare -i /home/liuyunhui/Illumina_WGS/ML_tree/Illumina_700_8M.raxml.bestTree -p SEA -f /home/liuyunhui/Illumina_WGS/ML_tree/branches.snp -G /home/zhiyongwang/pathPhynder/data/210513.snps_isogg_curated.txt

# -------------------------------
# Step 3：对 aDNA 样本进行系统发育定位（多线程并行）
# 输入：TREE_FILE、BAM_LIST、CURATED_SNP
# 输出：放置结果存于 OUTPUT_DIR/PREFIX
# 日志将写入 LOG_FILE
# 使用 GNU parallel 替换 xargs 进行并行调用
# -------------------------------
echo "Step 3: Running aDNA phylogenetic placement in parallel using GNU parallel..."
parallel -j 10 "Rscript $PATHPHYNDER_R -i $TREE_FILE -p $OUTPUT_DIR/$PREFIX -b {} -s all -t 100 -G $CURATED_SNP" :::: "$BAM_LIST" > "$LOG_FILE" 2>&1


# xargs -P 10 -I {} bash -c '
#     Rscript /home/zhiyongwang/pathPhynder/pathPhynder.R -i /home/liuyunhui/Illumina_WGS/ML_tree/Illumina_700_8M.raxml.bestTree -p tree_data/SEA -b {} -s all -t 100 -G /home/zhiyongwang/pathPhynder/data/210513.snps_isogg_curated.txt
# ' < /home/liuyunhui/Illumina_WGS/list/Southeast_ID_dir.txt > place_SEA.log 2>&1




echo "All steps completed. Please check ${LOG_FILE} for the placement log."
