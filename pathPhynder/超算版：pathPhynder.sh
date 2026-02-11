# 前两步不变，最后一步可以单个文件运行或者多文件并行运算

#!/bin/bash
#SBATCH -p normal
#SBATCH -J lyh_aDNA
#SBATCH --time 2000:00:00
#SBATCH -n 1
#SBATCH -o aDNA.log
#SBATCH -e aDNA.err

# 步骤1：根据树文件vcf，输出包含每个树枝上SNP信息的branches.snp文件
/public/home/heguanglin/08.fengyuhang/software/phynder/phynder \
    -B -o branches.snp 3617_9th.tree 3617.rename.vcf

# 步骤2：输出一个用于变异检测的BED和用于系统发育定位的文件
Rscript /public/home/heguanglin/08.fengyuhang/software/pathPhynder-master/pathPhynder.R \
    -s prepare \
    -i 3617_9th.tree \
    -p 3617_9th \
    -f branches.snp \
    -G /public/home/heguanglin/08.fengyuhang/software/pathPhynder-master/data/210513.snps_isogg_curated.txt

# 步骤3：根据aDNA的路径，将其定位到似然树中
### 逐个运行
Rscript /public/home/heguanglin/08.fengyuhang/software/pathPhynder-master/pathPhynder.R \
    -i 3617_9th.tree \
    -p tree_data/3617_9th \
    -l /public/home/heguanglin/10.liuyunhui/list/All_bam_list.txt \
    -s all \
    -G 210513.snps_isogg_curated.txt

### 并行运算
## 测试变量i是否存在
for i in `cat /public/home/heguanglin/10.liuyunhui/list/All_bam_list.txt | head -10`;do(echo ${i});done
## 运行测试bam文件
for i in `cat /public/home/heguanglin/10.liuyunhui/list/All_bam_list.txt | head -10`;do(sbatch pathphynder_parallel.sh ${i});done
## 跳过前10个测试文件
for i in `cat /public/home/heguanglin/10.liuyunhui/list/All_bam_list.txt | head -200 | tail -190`;do(sbatch pathphynder_parallel.sh ${i});done

## pathphynder_parallel.sh脚本
#!/bin/bash
#SBATCH -p normal
#SBATCH -J lyh_aDNA
#SBATCH --time 2000:00:00
#SBATCH -n 1
#SBATCH -o aDNA.log
#SBATCH -e aDNA.err
bam=$1
Rscript /public/home/heguanglin/08.fengyuhang/software/pathPhynder-master/pathPhynder.R -i 3617_9th.tree -p tree_data/3617_9th -b ${bam} -s all -G 210513.snps_isogg_curated.txt
