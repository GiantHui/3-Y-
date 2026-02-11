
## 个人目录中无pathPhynder，需要先source一下，才能开始使用
vim ~/.bash_profile
alias pathPhynder="Rscript /home/zhiyongwang/pathPhynder/pathPhynder.R"
source ~/.bash_profile
## pathPhynder路径
/home/zhiyongwang/pathPhynder/pathPhynder.R
## phynder路径
/home/zhiyongwang/phynder/phynder


#1 输入文件：已构建的现代人树文件及样本的vcf文件。输出文件:包含每个树枝上SNP信息的branches.snp文件(几分钟完成)
/home/zhiyongwang/phynder/phynder -B -o branches.snp Hui_all_Raxml.raxml.rename.bestTree Hui_192_outB_Mm2_AC0_rename.vcf
#2 这将输出一个用于变异调用的BED文件和用于系统发育定位的表格。指定的前缀是本步的输出文件的前缀(几分钟完成)
pathPhynder -s prepare -i Hui_all_Raxml.raxml.rename.bestTree -p Hui_192 -f branches.snp -G /home/zhiyongwang/pathPhynder/data/210513.snps_isogg_curated.txt
#3 指定的前缀是第2步的输出文件的前缀，需要给出aDNA的路径文件bam_list，这一步多线程同时运行（800个样本大概1小时完成）
nohup bash -c '
cat bam_list | xargs -P 30 -I {} bash -c '"'"'
    Rscript /home/zhiyongwang/pathPhynder/pathPhynder.R -i Hui_all_Raxml.raxml.rename.bestTree -p tree_data/Hui_192 -b {} -s all -t 100 -G /home/zhiyongwang/pathPhynder/data/210513.snps_isogg_curated.txt
'"'"'
' > place_aDNA.log 2>&1 &

------------------------------------官网代码------------------------------------
# 代码只有三步
# 1 输入文件：已构建的现代人树文件及样本的vcf文件。输出文件:包含每个树枝上SNP信息的branches.snp文件
phynder -B -o branches.snp tree.nwk tree.vcf.gz
#2 这将输出一个用于变异调用的BED文件和用于系统发育定位的表格。
pathPhynder -s prepare -i tree.nwk -p <prefix_output> -f branches.snp
#3 单样本
pathPhynder -s all -i tree.nwk -p tree_data/<prefix_output> -b <sample.bam>
#3 多样本
pathPhynder -s all -i tree.nwk -p tree_data/<prefix_output> -l <bam_list>

------------------------------------官网代码------------------------------------

