Ypipeline

# 变异统计
bcftools query -f '%CHROM\t%POS\t%INFO/AC\t%INFO/AF\n'  /data/liuyunhui/capture/vcf/output/584_8M.indel.lowq.het.dp2.mis0.05.mM2.vcf > 584_8M.variant

# 从bam文件中提取指定ID的个体
samtools view -b -r SQ24034123-6-M161-1 -r SQ24034124-7-M161-2 -r SQ24034129-12-M161 HRR1864859_Y.bam > HRR1864859_final_Y.bam


# awk提取某列
samtools view HRR1506169.Y.bam |grep "RG:Z" |awk -v FS=":" '{print $NF}' > | sort | uniq
samtools view HRR1864859_final_Y.bam |grep "RG:Z" |awk -v FS=":" '{print $NF}' | sort | uniq

# aDNA从bam生成vcf
for bam in /home/liuyunhui/aDNA_Dawenkou/Femal_bam/*Y.bam; do
    bcftools mpileup -Ou -f /home/liuyunhui/aDNA_Dawenkou/Y_bam/Y.fa $bam | bcftools call -mv -Oz -o $(basename $bam .bam).vcf.gz
done


# 参考基因组生成索引
samtools faidx Y.fa


# 为bam文件建立索引并切出Y染色体
for bam in /home/liuyunhui/aDNA_Dawenkou/bam/*.bam; do
    samtools index $bam
    samtools view -b $bam Y > ${bam%.bam}_Y.bam
done



# 查看bam文件的染色体表示方法
samtools view /home/liuyunhui/aDNA_Dawenkou/bam/HRR1864857.bam | cut -f 3 | sort | uniq -c

# bam文件建立索引
samtools index your.bam

# 更改vcf文件中的样本ID,list无表头,第一列是原始ID，第二列是替换的ID
bcftools reheader -s ID_hap_list -o Hui_192_outB_Mm2_AC0_rename.vcf Hui_192_outB_Mm2_AC0.vcf
# 查看更改过后的ID
bcftools query -l Hui_192_outB_Mm2_AC0_rename.vcf > 1.list



# 统计现有位点数量
bcftools +counts haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.vcf.gz > bcftools_AC0_snpcount.log


# 计算vcf文件中的个体数
bcftools query -l haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.indv.AC0.vcf | wc -l

# 从vcf中提取已知ID的vcf，list没有表头
bcftools view -S HM_94_list.txt haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.indv.AC0.vcf -o HM_94.vcf

# 选择变异的位点进行下游的分析
bcftools view -m2 -M2 -v snps Nanjing_389.vcf |bcftools view -i 'INFO/AC > 0' -Oz -o Nanjing_389_AC0.vcf --threads 20 > HM_94_Mm2.AC0.log


# 查看vcf的位点数
grep -v "^#" haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.indv.AC0.vcf | wc -l

## vcf转fasta的脚本，放在一起
# 下面是VcftoFasta.sh
#!/bin/bash
#SBATCH -p normal
#SBATCH -J vcf_fas
#SBATCH --time 2000:00:00
#SBATCH -n 1
#SBATCH -o 10k-1kg-HGDP-925-SGDP.vcf_fas.log
#SBATCH -e vcf_fas.log
name=haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.4014   # 定义文件名变量
bgzip -c  -d $name.vcf.gz >$name.vcf  # vcf.gz文件解压缩
plink --vcf $name.vcf --recode compound-genotypes --double-id  --out $name  # 将vcf文件转换为ped和map文件

bcftools view -h $name.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g" > $name.list
python /public/home/heguanglin/08.fengyuhang/software/haploGrouper/hGrpr2.py \
                 -v $name.vcf  \
                 -t /public/home/heguanglin/08.fengyuhang/software/haploGrouper/data/treeFileNEW_isogg2019.txt \
                 -l /public/home/heguanglin/08.fengyuhang/software/haploGrouper/data/snpFile_b37_isogg2019.txt \
                 -i $name.list \
                 -o $name.list.haploGrouper \
                 -x $name.list.haploGrouper1

awk '{print $1 "\t" $2}' $name.list.haploGrouper >$name.list.haploGrouper2
paste -d' '  <(tail --lines=+2  $name.list.haploGrouper2) <(cat $name.ped |cut -d' ' -f3-) |perl -npe "s/\t/_/"|cut -d' ' -f1,6-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g"|perl -npe  "s/ /\t/;s/ //g;"|perl -npe "s/.*\t\?+$//"|grep -v "^$"|perl -npe "s/\t/\n/"> $name.fasta

# 运行该脚本VcftoFasta.sh
sbatch VcftoFasta.sh


# 计算每个样本fasta的长度
awk '/^>/ {if (seqlen){print seqlen}; printf substr($0,2)": ";seqlen=0;next; } { seqlen += length($0)} END {print seqlen}' $name.fasta

# 统计缺失位点数目(按位点统计)
vcftools --vcf haplo.mult.hc.gall.xaf.binary.noindel.nolowq.het.vcf --missing-site --out xaf.het
# 统计缺失位点数目(按个体统计)
vcftools  --vcf haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.vcf --missing-indv --out all.het.missing.nowoman.Mm2.AC0.ind

# 提取vcf文件中的样本列表
bcftools query -l haplo.mult.hc.gall.all.binary.noindel.nolowq.het_AD.missing.vcf.gz > sample_names.txt


# 检查bam文件的覆盖度
samtools depth -b 10M.bed Y_NA18507_hg19.Y.bam > NA18507.depth
# 用awk提取某列
awk '{print $3}' NA18507.depth > third_column.txt

awk '{print $3}' data.txt | grep -c '^0$'
awk '{print $3}' data.txt | grep -c '^1$'




常用集锦
#vcf转单倍体fasta
#1 将vcf转成ped，map文件
plink --vcf Illumina2207_Y.vcf --recode compound-genotypes --double-id  --out Illumina2207_Y_vcf_recode
#2.1 二倍体ped转单倍体fasta,0转换成N
cat Illumina2207_Y_vcf_recode.ped | cut -d' ' -f1,7- | perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g" | perl -npe "s/ /\t/;s/ //g" | perl -npe "s/\t/\n/" > Illumina2207_Y_vcf_recode.fasta
#2.2 二倍体ped转单倍体fasta,0转换成?，适用于进行lineagetraker建树的fasta
cat Illumina2207_Y_vcf_recode.ped | cut -d' ' -f1,7- | perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ ?/g" | perl -npe "s/ /\t/;s/ //g" | perl -npe "s/\t/\n/" > Illumina2207_Y_vcf_recode_tree.fasta


# 过滤出部分样本，2207_Y_ID是已知需要的样本ID，没有表头
bcftools view -S 2207_Y_ID Illumina2636_Y.vcf -o Illumina2207_Y.vcf

# 查看bam文件
samtools view 023-0000-2748.chrY.bam | less -S

# 查看内存
top
q

# 寻找当前目录及子目录下是否有以chrY.bam.bai为后缀的文件
find . -type f -name "*.chrY.bam.bai"


# 服务器开账号
su
forensic

sudo useradd -m -d /home/erzhushao erzhushao

sudo passwd erzhushao
erzhushao

vim /etc/passwd

# 过滤出部分样本，2207_Y_ID是已知需要的样本ID，没有表头
bcftools view -S 2207_Y_ID Illumina2636_Y.vcf -o Illumina2207_Y.vcf

# 查看bam文件
samtools view 023-0000-2748.chrY.bam | less -S

# 查看内存
top
q

# 寻找当前目录及子目录下是否有以chrY.bam.bai为后缀的文件
find . -type f -name "*.chrY.bam.bai"


# 使用root
su
输入密码
# 使用root进入目标目录，然后修改当前目标目录的权限
chown -R liuyunhui:liuyunhui ./*

chown -R zhiyongwang:zhiyongwang ./*

# 创立软连接来进行操作，-s表示软连接，给定绝对路径后可以在任何位置执行
ln -s /path/to/A目录 /path/to/B目录/A目录的软链接名 
ln -s /mnt/ssd/6Y_dataset/4_m7+F/F-Y27277 /home/liuyunhui/F-Y27277/F-Y27277_link
ln -s /home/liuyunhui/10K_925_1KG_HGDP_SGDP/1_vcf_fasta/all_4014/haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.indv.AC0.tree /home/liuyunhui/10K_925_1KG_HGDP_SGDP/aDNA_placement/all_4014/

# 移动含有list2中特定名字的文件到相应目录
while IFS= read -r filename; do
    mkdir -p "$filename"
    mv "hc.haplo.${filename}.gvcf.gz.tbi" "$filename/"
done < list2

# 查看bam文件中是否有某个字符
samtools view your_file.bam | grep -w "Y"


# 进入后台操作
tmux
退出 先ctrl+b d

# 删除所有vim内容
ggdG
或者%d_


# 计算当前目录中文件个数
ls -1 hc.haplo* | wc -l

# 列出当前目录与子目录下所有以.gvcf.gz为后缀的文件，并计算个数
find . -name "*.gvcf.gz" | wc -l
# 计算当前目录文件夹的个数
find . -type d | wc -l


# 放后台tmux
tmux ls
tmux attach -t my_session
tmux kill-session -t my_session

# 查看vcf.gz文件
bcftools view haplo.mult.hc.gall.08.snps.noindels.nomultiallele.awk.het0.15.GQ30.AD2.missing0.05.vcf.gz | less -S

# 查看vcf文件位点数
grep -v '^#' Illumina2636_Y.vcf | wc -l


##Xshell使用主题Xterm，颜色分明
#1文件夹没有颜色的，在末端加入这两个
vim ~/.bash_profile 
source ~/.bashrc
保存退出
source ~/.bash_profile 

vim ~/.profile
在末端加入
source ~/.bashrc
保存退出
source ~/.profile
#2进入服务器过后
vim ~/.bashrc
#如果出现了不同以往的界面，就d一下
d
#如果已有以下，就不需要再复制
export PATH=/home/zhiyongwang/.aspera/cli/bin:/home/bin/:/home/guanglinhe/biosoftware/AdmixTools/bin/:/home/anaconda3/include/:/usr/include/:/usr/share/R/include/:/home/biosoftware/OpenBLAS/:/home/anaconda3/bin/:/home/bin/:/root/bin/:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/usr/games:/usr/local/games:/snap/bin
Esc ：q
#再source一下，文件就会有颜色
source ~/.bashrc
#3以后进入服务器只需要
source ~/.bashrc






1从23对染色体中提取出Y染色体
##方法1
#压缩vcf文件
bgzip -c Illumina4796.vcf > Illumina4796.vcf.gz
#建立索引
tabix -p vcf Illumina4796.vcf.gz
#提取Y染色体
bcftools view -r 24 Illumina4796.vcf.gz -o Illumina4796_Y.vcf

##方法2
#将vcf文件转换为bed bin fam文件
plink --vcf ${i}.vcf --allow-extra-chr --recode --double-id --out ${i}
#基于bed  bin fam 提取染色体
plink --bfile ${i} --chr 24 --make-bed --out ${i}_Y



2因为有同源片段，所以提出的Y染色体实际上还存在女性，需要过滤出男性样本
##方法1
#已知男性的情况下，创建出一个male.text，把男性的id粘贴进去，不要粘贴ID表头
touch male.txt
vim male.txt
i
右键粘贴
Esc ：wq
#过滤出男性
bcftools view -S Sample_4014.txt haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.vcf -o haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.4014.vcf
##方法2
#根据X染色体纯合度来分男女性，暂时不管


3.1使用hapogrouper分单倍群
#获得样本ID的文件Illumina2636_Y.id_hGrpr2，无表头
bcftools view -h Illumina2636_Y.vcf | tail -n 1 | cut -f10- | perl -npe 's/\t/\n/g' > Illumina2636_Y.id_hGrpr2
#获得单倍群结果文件Illumina2636_Y_hGrpr2.txt
python /home/biosoftware/haploGrouper/hGrpr2.py \
                 -v Illumina2636_Y.vcf \  #这是输入的vcf文件
                 -t /home/biosoftware/haploGrouper/data/treeFileNEW_isogg2019.txt \  #hgrptreefile
                 -l /home/biosoftware/haploGrouper/data/snpFile_b37_isogg2019.txt \  #hgrplocusfile
                 -i Illumina2636_Y.id_hGrpr2 \  #ID的list，没有表头
                 -o Illumina2636_Y_hGrpr2.txt \  #这是输出文件，单倍体群结果和一些得分值
                 -x Illumina2636_Y_allScores_hGrpr2.txt  #verbose file
#仅提取输出文件的ID和单倍群两列
cat  Illumina2636_Y_hGrpr2.txt | awk 'BEGIN{FS=" ";OFS="\t";}{print $1, $2;}' >  Illumina4796_Y_male_allScores_ISOGG2019_hGrpr2top2



3.2或使用LineageTracker已过滤的Y染色体vcf来分单倍群（不准确，慎用）
#先激活环境，才能使用LineageTracker
conda activate tmp_123
#分单倍群，注意在vcf所在路径中使用才行
LineageTracker classify -b 37 --vcf Illumina4796_Y.vcf --chip -o Illumina4796_Y_haplogroup 


4通过hg和indpop做PCA
#基于单倍群频率做PCA
conda activate tmp_123
for x in {1..10}; do
LineageTracker cluster --hg Illumina_2149_Yhg --method pca --level ${x} --freq -p Illumina_2149_Yind -o 2149Y_pca_${x}
LineageTracker cluster --hg Illumina_2149_Yhg --method mds --level ${x} --freq -p Illumina_2149_Yind -o 2149Y_mds_${x}
done
##注意事项
#hg文件和indpop文件的ID必须一一对应，否则会出现header或者int错误，无法跑出结果
#在整理excel文件时：
#用vlook函数查找两个表的同一内容的对应部分
#用Exact函数检查ID是否对应
#用Countif函数计算数量
#无论使用了什么公式，记得粘贴为值保存，否则保存内容为公式
#筛选时如果使用delete会保留空格行，导致筛选中断于空格处，从而筛选不完全
#只删除内容应当使用delete，需要删除内容所对应的行就应使用删除行



5通过Lineagetracker得到的PCA矩阵在R中进行美化
#下载好Python和R(R和Rstudio)
#建立一个文件夹，放置四个文件：群体-语系分类的poplist文本文件，PCA矩阵，R包脚本，Python包脚本
#先点击Py脚本，自动读取；再点击R脚本，进入Rstudio
#需要修改的位置：读取文档csv、斜杠、矩阵文件路径、矩阵文件名和后缀；表头顺序11234
#run了过后，可以自定义颜色、字体大小及分布等

待解决问题
#分南北，筛掉10以下，合并贵州未识别人群后再跑一次PCA及用R包进行美化
#单倍群频率做PCA具体原理？level的具体含义？
#跑单倍群时的参数设置？
#Spss画PCA？
#另一种方法提取男性个体（是利用X染色体的纯合度，其实暂时用不上）





6进行AMOVA分析。需要输入格式为Arp文件，所以需要转换，有多种方法可以实现
6.1.1首先需要将vcf文件转换成Arp文件，可以vcf-fasta，然后在Dnasp中实现fasta转Arp，注意这种方式得到的Arp会简化单倍群个数和序列长度
##优点是得到Arp文件相对更快，缺点是需要手动点分组（把fasta序列加上ID会方便很多）
# 将vcf转成ped，map文件
plink --vcf Illumina2636_Y.vcf --recode compound-genotypes --double-id  --out Illumina2636_Y_vcf_recode
# 将二倍体的ped文件转换为单倍体fasta
cat Illumina2636_Y_vcf_recode.ped | cut -d' ' -f1,7- | perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g" | perl -npe "s/ /\t/;s/ //g" | perl -npe "s/\t/\n/" > Illumina2636_Y_vcf_recode.fasta
#然后可以用生成的fasta文件去Dnasp里转成Arp，然后进行Amova（这种方式需要分组），以及后续的haplotype inference检验，得到的结果可以用于手动准备network的.nex文件。Dnasp同时会生成一个.hap文件，包含简化的单倍群代表的序列信息以供查询。
#或者也可以用fastatoArp脚本直接生成Arp，然后去跑Arlequin中跑AMOVA。


6.1.2也可以直接将vcf转成Arp，需要vcf2ArlequinDiploid.py脚本
##原本以为使用vcf2ArlequinDiploid数据要先从二倍体转成单倍体，但实际上该软件可以直接转单倍体
##population.txt是分组文件
#去掉第5列中的X，转换成.并且输出一个新文件，没有改变原文件
awk 'BEGIN{FS=OFS="\t"} $5=="X"{$5="."}1' Illumina2636_Y.vcf > Illumina2636_Y_modified.vcf
#激活python环境
conda activate py-popgen
#现在实行vcf转Arp
python /home/liuyunhui/VCFtoArp/vcf2ArlequinDiploid.py --vcf Illumina2636_Y_modified.vcf --popFile population.txt --splitContigs
##假如要转单倍体，则执行以下操作
#把二倍体转换为单倍体
cat Illumina2636_Y.vcf |sed 's/0[\/\|]0/0/g;s/1[\/\|]1/1/g;s/.[\/\|]././g' > Illumina2636_Y_haplo.vcf
#去掉第5列中的X，转换成.并且输出一个新文件，没有改变原文件
awk 'BEGIN{FS=OFS="\t"} $5=="X"{$5="."}1' Illumina2636_Y_haplo.vcf > Illumina2636_Y_haplo_modified.vcf
#激活python环境
conda activate py-popgen
#现在实行vcf转Arp
python /home/liuyunhui/VCFtoArp/vcf2ArlequinDiploid.py --vcf Illumina2636_Y_haplo_modified.vcf --popFile population.txt --splitContigs


7画Network图
7.1方法一是使用Dnasp
#用生成的fasta文件去Dnasp里转成Arp，然后进行Amova，以及后续的haplotype inference等检验，得到的结果可以用于手动准备network的.nex文件，然后导入Popart即可自定义
#缺点是相对麻烦，需要手动准备文件，容易出错；优点是计算很快。

7.2方法二是直接在服务器中准备好vcf转nexus的文件
#将vcf转化为ped map（注意要排除亲缘关系样本，但民族_地区少的样本不排除，因为是依据单倍群来划分的)
plink --vcf Illumina2636_Y.vcf --recode compound-genotypes --double-id  --out Illumina2636_Y_vcf_recode
#ped map转换为bed bim fam
plink --file Illumina2636_Y_vcf_recode --make-bed --out Illumina2636_Y_vcf_recode
#连接单倍群结果和样本名称（注意单倍群文件必须要表头ID和Haplogroup），并将二倍体的ped文件转换为单倍体fasta
#haplogroup_result文件是自己的单倍群结果文件
paste -d' '  <(tail --lines=+2  haplogroup_result) <(cat Illumina2636_Y_vcf_recode.ped |cut -d' ' -f3-) |perl -npe "s/\t/_/"|cut -d' ' -f1,6-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g"|perl -npe  "s/ /\t/;s/ //g;"|perl -npe "s/.*\t\?+$//"|grep -v "^$"|perl -npe "s/\t/\n/">Illumina2636_Y_vcf_recode.fasta
#将fasta文件转换为NEXUS文件(含有序列信息)
python /home/biosoftware/vcf2phylip/fasta_nexus_converter/fasta_to_nexus/Main.py Illumina2636_Y_vcf_recode.fasta
mv example.nex Illumina2636_Y.nexus  
#手动建立一个indpopnew分组文件，注意没有表头，文件中只有序列ID和分组列，按照需求进行分组（语系，地理等）
#把原来的样本ID与单倍群名字连接起来的新的ID，例如Li_Hainan4变成Li_Hainan4_0lala2ala，这是为了方便后面分析显示Label。生成文件是Illumina2636_Y_Haplo_popALL
paste -d' '  <(tail --lines=+2  haplogroup_result) <(cat indpopnew |cut -d' ' -f1-) > Illumina2636_Y.Traits
cat  Illumina2636_Y.Traits | awk 'BEGIN{FS=" ";OFS="\t";}{print $1"_"$2, $4;}' >  Illumina2636_Y_Haplo_popOld
sed 's/[\t ]\+/ /g' Illumina2636_Y_Haplo_popOld > Illumina2636_Y_Haplo_popALL
#删除中间文件Illumina2636_Y_Haplo_popOld，因为它的内容已经被转存到了Illumina2636_Y_Haplo_popALL中。
rm Illumina2636_Y_Haplo_popOld
#生成含有trait信息的matrix文件（含有每个样本属于哪个分组特征的信息）
cat Illumina2636_Y_Haplo_popALL |perl -npe "s/^(.*? .*?_.*?)_.*/\1/" > Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1
cat Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1|perl -npe "s/ +/\t/g;"|cut -f2|sort |uniq|perl -npe "s/\n/,/"|perl -npe "s/$/\n/;s/^/,/" >tmp_pop.txt; cat <(cat tmp_pop.txt |perl -npe "s/^,//;s/,$//") <(cat Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1|perl -npe "s/ +/\t/g"|cut -f1,2|while read sample pop;do cat tmp_pop.txt|perl -npe "s/,$pop,/,#,/"|perl -npe "s/[^#,\n]+/0/g;s/#/1/;s/^,/$sample\t/;s/,$//" ;done) > Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1.Traits
trait_num=`head -n 1 Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1.Traits|perl -npe "s/,/\n/g"|wc -l `;trait_label=`head -n 1 Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1.Traits|perl -npe "s/,/, /g"`;matrix_value=`cat Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1.Traits|tail --lines=+2`;cat /home/biosoftware/ppgv1/popart/pop_Trait_template |perl -npe "s/trait_label/$trait_label/;s/matrix_value/$matrix_value/;s/trait_num/$trait_num/"  > Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1.Traits.Matrix

#将含有序列相关信息的nexus文件和含有trait的matrix文件合并成一个用于Popart画network的输入文件.nexus
cat Illumina2636_Y.nexus Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1.Traits.Matrix > Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1.Traits.Matrix.nexus
#现在把生成的.nexus文件导入Popart即可，可选择不同的算法进行network作图，形状有细微的差别
-（下划线内是关于生成matrix文件的这段代码的详细注释，不感兴趣可以忽略）-----------------------------------------------------------------------
# 使用Perl正则表达式处理Illumina2636_Y_Haplo_popALL文件，删除每行最后的下划线及其后的内容，保留前面部分。
cat Illumina2636_Y_Haplo_popALL | perl -npe "s/^(.*? .*?_.*?)_.*/\1/" > Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1
# 替换文件中的空格为制表符，提取第二列（人口列），排序并去重复，然后将结果转换为以逗号分隔的行。
cat Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1 | perl -npe "s/ +/\t/g;" | cut -f2 | sort | uniq | perl -npe "s/\n/,/" | perl -npe "s/$/\n/;s/^/,/" > tmp_pop.txt
# 创建特征矩阵文件，首先移除临时人口文件的首尾逗号，然后对于每个样本和人口组合，将对应人口标记为1，其他为0。
cat <(cat tmp_pop.txt | perl -npe "s/^,//;s/,$//") \
<(cat Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1 | perl -npe "s/ +/\t/g" | cut -f1,2 | \
while read sample pop; do cat tmp_pop.txt | perl -npe "s/,$pop,/,#,/" | perl -npe "s/[^#,\n]+/0/g;s/#/1/;s/^,/$sample\t/;s/,$//" ; done) \
> Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1.Traits
# 计算特征数量和生成特征标签。
trait_num=$(head -n 1 Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1.Traits | perl -npe "s/,/\n/g" | wc -l)
trait_label=$(head -n 1 Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1.Traits | perl -npe "s/,/, /g")
# 提取特征矩阵值。
matrix_value=$(cat Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1.Traits | tail --lines=+2)
# 使用Perl正则表达式将特征标签和特征矩阵值插入到popart软件的特征矩阵模板中，创建最终的特征矩阵文件。
cat /home/biosoftware/ppgv1/popart/pop_Trait_template | perl -npe "s/trait_label/$trait_label/;s/matrix_value/$matrix_value/;s/trait_num/$trait_num/" > Illumina2636_Y_vcf_recode_ind_Haplo_pop_Leve1.Traits.Matrix
-（下划线内是关于生成matrix文件的这段代码的详细注释，不感兴趣可以忽略）-----------------------------------------------------------------------


7.3方法三是用已经生成的fasta通过一个py脚本实现fasta转nex



8.建立似然树
# 超算使用fasttree

#!/bin/bash
#SBATCH -p normal
#SBATCH -J FastTree
#SBATCH --time 2000:00:00
#SBATCH -n 1
#SBATCH -o 10k-1kg-HGDP-925-SGDP.FastTree.log
#SBATCH -e err_FastTree.log
/public/home/heguanglin/08.fengyuhang/software/FastTree haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.4014.fasta > 1KG.HGDP.SGDP.925.10k.4014.nwk


#指定模型
fasttree -nt -gtr  supergene.fa   >  fasttree.nwk


# 超算使用Raxml
#!/bin/bash
#BATCH -p normal
#SBATCH -J tree
#SBATCH --time 480:00:00
#SBATCH -N 1
#SBATCH -n 32
#SBATCH -o n.04.out.log
#SBATCH -e n.o4e.log
/public/home/heguanglin/miniforge3/bin/raxml-ng --msa haplo.mult.hc.gall.all.snps.noindels.awk.het0.15.GQ30.AD2.new1512.missing0.05.Mm2.AC0.indmissing0.1.fasta --model GTR+G --prefix filer4_1_GTRCAT --all --bs-trees 200 --seed 123456 --threads 32


# 旧服务器使用Raxml
/home/liuyunhui/Software/Raxml-ng/raxml-ng --msa haplo.mult.hc.gall.all.snps.noindels.awk.het0.15.GQ30.AD2.new1507.missing0.05.Mm2.AC0.indmissing0.1.fasta --model GTR+G --prefix 2M_Raxml --all --bs-trees 200 --seed 123456 --threads 32
