# 从vcf文件分单倍群，并转换成带单倍群名字的fasta文件

#!/bin/bash
name=haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.4014  # 将文件名替换为自己的vcf文件名，无.vcf后缀
bgzip -c  -d $name.vcf.gz >$name.vcf  # 如果输入vcf文件，则不需要解压的这一步
plink --vcf $name.vcf --recode compound-genotypes --double-id  --out $name  
bcftools view -h $name.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g" > $name.list  
#-t和 -l参数后为haploGrouper软件自带文件，不用管
python /home/biosoftware/haploGrouper/hGrpr2.py \
                 -v $name.vcf  \
                 -t /home/biosoftware/haploGrouper/data/treeFileNEW_isogg2019.txt \
                 -l /home/biosoftware/haploGrouper/data/snpFile_b37_isogg2019.txt \
                 -i $name.list \
                 -o $name.list.haploGrouper \
                 -x $name.list.haploGrouper1

awk '{print $1 "\t" $2}' $name.list.haploGrouper >$name.list.haploGrouper2
paste -d' '  <(tail --lines=+2  $name.list.haploGrouper2) <(cat $name.ped |cut -d' ' -f3-) |perl -npe "s/\t/_/"|cut -d' ' -f1,6-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g"|perl -npe  "s/ /\t/;s/ //g;"|perl -npe "s/.*\t\?+$//"|grep -v "^$"|perl -npe "s/\t/\n/"> $name.fasta



#!/bin/bash
name=output  # 将文件名替换为自己的vcf文件名，无.vcf后缀
plink --vcf output_modified.vcf --recode compound-genotypes --double-id  --out output_modified  
bcftools view -h output_modified.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g" > output_modified.list  
#-t和 -l参数后为haploGrouper软件自带文件，不用管
python /public/home/heguanglin/08.fengyuhang/software/haploGrouper/hGrpr2.py \
       -v output_modified.vcf  \
       -t /public/home/heguanglin/08.fengyuhang/software/haploGrouper/data/treeFileNEW_isogg2019.txt \
       -l /public/home/heguanglin/08.fengyuhang/software/haploGrouper/data/snpFile_b37_isogg2019.txt \
       -i output_modified.list \
       -o output_modified.list.haploGrouper \
       -x output_modifiede.list.haploGrouper1

awk '{print $1 "\t" $2}' $name.list.haploGrouper >$name.list.haploGrouper2
paste -d' '  <(tail --lines=+2  $name.list.haploGrouper2) <(cat $name.ped |cut -d' ' -f3-) |perl -npe "s/\t/_/"|cut -d' ' -f1,6-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g"|perl -npe  "s/ /\t/;s/ //g;"|perl -npe "s/.*\t\?+$//"|grep -v "^$"|perl -npe "s/\t/\n/"> $name.fasta




----代码详细解释----------------------------------------------------------------------------------
# 定义vcf的文件名变量
name=haplo.mult.hc.gall.all.binary.noindel.nolowq.het.missing.nowoman.Mm2.AC0.4014

# 使用bgzip命令解压缩vcf.gz文件，并将输出保存为vcf文件
bgzip -c  -d $name.vcf.gz >$name.vcf

# 使用Plink工具将解压缩后的VCF文件转换为PED（snp基因型信息）和MAP文件（snp的物理位置）
# --vcf 指定输入VCF文件
# --recode compound-genotypes 生成复合基因型格式
# --double-id 在输出文件中生成双重ID
# --out 指定输出文件的前缀
plink --vcf $name.vcf --recode compound-genotypes --double-id  --out $name

# 从VCF文件中提取样本ID列表并保存到$name.list文件中
# 使用bcftools提取VCF文件头部
# 使用tail获取最后一行（样本信息行）
# 使用cut提取第10列及其后的内容（样本ID）
# 使用perl将制表符替换为换行符，每个样本ID占一行
bcftools view -h $name.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g" > $name.list

# 使用Python脚本对样本进行单倍群分析
# -v 指定输入的VCF文件
# -t 指定单倍群树文件
# -l 指定SNP文件
# -i 指定样本ID列表文件
# -o 指定输出的单倍群文件
# -x 指定另一个输出文件
python /public/home/heguanglin/08.fengyuhang/software/haploGrouper/hGrpr2.py \
       -v $name.vcf  \
       -t /public/home/heguanglin/08.fengyuhang/software/haploGrouper/data/treeFileNEW_isogg2019.txt \
       -l /public/home/heguanglin/08.fengyuhang/software/haploGrouper/data/snpFile_b37_isogg2019.txt \
       -i $name.list \
       -o $name.list.haploGrouper \
       -x $name.list.haploGrouper1

# 使用awk提取单倍群文件的前两列并保存到$name.list.haploGrouper2文件中
awk '{print $1 "\t" $2}' $name.list.haploGrouper >$name.list.haploGrouper2


# 将两个文件的内容按行拼接在一起，使用空格作为分隔符
# 从$name.list.haploGrouper2中跳过第一行，取出内容，并与$name.ped文件的第3列及之后的列拼接
paste -d' ' <(tail --lines=+2 $name.list.haploGrouper2) <(cat $name.ped |cut -d' ' -f3-) | \

# 使用Perl脚本将制表符替换为下划线
perl -npe "s/\t/_/" | \

# 提取拼接结果中的第1列和第6列及之后的所有列
cut -d' ' -f1,6- | \

# 在每行的开头添加'>'以适应FASTA格式，将两个连续的碱基对缩短为一个碱基，并将 '00' 替换为 'N'
perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g" | \

# 将空格替换为制表符并删除所有剩余的空格
perl -npe "s/ /\t/;s/ //g;" | \

# 移除行尾的无效字符，包括以制表符和问号结尾的部分
perl -npe "s/.*\t\?+$//" | \

# 删除所有空行
grep -v "^$" | \

# 将制表符替换为换行符，以符合FASTA格式要求
perl -npe "s/\t/\n/" > $name.fasta
