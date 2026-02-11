
#run analysis focused on the Y-chromosome
#formal analysis for Y-chromosoaml Lineages
#plink --file China1028_male_chrY_Filter_chrY --exclude rs780664173 --make-bed --out China1028_male_chrY_Filter  ## 利用plink exclude选项剔除位点
#
plink --bfile Six6pops322inds --noweb --keep Six6pops322inds --recode --make-bed --out China1028_male_chrY_Filter
#Plink, cextract male samples
plink --bfile pop288 --filter-males --make-bed --out China1028_male_chrY_Filter

mv China1028_male_chrY_Filter.fam China1028_male_chrY_Filter.famnew
cat China1028_male_chrY_Filter.famnew | awk 'BEGIN{FS=" ";OFS="\t";}{print $1,$1"_"$2,$3,$4,$5,$6;}' > China1028_male_chrY_Filter.fam
cat China1028_male_chrY_Filter.fam | awk 'BEGIN{FS=" ";OFS="\t";}{print $2,$1;}' > indpop
sed -i "1iSampleID\tPopulation" indpop






######sexdetermination
plink --bfile Six6pops322inds --check-sex 
paste <(cat Six6pops322inds.fam) <( cat plink.sexcheck|perl -npe "s/^ +//;s/ +/\t/g"|cut -f4|tail --lines=+2) |perl -npe "s/\d (\d)\t(\d)$/\2 \1/" > Six6pops322inds.famnew 

mv Six6pops322inds.famnew  Six6pops322inds.fam

plink --bfile China1028_male_chrY_Filter_recode --filter-males --make-bed --out China1028_male_chrY_Filter
plink --bfile Six6pops322inds_male --chr 24 --make-bed --out Six6pops322inds_male_chrY
plink --bfile Six6pops322inds_male_chrY --geno 0.1 --mind 0.1 --make-bed --out China1028_male_chrY_Filter 

######Eaxtract one chromosome提取Y
#vcftools --vcf China1028_male_chrY_Filter.vcf --chr 24 --recode --recode-INFO-all --stdout > China1028_male_chrY_Filter.vcf
#plink --bfile China1028_male_chrY_Filter --chr 24 --make-bed --out China1028_male_chrY_Filter

cat China1028_male_chrY_Filter.fam | awk 'BEGIN{FS=" ";OFS="\t";}{print $2,$1;}' > indpop
sed -i "1iSampleID\tPopulation" indpop

#plink --bfile China1028_male_chrY_Filter_chrY --mind 0.1 --make-bed --out China1028_male_chrY_Filter

plink --bfile China1028_male_chrY_Filter --recode vcf-iid --out China1028_male_chrY_Filter_recode 

#######haplotype classfication using LineageTracker
LineageTracker classify -b 38 --vcf China1028_male_chrY_Filter.vcf --chip --mut-info  -o China1028_male_chrY_Filter_mutinfo


######haplogroup distribution
#genarate vcf files for every ethnic groups
#bcftools view -h  China1028_male_chrY_Filter.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g"|sort |cut -d'_' -f1|uniq |while read eth;do bcftools view -S <(bcftools view -h  China1028_male_chrY_Filter.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g"|grep "${eth}_") China1028_male_chrY_Filter.vcf >China1028_male_chrY_Filter.vcf
######haplotype classfication
LineageTracker classify -b 38 --vcf China1028_male_chrY_Filter.vcf --chip --mut-info -o China1028_male_chrY_Filter
LineageTracker classify -b 38 --vcf China1028_male_chrY_Filter.vcf --chip  -o China1028_male_chrY_Filter
######convert vcf to bped map files
plink --vcf China1028_male_chrY_Filter.vcf --recode compound-genotypes --double-id  --out China1028_male_chrY_Filter_recode
plink --file China1028_male_chrY_Filter_recode --make-bed --out China1028_male_chrY_Filter


#Genarate fasta files for phylo
#cat China1028_male_chrY_Filter_recode.ped|cut -d' ' -f1,7-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ \?/g"|perl -npe "s/ /\t/;s/ //g"|perl -npe "s/\t/\n/" > China1028_male_chrY_Filter_recode.fasta
cat China1028_male_chrY_Filter_recode.ped|cut -d' ' -f1,7-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g"|perl -npe "s/ /\t/;s/ //g"|perl -npe "s/\t/\n/" > China1028_male_chrY_Filter_recode.fasta


#python vcf2fasta.py -v {eth}_China1028_male_chrY_Filter.vcf -f /home/reference/human_g1k_v37.fasta -o {eth}_China1028_male_chrY_Filter.fasta
#Generate fasta file for BEAST analysis using LineageTracker label
paste -d' '  <(tail --lines=+2  Six6pops322inds_male_chrY_changeHaplogroup.hg) <(cat China1028_male_chrY_Filter_recode.ped |cut -d' ' -f3-) |perl -npe "s/\t/_/"|cut -d' ' -f1,6-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g"|perl -npe  "s/ /\t/;s/ //g;"|perl -npe "s/.*\t\?+$//"|grep -v "^$"|perl -npe "s/\t/\n/"> China1028_male_chrY_Filter_Beast_LineageTracker.fasta


#haplotypels classfication using haploGrouper
##running on a single individual to assign Y-chromosome haplogroup using ISOGG 2019 files
#papraper id files
#cat China1028_male_chrY_Filter.fam | awk 'BEGIN{FS=" ";OFS="\t";}{print $2;}' > China1028_male_chrY_Filter.id_hGrpr2
#generate the -i individual files
bcftools view -h   China1028_male_chrY_Filter.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g" >   China1028_male_chrY_Filter.id_hGrpr2
python /home/biosoftware/haploGrouper/hGrpr2.py \
                 -v China1028_male_chrY_Filter.vcf \
                 -t /home/biosoftware/haploGrouper/data/treeFileNEW_isogg2019.txt \
                 -l /home/biosoftware/haploGrouper/data/snpFile_b38_isogg2019.txt \
                 -i China1028_male_chrY_Filter.id_hGrpr2 \
                 -o China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2.txt \
                 -x China1028_male_chrY_Filter.vcf_y_hg_allScores_ISOGG2019_hGrpr2.txt
#Eastract the ind and haplogroup classfication files
cat  China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2.txt | awk 'BEGIN{FS=" ";OFS="\t";}{print $1, $2;}' >  China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2

#Generate fasta file for BEAST analysis using LineageTracker label
paste -d' '  <(tail --lines=+2  China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2) <(cat China1028_male_chrY_Filter_recode.ped |cut -d' ' -f3-) |perl -npe "s/\t/_/"|cut -d' ' -f1,6-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g"|perl -npe  "s/ /\t/;s/ //g;"|perl -npe "s/.*\t\?+$//"|grep -v "^$"|perl -npe "s/\t/\n/"> China1028_male_chrY_Filter_Beast_haploGrouper.fasta


#Generate phynogeny tree using LineageTracker
LineageTracker phylo --hg China1028_male_chrY_Filter.hapresult.hg --seq China1028_male_chrY_Filter_recode.fasta --seq-format fasta -p indpop -o China1028_male_chrY_Filter_phylo


LineageTracker phylo --hg China1028_male_chrY_Filter_mutinfo.hapresult.hg --seq China1028_male_chrY_Filter_recode.fasta --seq-format fasta -o China1028_male_chrY_Filter_phylo


LineageTracker phylo --hg Allmerge_format.hapresult.hg --seq Allmerge_format_SNP_recode.fasta --seq-format fasta -o 111

######haplogroup distribution
#genarate vcf files for every ethnic groups
bcftools view -h  China1028_male_chrY_Filter.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g"|sort |cut -d'_' -f1|uniq |while read eth;do bcftools view -S <(bcftools view -h  China1028_male_chrY_Filter.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g"|grep "${eth}_") China1028_male_chrY_Filter.vcf >${eth}_China1028_male_chrY_Filter.vcf
######haplotype classfication
LineageTracker classify -b 38 --vcf ${eth}_China1028_male_chrY_Filter.vcf --chip --mut-info -o ${eth}_China1028_male_chrY_Filter

######convert vcf to bped map files
plink --vcf ${eth}_China1028_male_chrY_Filter.vcf --recode compound-genotypes --double-id  --out ${eth}_China1028_male_chrY_Filter_recode



#Genarate fasta files for phylo
cat ${eth}_China1028_male_chrY_Filter_recode.ped|cut -d' ' -f1,7-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g"|perl -npe "s/ /\t/;s/ //g"|perl -npe "s/\t/\n/" > ${eth}_China1028_male_chrY_Filter_recode.fasta

#python vcf2fasta.py -v {eth}_China1028_male_chrY_Filter.vcf -f /home/reference/human_g1k_v37.fasta -o {eth}_China1028_male_chrY_Filter.fasta
#Generate fasta file for BEAST analysis using LineageTracker label
paste -d' '  <(tail --lines=+2  ${eth}_China1028_male_chrY_Filter.hapresult.hg) <(cat ${eth}_China1028_male_chrY_Filter_recode.ped |cut -d' ' -f3-) |perl -npe "s/\t/_/"|cut -d' ' -f1,6-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g"|perl -npe  "s/ /\t/;s/ //g;"|perl -npe "s/.*\t\?+$//"|grep -v "^$"|perl -npe "s/\t/\n/">${eth}__China1028_male_chrY_Filter_Beast_LineageTracker.fasta

#haplotype classfication using haploGrouper
##running on a single individual to assign Y-chromosome haplogroup using ISOGG 2019 files
#papraper id files
#cat China1028_male_chrY_Filter.fam | awk 'BEGIN{FS=" ";OFS="\t";}{print $2;}' > China1028_male_chrY_Filter.id_hGrpr2
#generate the -i individual files
bcftools view -h   ${eth}_China1028_male_chrY_Filter.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g" >   ${eth}_China1028_male_chrY_Filter.id_hGrpr2
python /home/biosoftware/haploGrouper/hGrpr2.py \
                 -v ${eth}_China1028_male_chrY_Filter.vcf \
                 -t /home/biosoftware/haploGrouper/data/treeFileNEW_isogg2019.txt \
                 -l /home/biosoftware/haploGrouper/data/snpFile_b38_isogg2019.txt \
                 -i ${eth}_China1028_male_chrY_Filter.id_hGrpr2 \
                 -o ${eth}_China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2.txt \
                 -x ${eth}_China1028_male_chrY_Filter.vcf_y_hg_allScores_ISOGG2019_hGrpr2.txt
#Eastract the ind and haplogroup classfication files
cat  ${eth}_China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2.txt | awk 'BEGIN{FS=" ";OFS="\t";}{print $1, $2;}' >  ${eth}_China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2

#Generate fasta file for BEAST analysis using LineageTracker label
paste -d' '  <(tail --lines=+2  ${eth}_China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2) <(cat ${eth}_China1028_male_chrY_Filter_recode.ped |cut -d' ' -f3-) |perl -npe "s/\t/_/"|cut -d' ' -f1,6-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g"|perl -npe  "s/ /\t/;s/ //g;"|perl -npe "s/.*\t\?+$//"|grep -v "^$"|perl -npe "s/\t/\n/">${eth}__China1028_male_chrY_Filter_Beast_haploGrouper.fasta
#Generate phynogeny tree using LineageTracker
LineageTracker phylo --hg ${eth}_China1028_male_chrY_Filter.hapresult.hg --seq ${eth}_China1028_male_chrY_Filter_recode.fasta --seq-format fasta -p indpop -o ${eth}_China1028_male_chrY_Filter_phylo;done




sed -i '1d' Mongolian_China1028_male_chrY_Filter.hapresult.hg
len=5;cat Mongolian_China1028_male_chrY_Filter.hapresult.hg|perl -npe "s/$/\t$len/"|perl -F'\t' -alne '$F[1]=~s/(.{$F[2]}).*/\1/;print "$F[0]\t$F[1]";'> Mongolian_China1028_male_chrY_Filter.hapresultNEW.hg
sed -i "1iSampleID\tHaplogroup" Mongolian_China1028_male_chrY_Filter.hapresultNEW.hg

LineageTracker phylo --hg Mongolian_China1028_male_chrY_Filter.hapresultNEW.hg --seq Mongolian_China1028_male_chrY_Filter_recode.fasta --seq-format fasta  -o Mongolian_China1028_male_chrY_Filter_phylo






#Generate NEXUS files China1028_male_chrY_Filter_Beast_haploGrouper.fasta
python /home/biosoftware/vcf2phylip/fasta_nexus_converter/fasta_to_nexus/Main.py China1028_male_chrY_Filter_Beast_haploGrouper.fasta 
mv example.nex China1028_male_chrY_Filter_Beast_haploGrouper.nexus

python /home/biosoftware/vcf2phylip/fasta_nexus_converter/fasta_to_nexus/Main.py China1028_male_chrY_Filter_Beast_LineageTracker.fasta 
mv example.nex China1028_male_chrY_Filter_Beast_LineageTracker.nexus


#Generate ind_haplogroup population file, #注意空格飞Tab分割
cat China1028_male_chrY_Filter.fam | awk 'BEGIN{FS=" ";OFS="\t";}{print $2,$1;}' > indpopnew
paste -d' '  <(tail --lines=+2  Six6pops322inds_male_chrY_changeHaplogroup.hg) <(cat indpopnew |cut -d' ' -f1-) > China1028_male_chrY_Filter_Beast_LineageTracker.Traits
cat  China1028_male_chrY_Filter_Beast_LineageTracker.Traits | awk 'BEGIN{FS=" ";OFS="\t";}{print $1"_"$2, $4;}' >  China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_popOld
sed 's/[\t ]\+/ /g' China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_popOld > China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop
rm China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_popOld

##haploGrouper
cat China1028_male_chrY_Filter.fam | awk 'BEGIN{FS=" ";OFS="\t";}{print $2,$1;}' > indpopnew
paste -d' '  <(tail --lines=+2  China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2) <(cat indpopnew |cut -d' ' -f1-) > China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2.Traits
cat  China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2.Traits | awk 'BEGIN{FS=" ";OFS="\t";}{print $1"_"$2, $4;}' >  China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2_ind_Haplo_popOld
sed 's/[\t ]\+/ /g' China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2_ind_Haplo_popOld > China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2_ind_Haplo_popALL
rm China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2_ind_Haplo_popOld


#Generated ind pop in different level
cat China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop |perl -npe "s/^(.*? .*?_.*?)_.*/\1/" > China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1
cat China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop |perl -npe "s/^(.*? .*?)_.*/\1/" > China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1
#
cat China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2_ind_Haplo_popALL |perl -npe "s/^(.*? .*?)_.*/\1/" > China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1
cat China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2_ind_Haplo_popALL |perl -npe "s/^(.*? .*?_.*?)_.*/\1/" > China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1







#Generate traits ind_Trats matrix
cat China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1|perl -npe "s/ +/\t/g;"|cut -f2|sort |uniq|perl -npe "s/\n/,/"|perl -npe "s/$/\n/;s/^/,/" >tmp_pop.txt; cat <(cat tmp_pop.txt |perl -npe "s/^,//;s/,$//") <(cat China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1|perl -npe "s/ +/\t/g"|cut -f1,2|while read sample pop;do cat tmp_pop.txt|perl -npe "s/,$pop,/,#,/"|perl -npe "s/[^#,\n]+/0/g;s/#/1/;s/^,/$sample\t/;s/,$//" ;done) > China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1.Traits

#generated the Traits template
trait_num=`head -n 1 China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1.Traits|perl -npe "s/,/\n/g"|wc -l `;trait_label=`head -n 1 China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1.Traits|perl -npe "s/,/, /g"`;matrix_value=`cat China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1.Traits|tail --lines=+2`;cat /home/biosoftware/ppgv1/popart/pop_Trait_template |perl -npe "s/trait_label/$trait_label/;s/matrix_value/$matrix_value/;s/trait_num/$trait_num/"  > China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1.Traits.Matrix

#Generated the final version for popArt analysis
cat China1028_male_chrY_Filter_Beast_haploGrouper.nexus China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1.Traits.Matrix > China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1.Traits.Matrix.nexus



















cat China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1|perl -npe "s/ +/\t/g;"|cut -f2|sort |uniq|perl -npe "s/\n/,/"|perl -npe "s/$/\n/;s/^/,/" >tmp_pop.txt; cat <(cat tmp_pop.txt |perl -npe "s/^,//;s/,$//") <(cat China1028_male_chrY_Filter_Beast_LineageTracker_ind_Haplo_pop_Leve1|perl -npe "s/ +/\t/g"|cut -f1,2|while read sample pop;do cat tmp_pop.txt|perl -npe "s/,$pop,/,#,/"|perl -npe "s/[^#,\n]+/0/g;s/#/1/;s/^,/$sample\t/;s/,$//" ;done)










paste -d' '  <(tail --lines=+2  China1028_male_chrY_Filter.vcf_y_hg_ISOGG2019_hGrpr2top2) <(cat indpopnew |cut -d' ' -f1-) >China1028_male_chrY_Filter_Beast_haploGrouper.Traits
cat  China1028_male_chrY_Filter_Beast_haploGrouper.Traits | awk 'BEGIN{FS=" ";OFS="\t";}{print $1_$2, $4;}' >  China1028_male_chrY_Filter_Beast_haploGrouper_pop.Traits










python /home/biosoftware/vcf2phylip/fasta_nexus_converter/fasta_to_nexus/Main.py China1028_male_chrY_Filter_Beast_haploGrouper.fasta 
mv example.nex China1028_male_chrY_Filter_Beast_haploGrouper.nexus

python /home/biosoftware/vcf2phylip/fasta_nexus_converter/fasta_to_nexus/Main.py China1028_male_chrY_Filter_Beast_LineageTracker.fasta 
mv example.nex China1028_male_chrY_Filter_Beast_LineageTracker.nexus







cp China1028_male_chrY_Filter.vcf China1028_male_chrY_Filter_LineageTracker.vcf

vcf2phylip.py --input China1028_male_chrY_Filter.vcf --fasta --nexus --nexus-binary

cp China1028_male_chrY_Filter.vcf China1028_male_chrY_Filter_haploGrouper.vcf

cp China1028_male_chrY_Filter.vcf China1028_male_chrY_Filter_yhaplo.vcf



#Generate phynogeny tree using LineageTracker
LineageTracker phylo --hg China1028_male_chrY_Filter.hapresult.hg --seq China1028_male_chrY_Filter_recode.fasta --seq-format fasta -p indpop -o China1028_male_chrY_Filter_phylo


;done


