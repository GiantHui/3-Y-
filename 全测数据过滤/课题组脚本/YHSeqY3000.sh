#YHSeqY3000Han5022inds
######激活LineageTracker环境
conda activate tmp_123
sed 's/[\t ]\+/ /g' YHSeqY3000Han5022inds.ped > YHSeqY3000Han5022inds1.ped

sed 's/Han_Shenyang/Han_Liaoning_S/g' Affymetrix10237Merged.ind_2 > Affymetrix10237Merged.ind_3

#ped map 转换成bed bim fam
plink --file YHSeqY3000Han5022inds --make-bed --out YHSeqY3000Han5022inds
#Convert vcf
plink --bfile YHSeqY3000Han5022inds --recode vcf-iid --out YHSeqY3000Han5022inds_vcf 

######拆分MultiAlleles and filter Indels Keep fasta consitency
#bcftools norm -m -indels Allmerge_format.vcf.gz |bcftools view -v snps >YHSeqY3000Han5022inds_vcf_SNP.vcf.gz
#plink --vcf YHSeqY3000Han5022inds_vcf.vcf --recode compound-genotypes   --out YHSeqY3000Han5022inds_vcf_recode
plink --vcf YHSeqY3000Han5022inds_vcf.vcf --allow-extra-chr --recode --double-id --out YHSeqY3000Han5022inds_vcf_recode

#Genarate fasta files for phylo
#cat YHSeqY3000Han5022inds_vcf_recode.ped|cut -d' ' -f1,7-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ \?/g"|perl -npe "s/ /\t/;s/ //g"|perl -npe "s/\t/\n/" > YHSeqY3000Han5022inds_vcf_recode.fasta
cat YHSeqY3000Han5022inds_vcf_recode.ped |cut -d' ' -f1,7-|perl -npe "s/^/>/"|perl -npe "s/ 0/ \?/g;s/ /\n/;s/ //g" > YHSeqY3000Han5022inds_vcf_recode.fasta

#Generated haplogroupinformation
#Generated haplogroupinformation
LineageTracker classify -b 37 --vcf YHSeqY3000Han5022inds_vcf.vcf --chip -o YHSeqY3000Han5022inds_vcf classify -b 37 --vcf YHSeqY3000Han5022inds_vcf.vcf --chip -o YHSeqY3000Han5022inds_vcf

#python vcf2fasta.py -v {eth}_China1028_male_chrY_Filter.vcf -f /home/reference/human_g1k_v37.fasta -o {eth}_China1028_male_chrY_Filter.fasta
#Generate fasta file for BEAST analysis using LineageTracker label
paste -d' '  <(tail --lines=+2  YHSeqY3000Han5022inds_vcf.hapresult.hg) <(cat YHSeqY3000Han5022inds_vcf_recode.ped |cut -d' ' -f3-) |perl -npe "s/\t/_/"|cut -d' ' -f1,6-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ \?/g"|perl -npe  "s/ /\t/;s/ //g;"|perl -npe "s/.*\t\?+$//"|grep -v "^$"|perl -npe "s/\t/\n/">  YHSeqY3000Han5022inds_vcf_Beast.fasta



#haplotypels classfication using haploGrouper
##running on a single individual to assign Y-chromosome haplogroup using ISOGG 2019 files
#papraper id files
#cat YHSeqY3000Han5022inds_vcf.fam | awk 'BEGIN{FS=" ";OFS="\t";}{print $2;}' > YHSeqY3000Han5022inds_vcf.id_hGrpr2
#generate the -i individual files
bcftools view -h   YHSeqY3000Han5022inds_vcf.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g" >   YHSeqY3000Han5022inds_vcf.id_hGrpr2
python /home/biosoftware/haploGrouper/hGrpr2.py \
                 -v YHSeqY3000Han5022inds_vcf.vcf \
                 -t /home/biosoftware/haploGrouper/data/treeFileNEW_isogg2019.txt \
                 -l /home/biosoftware/haploGrouper/data/snpFile_b37_isogg2019.txt \
                 -i YHSeqY3000Han5022inds_vcf.id_hGrpr2 \
                 -o YHSeqY3000Han5022inds_vcf.vcf_y_hg_ISOGG2019_hGrpr2.txt \
                 -x YHSeqY3000Han5022inds_vcf.vcf_y_hg_allScores_ISOGG2019_hGrpr2.txt

#Eastract the ind and haplogroup classfication files
cat  YHSeqY3000Han5022inds_vcf.vcf_y_hg_ISOGG2019_hGrpr2.txt | awk 'BEGIN{FS=" ";OFS="\t";}{print $1, $2;}' >  YHSeqY3000Han5022inds_vcf.vcf_y_hg_ISOGG2019_hGrpr2top2

#注意空值替换为？？？？？？？？？？？？？？？？？？？？？？？？？？？？非常重要\? 
#Generate fasta file for BEAST analysis using LineageTracker label
paste -d' '  <(tail --lines=+2  YHSeqY3000Han5022inds_vcf.vcf_y_hg_ISOGG2019_hGrpr2top2) <(cat YHSeqY3000Han5022inds_vcf_recode.ped |cut -d' ' -f3-) |perl -npe "s/\t/_/"|cut -d' ' -f1,6-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ \?/g"|perl -npe  "s/ /\t/;s/ //g;"|perl -npe "s/.*\t\?+$//"|grep -v "^$"|perl -npe "s/\t/\n/"> YHSeqY3000Han5022inds_vcf_Beast_haploGrouper.fasta

#Generate indpop
cat YHSeqY3000Han5022inds.fam | awk 'BEGIN{FS=" ";OFS="\t";}{print $2,$1;}' > indpop
sed -i "1iSampleID\tPopulation" indpop

#Generate phynogeny tree using LineageTracker
LineageTracker phylo --hg YHSeqY3000Han5022inds_vcf.hapresult.hg --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta --layout rectangular -p indpop -o YHSeqY3000Han5022inds_vcf_phylorectangular

LineageTracker phylo --hg YHSeqY3000Han5022inds_vcf.hapresult.hg --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta --layout circular -p indpop -o YHSeqY3000Han5022inds_vcf_phylocircular

LineageTracker phylo --hg YHSeqY3000Han5022inds_vcf.hapresult.hg --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta -o YHSeqY3000Han5022inds_vcf_phylo



#循环
######haplogroup distribution
#genarate vcf files for every ethnic groups
bcftools view -h  YHSeqY3000Han5022inds_vcf.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g"|sort |cut -d'_' -f1|uniq |while read eth;do bcftools view -S <(bcftools view -h  YHSeqY3000Han5022inds_vcf.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g"|grep "${eth}_") YHSeqY3000Han5022inds_vcf.vcf > ${eth}_YHSeqY3000Han5022inds_vcf.vcf
######haplotype classfication
LineageTracker classify -b 37 --vcf ${eth}_YHSeqY3000Han5022inds_vcf.vcf --chip --mut-info -o ${eth}_YHSeqY3000Han5022inds_vcf

######convert vcf to bped map files
plink --vcf ${eth}_YHSeqY3000Han5022inds_vcf.vcf --recode compound-genotypes --double-id  --out ${eth}_YHSeqY3000Han5022inds_vcf_recode

#Genarate fasta files for phylo
cat ${eth}_YHSeqY3000Han5022inds_vcf_recode.ped|cut -d' ' -f1,7-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ \?/g"|perl -npe "s/ /\t/;s/ //g"|perl -npe "s/\t/\n/" > ${eth}_YHSeqY3000Han5022inds_vcf_recode.fasta

#python vcf2fasta.py -v {eth}_YHSeqY3000Han5022inds_vcf.vcf -f /home/reference/human_g1k_v37.fasta -o {eth}_YHSeqY3000Han5022inds_vcf.fasta
#Generate fasta file for BEAST analysis using LineageTracker label
paste -d' '  <(tail --lines=+2  ${eth}_YHSeqY3000Han5022inds_vcf.hapresult.hg) <(cat ${eth}_YHSeqY3000Han5022inds_vcf_recode.ped |cut -d' ' -f3-) |perl -npe "s/\t/_/"|cut -d' ' -f1,6-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ \?/g"|perl -npe  "s/ /\t/;s/ //g;"|perl -npe "s/.*\t\?+$//"|grep -v "^$"|perl -npe "s/\t/\n/"> ${eth}__YHSeqY3000Han5022inds_vcf_Beast_LineageTracker.fasta

#haplotype classfication using haploGrouper
##running on a single individual to assign Y-chromosome haplogroup using ISOGG 2019 files
#papraper id files
#cat YHSeqY3000Han5022inds_vcf.fam | awk 'BEGIN{FS=" ";OFS="\t";}{print $2;}' > YHSeqY3000Han5022inds_vcf.id_hGrpr2
#generate the -i individual files
bcftools view -h   ${eth}_YHSeqY3000Han5022inds_vcf.vcf |tail -n 1 |cut -f10-|perl -npe "s/\t/\n/g" >   ${eth}_YHSeqY3000Han5022inds_vcf.id_hGrpr2
python /home/biosoftware/haploGrouper/hGrpr2.py \
                 -v ${eth}_YHSeqY3000Han5022inds_vcf.vcf \
                 -t /home/biosoftware/haploGrouper/data/treeFileNEW_isogg2019.txt \
                 -l /home/biosoftware/haploGrouper/data/snpFile_b37_isogg2019.txt \
                 -i ${eth}_YHSeqY3000Han5022inds_vcf.id_hGrpr2 \
                 -o ${eth}_YHSeqY3000Han5022inds_vcf.vcf_y_hg_ISOGG2019_hGrpr2.txt \
                 -x ${eth}_YHSeqY3000Han5022inds_vcf.vcf_y_hg_allScores_ISOGG2019_hGrpr2.txt
#Eastract the ind and haplogroup classfication files
cat  ${eth}_YHSeqY3000Han5022inds_vcf.vcf_y_hg_ISOGG2019_hGrpr2.txt | awk 'BEGIN{FS=" ";OFS="\t";}{print $1, $2;}' >  ${eth}_YHSeqY3000Han5022inds_vcf.vcf_y_hg_ISOGG2019_hGrpr2top2

########空值是N??????????????????????
#Generate fasta file for BEAST analysis using LineageTracker label
paste -d' '  <(tail --lines=+2  ${eth}_YHSeqY3000Han5022inds_vcf.vcf_y_hg_ISOGG2019_hGrpr2top2) <(cat ${eth}_YHSeqY3000Han5022inds_vcf_recode.ped |cut -d' ' -f3-) |perl -npe "s/\t/_/"|cut -d' ' -f1,6-|perl -npe "s/^/>/;s/ ([ATCG]){2}/ \1/g;s/ 00/ N/g"|perl -npe  "s/ /\t/;s/ //g;"|perl -npe "s/.*\t\?+$//"|grep -v "^$"|perl -npe "s/\t/\n/">${eth}__YHSeqY3000Han5022inds_vcf_Beast_haploGrouper.fasta
#Generate phynogeny tree using LineageTracker
LineageTracker phylo --hg ${eth}_YHSeqY3000Han5022inds_vcf.hapresult.hg --seq ${eth}_YHSeqY3000Han5022inds_vcf_recode.fasta --align-method upgma --seq-format fasta --layout circular -p indpop -o ${eth}_YHSeqY3000Han5022inds_vcf_phylo_circular_upgma
LineageTracker phylo --hg ${eth}_YHSeqY3000Han5022inds_vcf.hapresult.hg --seq ${eth}_YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta -p indpop -o ${eth}_YHSeqY3000Han5022inds_vcf_phylo_rectangular;done




plink --bfile YHSeqY3000 --keep samples --make-bed --out test
# --keep 保留样本
# --remove 删除该样本
# --recode 01 t ranspose. 输出pep文件以及转制后的tped文件，基因型用01表示
# ---output-missing-genotype 9 缺失值用9表示
#  --set-missing-var-ids @:# 输出ID，染色体：坐标











#NRY haplogroup Classification
LineageTracker classify -b 37 --vcf YHSeqY3000Han5022inds_vcf.vcf --chip --mut-info -o YHSeqY3000Han5022inds_vcf_mut_info

LineageTracker classify -b 37 --vcf YHSeqY3000Han5022inds_vcf.vcf.gz --chip -o YHSeqY3000Han5022inds_vcf

#Generate phynogeny tree using LineageTracker
LineageTracker phylo --hg YHSeqY3000Han5022inds_vcf.hapresult.hg --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta -o YHSeqY3000Han5022inds_vcf_phylo

#tree with pop
LineageTracker phylo --hg YHSeqY3000Han5022inds_vcf.hapresult.hg --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta -p indpop -o YHSeqY3000Han5022inds_vcf_phylo

#As following example shown, you can calculate haplotype diversity of populations by adding --hd option:
#LineageTracker stat --matrix file.matrix -p indpop --hd # for Y-STR haplotype
LineageTracker stat --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta -p indpop --hd >YHSeqY3000Han5022inds_vcf_recode_haplotype_diversity


##LineageTracker cluster


#LineageTracker classify [OPTIONS] This command will classify NRY haplogroup and construct the lineage of each individual based on the ISOGG NRY tree. VCF or BAM format is supported for NRY haplogroup classification.

4.2.1 NRY Haplogroup Classification 
Y-LineageTracker takes input files in VCF or BAM format for NRY haplogroup classification (see 4.1.1 and 4.1.2). Y-LineageTracker will match all possible mutations referred from the ISOGG NRY tree and choose an optimal track from the most-downstream haplogroup to Y-Adam.

#Usage Examples:
#Start NRY haplogroup classification with VCF file by simple command:

LineageTracker classify -b 37 --vcf file.vcf.gz
#For bam files, you can add --bam options or provide a list of bam files. For example:
                                                         你 你 
LineageTracker classify -b 37 --bam ind1.bam --bam ind2.bam ... --bam ind10.bam
LineageTracker classify -b 37 --bam bam_files.txt
#It is recommended to remove female individuals before classification. If there are female individuals in your input data, you can provide a sample list to specify male individuals to be analyzed:

LineageTracker classify -b 37 --vcf file.vcf.gz -s male_list.txt
#You can also set a value of missing rate to filter female individuals since the missing rate of females is much higher than that of males in Y-chromosome. If you don't know the optimal missing rate value, you can use --filter auto, the program will automatically filter female individuals by missing rate.

LineageTracker classify -b 37 --vcf file.vcf.gz --filter 0.7
LineageTracker classify -b 37 --vcf file.vcf.gz --filter auto
#If you want to know all matched mutations in classification, you can add --mut-info option.

LineageTracker classify -b 37 --vcf file.vcf.gz --mut-info
#If you want to use customized marker file, you can specify -b to Ref and add --ref option.

LineageTracker classify --vcf file.vcf.gz -b Ref --ref ref.txt
#Output files: After haplogroup classification is done, you will get haplogroup classification results of each sample in output file1, which can also be used as an input file in clustering or phylogeny analysis. Output file 1 simply records sample ID and NRY haplogroup of each individual. More detailed information of classification results can be found in output file 2, such as mutations of most-downstream haplogroup and lineage track of each individual. Besides, if --mut-info option is used, you can also get all matched mutations of each sample in output file 3.




#LineageTracker cluster [OPTIONS] Perform the clustering analysis based on NRY haplogroup results to show population structure. Clustering method can be applied by the --method option.

4.2.2 Clustering Analysis
Y-LineageTracker provides clustering analysis to show population structure on the population level. The program will take haplogroup file (see 4.1.4) and population file (see 4.1.7) as input files, then cluster populations by PCA or MDS method and visualize results by the plot.

#Start clustering analysis based on NRY haplogroups by simple command:
LineageTracker cluster --hg YHSeqY3000Han5022inds_vcf.hapresult.hg --method pca --freq -p indpop 
mv Cluster.PCA.fig.pdf Allmerge_format_cluster_pca.pdf

LineageTracker cluster --hg YHSeqY3000Han5022inds_vcf.hapresult.hg --method mds --freq -p indpop 
mv Cluster.MDS.fig.pdf Allmerge_format_cluster_mds.pdf

#The resolution of NRY haplogroups may be different among individuals, and if you want to simplify haplogroups in the relatively same resolution, you can use --level option. For example, the following command will simplify haplogroup O2a1b1a1a1a1f2b to O2a.

LineageTracker cluster --hg YHSeqY3000Han5022inds_vcf.hapresult.hg -p indpop --level 3




#If you want to get the haplogroup frequency of each population, you can add --freq option.
#LineageTracker cluster --hg YHSeqY3000Han5022inds_vcf.hapresult.hg -p indpop --level 3 --freq
for x in {1..5}; do
LineageTracker cluster --hg YHSeqY3000Han5022inds_vcf.hapresult.hg --method pca --level 3 --freq -p indpop 
mv Cluster.ClusterLog.PCA.log YHSeqY3000Han5022inds_vcf_${x}Cluster.ClusterLog.PCA.log
mv Cluster.level.hg  YHSeqY3000Han5022inds_vcf_${x}Cluster.level.hg
mv Cluster.PCA.eigenval.txt  YHSeqY3000Han5022inds_vcf_${x}Cluster.PCA.eigenval.txt
mv Cluster.PCA.eigenvectors.txt  YHSeqY3000Han5022inds_vcf_${x}Cluster.PCA.eigenvectors.txt
mv Cluster.PCA.fig.pdf  YHSeqY3000Han5022inds_vcf_${x}Cluster.PCA.fig.pdf
mv Cluster.freq.txt YHSeqY3000Han5022inds_vcf_${x}Cluster.freq.txt
LineageTracker cluster --hg YHSeqY3000Han5022inds_vcf.hapresult.hg --method mds --level 3 --freq -p indpop 
mv Cluster.ClusterLog.MDS.log YHSeqY3000Han5022inds_vcf_${x}Cluster.ClusterLog.MDS.log
mv Cluster.freq.txt YHSeqY3000Han5022inds_vcf_${x}Cluster.freq.txt
mv Cluster.level.hg YHSeqY3000Han5022inds_vcf_${x}Cluster.level.hg
mv Cluster.MDS.embedding.txt YHSeqY3000Han5022inds_vcf_${x}Cluster.MDS.embedding.txt
mv Cluster.MDS.fig.pdf YHSeqY3000Han5022inds_vcf_${x}Cluster.MDS.fig.pdf
mv Cluster.MDS.fst.txt YHSeqY3000Han5022inds_vcf_${x}Cluster.MDS.fst.txt
done



for x in {6..10}; do
LineageTracker cluster --hg China4726inds.hg --method pca --level ${x} --freq -p indpop -o China4726inds_${x}
LineageTracker cluster --hg China4726inds.hg --method mds --level ${x} --freq -p indpop -o China4726inds_${x}
done




LineageTracker cluster --hg China4726inds.hg --method pca --level 2 --freq -p indpop -o China4726inds_2

LineageTracker cluster --hg YHSeqY3000Han5022inds_vcf.hapresult.hg --method pca --level 2 --freq -p indpop







4.2.6 Network Analysis Network analysis is an efficient method to show relationship of haplotypes. In Y-LineageTracker, it is easy to perform network analysis from haplotype data in matrix (see 4.1.6) or sequence alignment (see 4.1.6) format. Usage Examples: To start network analysis, haplotype data in matrix or sequence alignment format is required. You can provide population file to represent nodes as pies, to show the proportion of populations in each haplotype. For example:
#LineageTracker net --matrix file.matrix -p indpop # for Y-STR haplotype

LineageTracker net --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta -p indpop
LineageTracker net --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta  -p indpop --fdi

#Since nodes in network plot generated by Y-LineageTracker cannot be adjusted at will, the program provides --fdi option to output a fdi file, which can be directly used as input file in Network software (https://www.fluxus-engineering.com/sharenet.htm) to display and adjust the network plot. You can just add the --fdi in the command line to generate this file:
#LineageTracker net --matrix file.matrix -p indpop --fdi
#Output files:
#Network analysis will generate two output files: network information file and network plot. Network information file contains main information of haplotype network, and it can be as input file in TMRCA estimation (see 4.1.10). If the --fdi option is used, a fdi file will be generated. The output file 2 shows the network of Y-STR haplotypes of CDX, CHB and CHS populations under the NRY haplogroup O2.




4.2.7 Time Estimation. Two kinds of time estimation are supported in Y-LineageTracker, NRY haplogroup divergence time can be estimated in time command, and TMRCA of Y-STR haplotypes can be estimated in tmrca command. Usage Examples: 1.Estimation for NRY haplogroup divergence time. PAML mcmctree is wrapped in Y-LineageTracker, and Bayesian MCMC algorithm of PAML mcmctree is applied for divergence time estimation. To estimate the divergence time of NRY haplogroups, sequence alignment file (see 4.1.5), tree file in newick format (see 4.1.8) and calibration information (see 4.1.9) are required. The tree should be a rooted bifurcating tree and has no length annotation, NRY haplogroup names can be annotated in tree nodes. Y-LineageTracker will read tree file and output files of PAML mcmctree to summarize NRY haplogroup divergence time result. Here is an example:

LineageTracker time --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta --tree YHSeqY3000Han5022inds_vcf_phylo.tree.nwk --cal CF:69000-73000

Multiple calibration information can be added by the --cal option or providing a list of calibration information:

LineageTracker time --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta --tree YHSeqY3000Han5022inds_vcf_phylo.tree.nwk --cal CF:69000-73000, --cal C:<53000
LineageTracker time --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta --tree YHSeqY3000Han5022inds_vcf_phylo.tree.nwk --cal calibration_list.txt
If the root of the tree is annotated by a haplogroup in main trunks such as CF, IJK, you can use the --auto-cal option; the program will automatically apply calibration time for root haplogroup.

LineageTracker time --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta --tree YHSeqY3000Han5022inds_vcf_phylo.tree.nwk --auto-cal



LineageTracker time --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta --tree YHSeqY3000Han5022inds_vcf_phylo.tree.nwk --cal CF:69000-73000, --cal C:<53000











Output files:
1.Output files of PCA
For the PCA method, the program will calculate eigenvectors, eigenvalues (output file 1.1 and 1.2) based on population haplogroup frequency, and visualize the clustering result in figure (output file 1.3).

Output file 1.1: eigenvectors of PCA

		0			1			...
CHB		0.6954		-0.0640
CHS		0.4183		0.0908
...
CEU		0.5021		-0.0717
Output file 1.2: eigenvalues of PCA

0.1456
0.0813
...
Output file 1.3: PCA plot


2.Output files of MDS
For MDS method, the program will firstly calculate population pairwise Fst (output file 2.1) based on haplogroup frequency, then computes positions in the embedding space (output file 2.2), then visualize the result in figure (output file 2.3).

Output file 2.1: population pairwise Fst based on haplogroup frequency

		CHB     	CHS		...		CEU
CHB		0			0.0615			0.3325
CHS		0.0615		0				0.5049
...
CEU		0.3325		0.5049			0
Output file 2.2: positions in the embedding space

 		0			1
CHB		0.1748		-0.1594
CHS		0.3380		-0.2381
...
CEU		-0.2139		-0.1049
Output file 2.3: MDS plot


Output file 3: haplogroup frequency If option --freq is used, the program will output haplogroup frequency of each population. For example:

		C2b			...		O2b		...		R1b
CHB		0.0652				0				0.0217
CHS		0.0192				0.0192			0
...
CEU		0.0357				0				0.6122
4.2.3 Phylogeny Analysis
Y-LineageTracker can construct NRY phylogenetic tree based on NRY haplogroups and sequence alignment data of individuals. In order to perform NRY phylogeny analysis, haplogroup file is required (see 4.1.4).

Usage Example:
It is recommended to input haplogroup file and sequence alignment file to construct a bifurcating tree:

LineageTracker phylo --hg YHSeqY3000Han5022inds_vcf.hapresult.hg --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta 
Output files:
Output file 1: tree file
Y-LineageTracke will output a tree file in commonly used tree format. Haplogroup will be annotated in tree nodes. For more details of tree format, see:

newick: http://evolution.genetics.washington.edu/phylip/newicktree.html
nexus: http://informatics.nescent.org/w/images/8/8b/NEXUS_Final.pdf
phyloxml: https://bmcbioinformatics.biomedcentral.com/articles/10.1186/1471-2105-10-356
nexml: https://academic.oup.com/sysbio/article/61/4/675/1640188

Output file2: tree plot


4.2.4 Y-STR Genotyping
Y-LineageTracker provides the function of genotyping Y-STRs from BAM or VCF indels (see 4.1.1 and 4.1.2). The accuracy and genotyping rate depend on the quality of input data (such as reads coverage of BAM files).

Usage Examples:
In order to accurately genotype Y-STRs, VCF file containing indels is required, you can start Y-STR genotyping by simple command:

LineageTracker genostr -b 37 --vcf file.vcf.gz
For bam files, you can use --bam options or provide a list of bam files. For example:

LineageTracker genostr -b 37 --bam ind1.bam --bam ind2.bam ... --bam ind10.bam
LineageTracker genostr -b 37 --bam bam_files.txt
We also provide commonly used Y-STR panels in genotyping function. For example, to only genotype Y-STRs in Power Plex Y kits, you can type the following command:

LineageTracker genostr -b 37 --bam bam_files.txt --panel ppy
Output file:
The command has only one output file, that is Y-STR alleles of each individual, which is defined as matrix format (see 4.1.6). The output file can also be as input in network analysis, statistical analysis and estimation of TMRCA.

SampleID	DYS19	DYS385a		...		DYS439
HG00403		10		14					12
HG00406		15		16					11
...
NA12889		14		14					11		
4.2.5 Statistical Analysis
Y-LineageTracker provides commonly used statistical method in population genetics. Population file (see 4.1.7) and haplotype data in matrix (see 4.1.6) or sequence alignment (see 4.1.5) format is required for calculating these statistics. You can just enter the command of the method to start the analysis.

Usage Examples:
As following example shown, you can calculate haplotype diversity of populations by adding --hd option:

LineageTracker stat --matrix file.matrix -p indpop --hd # for Y-STR haplotype
LineageTracker stat --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta -p indpop --hd
Mutiple statistical analyses can be performed simultaneously. For example:

LineageTracker stat --matrix file.matrix -p indpop --mpd --gd fst # for Y-STR haplotype
LineageTracker stat --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta -p indpop -mpd --gd fst
In AMOVA, Fst or Rst statistics can be calculated based on AMOVA:

LineageTracker stat --matrix file.matrix -p indpop --amova fst # for Y-STR haplotype
LineageTracker stat --seq YHSeqY3000Han5022inds_vcf_recode.fasta --seq-format fasta -p indpop --amova fst
Y-LineageTracker can infer haplogroup from Y-STR haplotype by --predict option and give probability of each haplogroup in the result. The population file is not required for prediction analysis. For example:

LineageTracker stat --matrix file.matrix --predict
Output files:
Output file 1: haplotype diversity

		Haplotype			DYS19		...		DYS439
CHB		1.0±0.0045		0.6261±0.0438		0.7082±0.0399
CHS		1.0±0.0038		0.5377±0.07        0.6765±0.0267
...
CEU		1.0±0.0041		0.5944±0.0495		0.5026±0.0513
Output file 2: mean pairwise distance

			CHB     		CHS			...		CEU
CHB		6.6696±3.4515					
CHS		6.4289±3.1747		6.0309±3.116
...
CEU		6.6686±3.2863		6.7163±3.299		5.4073±2.8405
Output file 3: genetic distance

		CHB     	CHS		...		CEU
CHB		-			0.042			<0.001
CHS		0.0124		-				<0.001
...
CEU		0.0943		0.1473			-
Output file 4.1: AMOVA result

						SSD		Df		MSD
Among_populations	34.2688		2		17.1344
Within_populations  433.6292	144		3.0113
Total               467.898		146		3.2048

	Variance	p_value
a	0.2886		<0.001
b	3.0113

				Phi_ST
Phi_statistic	0.0875

						n1
Variance_coefficients	48.9388
Output file 4.2: genetic distance based on AMOVA

		CHB			CHS		...		CEU
CHB		-			0.042			<0.001
CHS		0.0124		-				<0.001
...
CEU		0.0949		0.1482			-
Output file 5: probability of NRY haplogroups

SampleID	...		O		Q		R		...
HG00403				0.72	0		0.25
HG00406				0.84	0		0.10
...
NA12889				0.11	0		0.87


2.Estimation for TMRCA of Y-STR haplotypes
Estimating TMRCA is mainly used for Y-STR haplotypes. Y-LineageTrcker provides two statistics to estimate TMRCA: rho and the average squared difference (ASD). Ancestor-descendants information contains SampleIDs of ancestor and descendants to be analyzed, which is required for time estimation.

Rho statistics is estimated from median-joining network, thus network information file is required (see 4.1.10), which can be generated by net command. Here is an example:

LineageTracker tmrca --net file.net --anc-des HG00403:HG00409,HG00421 --anc-des HG00409:HG00421,HG00436,HG00451
To calculate ASD statistics, only Y-STR haplotype data and ancestor-descendants is information are required. For example:

LineageTracker tmrca --matrix file.matrix --anc-des ad_list.txt
Output files:
1.Output files of haplogroup divergence time

Output file 1.1: output of PAML mcmctree
PAML mcmctree will output two files: a main result file and a report file of MCMC run. see:
http://abacus.gene.ucl.ac.uk/software/pamlDOC.pdf

Output file 1.2: NRY haplogroup divergence time

NodeName	NodeTime	Lower		Upper
CF			71439.4622	69301.8548	73203.4381
C2b			30211.2426 	27719.4117	32788.8479
...
2.Output files of TMRCA from haplotypes

Ancestor	Descendants				rho		TMRCA
HG00403		HG00409,HG00421 		2.5     1388.8889
HG00409		HG00421,HG00436,HG00451 5.67    3150.0
...
4.2.8 Log File (file.log)
All commands in Y-LineageTracker will output a log file to record the main information during the running of the program. For example:








