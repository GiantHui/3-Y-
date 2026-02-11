#!/bin/bash
#SBATCH -p normal
#SBATCH -J lyh_filter
#SBATCH --time=2000:00:00
#SBATCH -n 1
#SBATCH -o filter.log
#SBATCH -e filter.err
bcftools view --threads 200 -i 'N_ALT=1 || ALT="."' /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.vcf.gz \
    | bcftools view --threads 10 -V indels \
    | awk -F '\t' '$5 !~ /\*/ { print }' \
    | awk -F '\t' '$7 !~ /LowQual/ { print }' \
    | bcftools view -Oz --threads 200 -o /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.vcf.gz \
    > /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/filter_indels.log


bgzip -c -d /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.vcf.gz > /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.vcf 


perl \
    /public/home/heguanglin/10.liuyunhui/Script/het.pl \
    /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.vcf \
    /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.het.vcf \
    het.output_changed_lines \
    het.multi_changed_lines \
    het.multi_out 0.15 \
    het.non_variant_changed_lines\
    > /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/filter.hetperl.log


bcftools view  -i "F_MISSING < 0.05" \
    /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.het.vcf \
    -o /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.het.mis0.05.vcf \
    --threads 50 > /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/filter_mis0.05.log


bcftools view -m2 -M2 -v snps /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.het.mis0.05.vcf \
    | bcftools view -i 'INFO/AC > 0' \
    -o /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.het.mis0.05.mM2.vcf \
    --threads 20 > /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/filter_mM2.log


bcftools +counts /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.het.mis0.05.mM2.vcf > /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.het.mis0.05.mM2.count.log

bcftools +counts /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.het.mis0.05.vcf > /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.het.mis0.05.count.log

bcftools +counts /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.het.vcf > /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.het.count.log


bcftools +counts /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.vcf > /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.indel.lowq.count.log


bcftools +counts /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.vcf.gz > /public/home/heguanglin/10.liuyunhui/Nanjing/vcf/Nanjing_1439.vcf.count.log





