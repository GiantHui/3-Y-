gatk --java-options "-Xmx10G -XX:+UseParallelGC" \
    HaplotypeCaller \
    --emit-ref-confidence GVCF \
    -R /home/liuyunhui/Reference/human_g1k_v37.fasta \
    -I 2613.rh.bam \
    -pairHMM AVX_LOGLESS_CACHING \
    -L Y \
    -ploidy 1 \
    --native-pair-hmm-threads 1 \
    -O 2613.gvcf.gz \
    -stand-call-conf 10

tabix -p vcf 2613.gvcf.gz