java -jar /home/anaconda3/envs/picard/share/picard-2.27.4-0/picard.jar \
    AddOrReplaceReadGroups \
    I=/home/liuyunhui/All_SLE_hs37d5/Original_Bam/2613.chrY_sorted.bam \
    O=/home/liuyunhui/All_SLE_hs37d5/Original_Bam/2613.chrY_sorted.rh.bam \
    RGID=1 RGLB=lib1 RGPL=illumina RGPU=unit1 RGSM=$(basename 2613.chrY_sorted.bam .chrY_sorted.bam) \
    CREATE_INDEX=true