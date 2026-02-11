for bam in *.bam; do
    md5=$(md5sum "$bam" | awk '{print $1}')
    echo -e "$bam\t$md5" >> bam_md5_list.txt
done