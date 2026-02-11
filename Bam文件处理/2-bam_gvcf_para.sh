#!/usr/bin/env bash

# ========== 1. 并行线程数 ==========
THREADS=10   # 根据机器性能可自行调整

# 这里完全不用变量名，直接在代码里写绝对路径

# ========== 2. 创建目录（若不存在） ==========
mkdir -p /home/liuyunhui/All_SLE_hs37d5/gvcf
mkdir -p /home/liuyunhui/All_SLE_hs37d5/failed_gvcf

# ========== 3. 并行处理函数 ==========
call_gvcf() {
    local bam_file="$1"

    gatk --java-options "-Xmx10G -XX:+UseParallelGC" \
        HaplotypeCaller \
        --emit-ref-confidence GVCF \
        -R /home/liuyunhui/Reference/human_g1k_v37.fasta \
        -I "${bam_file}" \
        -pairHMM AVX_LOGLESS_CACHING \
        -L Y \
        -ploidy 1 \
        --native-pair-hmm-threads 1 \
        -O "/home/liuyunhui/All_SLE_hs37d5/gvcf/$(basename "${bam_file}" .rh.bam).gvcf.gz" \
        -stand-call-conf 10

    if [ $? -eq 0 ]; then
        # 成功则索引 gvcf
        tabix -p vcf "/home/liuyunhui/All_SLE_hs37d5/gvcf/$(basename "${bam_file}" .rh.bam).gvcf.gz"
    else
        # 失败则把 bam 及其索引文件移动到 failed_gvcf
        mv "${bam_file}" /home/liuyunhui/All_SLE_hs37d5/failed_gvcf/
        # 若有索引文件则一起移动
        if [ -f "${bam_file%.bam}.bai" ]; then
            mv "${bam_file%.bam}.bai" /home/liuyunhui/All_SLE_hs37d5/failed_gvcf/
        fi
    fi
}

export -f call_gvcf

# ========== 4. 用 GNU Parallel 并行处理所有 *.bam 文件 ==========
find /home/liuyunhui/All_SLE_hs37d5/Bam_rh -type f -name "*.bam" \
| parallel -j "${THREADS}" call_gvcf {}
