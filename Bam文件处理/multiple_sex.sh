#!/usr/bin/env bash
################################################################################
# 说明：
#  本脚本用于对大批量 BAM/CRAM 文件进行性别判定。
#
#  提供两种模式：
#    - MODE=1 (统计分析模式)：仅输出统计信息，帮你做后续阈值调整
#    - MODE=2 (自动判定模式)：采用双倍 coverage_call 票数 + 更宽松 female 阈值
#
#  输入:
#    - BAM/CRAM 文件目录 (IN_PATH)
#    - coverage.txt 文件 (COVERAGE_FILE)，用于读取 AvgDepth
#
#  输出:
#    - sex_determination.csv：详细判定过程和结果
#    - male.txt：判为男性的样本 ID
#    - female.txt：判为女性的样本 ID
#
#  运行示例:
#    chmod +x sex_determination.sh
#    # 先做模式1统计:
#    MODE=1 ./sex_determination.sh
#    # 再做模式2自动判定:
#    MODE=2 ./sex_determination.sh
################################################################################

################################################################################
# (1) 可修改的输入、输出路径 & 模式选择
################################################################################
IN_PATH="/home/liuyunhui/All_SLE_hs37d5/Bam_sorted"      # 存放 BAM/CRAM 文件
OUT_PATH="/home/liuyunhui/All_SLE_hs37d5/Bam_sorted/sex" # 输出结果
COVERAGE_FILE="/home/liuyunhui/list/coverage.txt"        # coverage 文件路径

CPU=10    # 并行线程数
MODE="${MODE:-1}"  # 缺省 MODE=1(统计分析); 若想自动判定则执行: MODE=2 ./sex_determination.sh

################################################################################
# (2) 初始化输出文件
################################################################################
MALE_TXT="$OUT_PATH/male.txt"
FEMALE_TXT="$OUT_PATH/female.txt"
RESULT_CSV="$OUT_PATH/sex_determination.csv"

# 清空历史结果
> "$MALE_TXT"
> "$FEMALE_TXT"

# 根据模式 1 or 2，输出表头也稍作区分
if [ "$MODE" = "1" ]; then
  echo "MODE=1 (统计分析模式)"
  echo -e "Sample\tY_reads\tX_reads\tAuto_reads\tY_len\tX_len\tAuto_len\t" \
  "ratio(Y/X)\tcovRatio(Y/X)\tAvgDepth\tAnalysisOnly" > "$RESULT_CSV"
else
  echo "MODE=2 (自动判定模式)"
  echo -e "Sample\tY_reads\tX_reads\tAuto_reads\tY_len\tX_len\tAuto_len\t" \
  "SimpleCall\tRatioCall\tCovCall\tCoverageCall\tFinalCall" > "$RESULT_CSV"
fi

################################################################################
# (3) judge_sex 函数: 既可用于统计，也可做判定
################################################################################
judge_sex() {
  local file="$1"
  local filename
  filename="$(basename "$file")"

  # 假设文件名形如: "TCA-116A.chrY_sorted.bam" => sample_id="TCA-116A"
  local sample_id
  sample_id="$(sed -E 's/(\.chrY_sorted)?\.bam//; s/(\.chrY_sorted)?\.cram//' <<< "$filename")"

  # samtools idxstats
  local idxstats
  idxstats="$(samtools idxstats "$file")"

  # 提取 Y 染色体信息
  local Y_reads
  local Y_len
  Y_reads="$(awk '$1=="Y" {print $3}' <<< "$idxstats")"
  Y_len="$(awk '$1=="Y" {print $2}' <<< "$idxstats")"
  [ -z "$Y_reads" ] && Y_reads=0
  [ -z "$Y_len" ] && Y_len=1

  # 提取 X 染色体信息
  local X_reads
  local X_len
  X_reads="$(awk '$1=="X" {print $3}' <<< "$idxstats")"
  X_len="$(awk '$1=="X" {print $2}' <<< "$idxstats")"
  [ -z "$X_reads" ] && X_reads=0
  [ -z "$X_len" ] && X_len=1

  # 提取常染色体信息 (Auto)
  local Auto_reads
  local Auto_len
  Auto_reads="$(awk '$1~/^[0-9]+$/ {sum+=$3} END{print sum+0}' <<< "$idxstats")"
  Auto_len="$(awk '$1~/^[0-9]+$/ {sum+=$2} END{print sum+0}' <<< "$idxstats")"
  [ -z "$Auto_reads" ] && Auto_reads=0
  [ -z "$Auto_len" ] && Auto_len=1

  # 计算 ratio(Y/X)
  local ratio
  ratio=$(bc -l <<< "scale=6; $Y_reads / ($X_reads + 1)")

  # 计算 coverage-based ratio (covRatio)
  local covY
  covY=$(bc -l <<< "scale=6; $Y_reads / $Y_len")
  local covX
  covX=$(bc -l <<< "scale=6; $X_reads / $X_len")
  # 避免0除错误
  if [ "$(awk -v x="$covX" 'BEGIN{print (x==0?"0":"1")}')" -eq 0 ]; then
    covX="1e-6"
  fi
  local covRatio
  covRatio=$(bc -l <<< "scale=6; $covY / $covX")

  # 查找 coverage.txt 里的 AvgDepth
  local coverage_line
  coverage_line="$(awk -v s="$sample_id" '$1==s && $2=="Y"' "$COVERAGE_FILE" | head -n1)"
  local avgDepth="NA"
  if [ -n "$coverage_line" ]; then
    avgDepth="$(awk '{print $9}' <<< "$coverage_line")"  # 第9列
  fi

  ##############################################################################
  # 如果 MODE=1，则只输出统计，不做判定
  ##############################################################################
  if [ "$MODE" = "1" ]; then
    echo -e "${filename}\t${Y_reads}\t${X_reads}\t${Auto_reads}\t${Y_len}\t${X_len}\t${Auto_len}\t" \
    "${ratio}\t${covRatio}\t${avgDepth}\tAnalysisOnly" >> "$RESULT_CSV"
    return
  fi

  ##############################################################################
  # MODE=2: 进行自动判定
  # (A) Simple Threshold
  #    示例：Y_reads < 2000 => Female,  > 10000 => Male
  ##############################################################################
  local simple_call="Uncertain"
  if [ "$Y_reads" -lt 2000 ]; then
    simple_call="Female"
  elif [ "$Y_reads" -gt 10000 ]; then
    simple_call="Male"
  fi

  ##############################################################################
  # (B) ratio_call
  #    示例：ratio < 0.05 => Female, ratio > 0.3 => Male
  ##############################################################################
  local ratio_call="Uncertain"
  local ratio_val
  ratio_val=$(awk -v r="$ratio" 'BEGIN{if(r>0.3) print 1; else if(r<0.05) print -1; else print 0;}')
  if [ "$ratio_val" -eq 1 ]; then
    ratio_call="Male"
  elif [ "$ratio_val" -eq -1 ]; then
    ratio_call="Female"
  fi

  ##############################################################################
  # (C) cov_call
  #    示例：covRatio < 0.1 => Female, covRatio > 0.5 => Male
  ##############################################################################
  local cov_call="Uncertain"
  local cov_val
  cov_val=$(awk -v r="$covRatio" 'BEGIN{if(r>0.5) print 1; else if(r<0.1) print -1; else print 0;}')
  if [ "$cov_val" -eq 1 ]; then
    cov_call="Male"
  elif [ "$cov_val" -eq -1 ]; then
    cov_call="Female"
  fi

  ##############################################################################
  # (D) coverage_call
  #    示例：avgDepth < 0.5 => Female, avgDepth > 2 => Male
  ##############################################################################
  local coverage_call="Uncertain"
  if [ "$avgDepth" != "NA" ]; then
    local coverage_val
    coverage_val=$(awk -v c="$avgDepth" 'BEGIN{if(c>2) print 1; else if(c<0.5) print -1; else print 0;}')
    if [ "$coverage_val" -eq 1 ]; then
      coverage_call="Male"
    elif [ "$coverage_val" -eq -1 ]; then
      coverage_call="Female"
    fi
  fi

  ##############################################################################
  # (E) FinalCall: 给 coverage_call 双倍票数
  ##############################################################################
  local male_count=0
  local female_count=0

  # simple_call, ratio_call, cov_call：各1票
  local base_calls=("$simple_call" "$ratio_call" "$cov_call")
  for c in "${base_calls[@]}"; do
    [ "$c" == "Male" ] && ((male_count++))
    [ "$c" == "Female" ] && ((female_count++))
  done

  # coverage_call：2票
  if [ "$coverage_call" == "Male" ]; then
    male_count=$((male_count + 2))
  elif [ "$coverage_call" == "Female" ]; then
    female_count=$((female_count + 2))
  fi

  local final_call="Uncertain"
  if [ "$male_count" -gt "$female_count" ]; then
    final_call="Male"
  elif [ "$female_count" -gt "$male_count" ]; then
    final_call="Female"
  fi

  # 输出到 sex_determination.csv
  echo -e "${filename}\t${Y_reads}\t${X_reads}\t${Auto_reads}\t${Y_len}\t${X_len}\t${Auto_len}\t" \
"${simple_call}\t${ratio_call}\t${cov_call}\t${coverage_call}\t${final_call}" >> "$RESULT_CSV"

  # 输出到 male.txt / female.txt
  if [ "$final_call" == "Male" ]; then
    echo "$filename" >> "$MALE_TXT"
  elif [ "$final_call" == "Female" ]; then
    echo "$filename" >> "$FEMALE_TXT"
  fi
}

################################################################################
# (4) 并行处理
################################################################################
export -f judge_sex
export RESULT_CSV MALE_TXT FEMALE_TXT COVERAGE_FILE MODE

find "$IN_PATH" -type f \( -name "*.bam" -o -name "*.cram" \) \
| parallel -j "$CPU" judge_sex {}
