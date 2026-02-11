#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
FASTA ID 更新 + 替换 0 为 N 的合并脚本
"""

import argparse
import pandas as pd
from Bio import SeqIO

def create_mapping(mapping_path):
    """从 TSV 创建原始 ID 到新 ID 的映射字典"""
    try:
        df = pd.read_csv(mapping_path, sep='\t', header=0, dtype=str)
    except Exception as e:
        raise RuntimeError(f"读取映射文件 {mapping_path} 失败: {e}")
    if df.shape[1] < 2:
        raise ValueError("映射文件必须至少包含两列。")
    df['new_id'] = df.iloc[:, 0].str.strip() + "_" + df.iloc[:, 1].str.strip()
    mapping = df.set_index(df.columns[0])['new_id'].to_dict()
    return mapping

def process_fasta_records(input_fasta, mapping):
    """更新记录 ID 的生成器"""
    with open(input_fasta, 'r', encoding='utf-8') as fin:
        for record in SeqIO.parse(fin, 'fasta'):
            if record.id in mapping:
                new_id = mapping[record.id]
                record.id = new_id
                record.name = new_id
                record.description = ""
            yield record

def update_fasta_ids(input_fasta, output_fasta, mapping):
    """写入 ID 已更新的 fasta 文件"""
    with open(output_fasta, 'w', encoding='utf-8') as fout:
        SeqIO.write(process_fasta_records(input_fasta, mapping), fout, 'fasta')

def replace_zeros_with_n(input_file_path, output_file_path):
    """替换序列中的 '0' 为 'N' 并输出新文件"""
    with open(input_file_path, 'r') as file:
        lines = file.readlines()

    modified_lines = []
    for line in lines:
        line = line.strip()
        if line.startswith(">"):
            modified_lines.append(line)
        else:
            modified_sequence = line.replace('0', 'N')
            modified_lines.append(modified_sequence)

    with open(output_file_path, 'w') as output_file:
        for modified_line in modified_lines:
            output_file.write(modified_line + "\n")

def main():
    parser = argparse.ArgumentParser(description="合并执行：FASTA ID 更新 + 替换 0 为 N")
    parser.add_argument("--mapping", required=True, help="映射文件路径（TSV）")
    parser.add_argument("--input_fasta", required=True, help="原始 FASTA 文件路径")
    parser.add_argument("--temp_fasta", default="temp_updated.fasta", help="中间输出（更新 ID 后的 FASTA）")
    parser.add_argument("--final_fasta", required=True, help="最终输出文件路径（替换0为N后）")

    args = parser.parse_args()

    print("[1] 更新 ID 中...")
    mapping = create_mapping(args.mapping)
    update_fasta_ids(args.input_fasta, args.temp_fasta, mapping)
    print(f"[1] 已完成，生成中间文件: {args.temp_fasta}")

    print("[2] 替换序列中的 0 为 N 中...")
    replace_zeros_with_n(args.temp_fasta, args.final_fasta)
    print(f"[2] 处理完成，输出文件: {args.final_fasta}")

if __name__ == "__main__":
    main()
