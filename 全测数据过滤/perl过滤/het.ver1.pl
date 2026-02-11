#!/usr/bin/perl
use strict;
use warnings;

# 从命令行参数获取输入和输出文件名，以及DPR比率阈值
my ($input, $output, $output_changed_lines, $multi_changed_lines, $multi_out, $DPR_ratio_threshold, $non_variant_changed_lines) = @ARGV;

# 打开输入和输出文件
open (IN, "<$input") or die "can't open $input - $!";
open (OUT, ">$output") or die "can't write to $output - $!";
open (OUT_MULTI, ">$multi_out") or die "can't write to $multi_out - $!";
open (OUT_CH, ">$output_changed_lines") or die "can't write to $output_changed_lines - $!";
open (OUT_NON_VARIANT_CH, ">$non_variant_changed_lines") or die "can't write to $non_variant_changed_lines - $!";
open (OUT_MULTI_CH, ">$multi_changed_lines") or die "can't write to $multi_changed_lines - $!";

# 统计变量初始化
my $count_new_missing = 0;  # 新缺失基因型的计数
my $multiallelic_count = 0;  # 多等位基因位点的计数
my $multiallelic_new_missing = 0;  # 多等位基因位点中新缺失基因型的计数

# 遍历输入文件的每一行
while (<IN>) {
    my $row = $_;  # 获取当前行内容
    my @output_array = ();  # 输出数组，用于存储处理后的每一行数据
    
    if ($row =~ m/^##/) {  # 处理文件头部信息（以##开头的行）
        print OUT $row;  # 直接写入输出文件
    } elsif ($row =~ m/^#/) {  # 处理列标题（以#开头的行）
        chomp ($row);  # 去掉行尾的换行符
        print OUT "$row\n";  # 写入输出文件
    } elsif ($row !~ m/^#/) {  # 处理数据行
        my @cells = split;  # 按制表符分割行
        chomp ($row);  # 去掉行尾的换行符

        if ($cells[4] eq '.') {  # 处理非变异位点（第5列为.则为非变异位点）
            foreach my $cell (@cells) {  # 遍历当前行中的每个单元格
                if ($cell =~ m/^\d:/) {  # 检查单元格是否为基因型字段，即以数字和冒号开头
                    my @FORMAT_array = split(/:/, $cell);  # 分割基因型字段
                    if ($FORMAT_array[1] eq '.') {  # 判断FORMAT/DP字段是否为"."
                        push @output_array, $cell;  # 如果是"."，直接加入输出数组 （即代表该位点为缺失）
                    } elsif ($FORMAT_array[1] =~ /^\d+$/ && $FORMAT_array[1] > 1) {  # 如果FORMAT/DP字段大于1
                        push @output_array, $cell;  # 直接加入输出数组
                    } elsif ($FORMAT_array[1] =~ /^\d+$/ && $FORMAT_array[1] == 1) {  # 如果FORMAT/DP字段等于1
                        $FORMAT_array[0] = '.';  # 将基因型设为缺失
                        my $new_cell = join(':', @FORMAT_array);  # 使用@FORMAT_array创建新的单元格
                        push @output_array, $new_cell;  # 加入输出数组
                        $count_new_missing++;  # 增加新缺失基因型计数
                        print OUT_NON_VARIANT_CH "$cells[1]\t$new_cell\n";  # 打印$new_cell到非变异位点修改文件
                    } else {
                        push @output_array, $cell;  # 直接加入输出数组
                    }
                } else {
                    push @output_array, $cell;  # 直接加入输出数组
                }
            }
        } elsif ($cells[4] =~ m/,/) {  # 处理多等位基因位点 （第五列包含逗号，表示该位点是多等位基因位点）
            $multiallelic_count++;  # 增加多等位基因位点计数
            print OUT_MULTI "$row\n";  # 写入多等位基因位点文件

            foreach my $cell (@cells) {   # 遍历当前行中的每个单元格
                if ($cell !~ m/^\d:/) {  # 如果单元格不是基因型字段（不以数字和冒号开头）
                    @output_array = (@output_array, $cell);  # 直接加入输出数组
                } elsif ($cell =~ m/^0:/) {  # 处理基因型为0的字段
                    my @FORMAT_array = split(/:/, $cell);  # 分割基因型字段
                    if (!defined $FORMAT_array[1] || $FORMAT_array[1] !~ /,/) {  # 判断FORMAT/AD字段是否存在且不包含逗号
                        push @output_array, $cell;  # 如果不存在或不包含逗号，直接加入输出数组
                    } elsif ($FORMAT_array[1] eq '.') {  # 判断FORMAT/AD字段是否为"."
                        push @output_array, $cell;  # 如果是"."，直接加入输出数组
                    } elsif ($FORMAT_array[1] =~ m/(\d+),(\d+),(\d+)/) {  # 处理AD字段
                        my ($AD1, $AD2, $AD3) = ($1, $2, $3);  # 获取AD值
                        my $sum = $AD2 + $AD3;  # 计算其他等位基因的支持和
                        if ($sum < 1) {  # 如果其他等位基因没有支持
                            @output_array = (@output_array, $cell);  # 直接加入输出数组
                        } elsif ($AD1 == 0) {  # 如果参考等位基因没有支持，将基因型设为缺失
                            splice @FORMAT_array, 0, 1, '.';  # 替换基因型为缺失
                            my $new_cell = join ':', @FORMAT_array;  # 使用@FORMAT_array创建新的单元格
                            @output_array = (@output_array, $new_cell);  # 加入输出数组
                            $multiallelic_new_missing++;  # 增加新缺失基因型计数
                            print OUT_MULTI_CH "$cells[1]\t$new_cell\n";  # 记录变化
                        } else {
                            my $AD_ratio = $sum / $AD1;  # 计算AD比率
                            if ($AD_ratio <= $DPR_ratio_threshold) {
                                @output_array = (@output_array, $cell);  # 直接加入输出数组
                            } else {
                                splice @FORMAT_array, 0, 1, '.';  # 替换基因型为缺失
                                my $new_cell = join ':', @FORMAT_array;  # 使用@FORMAT_array创建新的单元格
                                @output_array = (@output_array, $new_cell);  # 加入输出数组
                                $multiallelic_new_missing++;  # 增加新缺失基因型计数
                                print OUT_MULTI_CH "$cells[1]\t$new_cell\n";  # 记录变化
                            }
                        }
                    }
                } elsif ($cell =~ m/^1:/) {  # 处理基因型为1的字段
                    my @FORMAT_array = split(/:/, $cell);  # 分割基因型字段
                    if (!defined $FORMAT_array[1] || $FORMAT_array[1] !~ /,/) {  # 判断FORMAT/DP字段是否存在且不包含逗号
                        push @output_array, $cell;  # 如果不存在或不包含逗号，直接加入输出数组
                    } elsif ($FORMAT_array[1] eq '.') {  # 判断FORMAT/DP字段是否为"."
                        push @output_array, $cell;  # 如果是"."，直接加入输出数组
                    } elsif ($FORMAT_array[1] =~ m/(\d+),(\d+),(\d+)/) {  # 处理AD字段
                        my ($AD1, $AD2, $AD3) = ($1, $2, $3);  # 获取AD值
                        my $sum = $AD1 + $AD3;  # 计算其他等位基因的支持和
                        if ($sum < 1) {  # 如果其他等位基因没有支持
                            @output_array = (@output_array, $cell);  # 直接加入输出数组
                        } else {
                            my $AD_ratio = $sum / $AD2;  # 计算AD比率
                            if ($AD_ratio <= $DPR_ratio_threshold) {
                                @output_array = (@output_array, $cell);  # 直接加入输出数组
                            } else {
                                splice @FORMAT_array, 0, 1, '.';  # 替换基因型为缺失
                                my $new_cell = join ':', @FORMAT_array;  # 使用@FORMAT_array创建新的单元格
                                @output_array = (@output_array, $new_cell);  # 加入输出数组
                                $multiallelic_new_missing++;  # 增加新缺失基因型计数
                                print OUT_MULTI_CH "$cells[1]\t$new_cell\n";  # 记录变化
                            }
                        }
                    }
                } elsif ($cell =~ m/^2:/) {  # 处理基因型为2的字段
                    my @FORMAT_array = split(/:/, $cell);  # 分割基因型字段
                    if (!defined $FORMAT_array[1] || $FORMAT_array[1] !~ /,/) {  # 判断FORMAT/DP字段是否存在且不包含逗号
                        push @output_array, $cell;  # 如果不存在或不包含逗号，直接加入输出数组
                    } elsif ($FORMAT_array[1] eq '.') {  # 判断FORMAT/DP字段是否为"."
                        push @output_array, $cell;  # 如果是"."，直接加入输出数组
                    } elsif ($FORMAT_array[1] =~ m/(\d+),(\d+),(\d+)/) {  # 处理AD字段
                        my ($AD1, $AD2, $AD3) = ($1, $2, $3);  # 获取AD值
                        my $sum = $AD1 + $AD2;  # 计算其他等位基因的支持和
                        if ($sum < 1) {  # 如果其他等位基因没有支持
                            @output_array = (@output_array, $cell);  # 直接加入输出数组
                        } else {
                            my $AD_ratio = $sum / $AD3;  # 计算AD比率
                            if ($AD_ratio <= $DPR_ratio_threshold) {
                                @output_array = (@output_array, $cell);  # 直接加入输出数组
                            } else {
                                splice @FORMAT_array, 0, 1, '.';  # 替换基因型为缺失
                                my $new_cell = join ':', @FORMAT_array;  # 使用@FORMAT_array创建新的单元格
                                @output_array = (@output_array, $new_cell);  # 加入输出数组
                                $multiallelic_new_missing++;  # 增加新缺失基因型计数
                                print OUT_MULTI_CH "$cells[1]\t$new_cell\n";  # 记录变化
                            }
                        }
                    }
                } else {
                    next;  # 跳过非基因型字段
                }
            }
        } else {  # 处理非多等位基因位点
            foreach my $cell (@cells) {
                if ($cell !~ m/^\d:/) {  # 非基因型字段
                    @output_array = (@output_array, $cell);  # 直接加入输出数组
                } elsif ($cell =~ m/^0:/) {  # 处理基因型为0的字段
                    my @FORMAT_array = split(/:/, $cell);  # 分割基因型字段
                    if (!defined $FORMAT_array[1] || $FORMAT_array[1] !~ /,/) {  # 判断FORMAT/DP字段是否存在且不包含逗号
                        push @output_array, $cell;  # 如果不存在或不包含逗号，直接加入输出数组
                    } elsif ($FORMAT_array[1] eq '.') {  # 判断FORMAT/DP字段是否为"."
                        push @output_array, $cell;  # 如果是"."，直接加入输出数组
                    } elsif ($FORMAT_array[1] =~ m/(\d+),(\d+)/) {  # 处理AD字段
                        my ($AD1, $AD2) = ($1, $2);  # 获取AD值
                        if ($AD2 == 0) {  # 如果其他等位基因没有支持
                            @output_array = (@output_array, $cell);  # 直接加入输出数组
                        } elsif ($AD1 == 0) {  # 如果参考等位基因没有支持，将基因型设为缺失
                            splice @FORMAT_array, 0, 1, '.';  # 替换基因型为缺失
                            my $new_cell = join ':', @FORMAT_array;  # 使用@FORMAT_array创建新的单元格
                            @output_array = (@output_array, $new_cell);  # 加入输出数组
                            $count_new_missing++;  # 增加新缺失基因型计数
                            print OUT_CH "$cells[1]\t$new_cell\n";  # 记录变化
                        } else {
                            my $AD_ratio = $AD2 / $AD1;  # 计算AD比率
                            if ($AD_ratio <= $DPR_ratio_threshold) {
                                @output_array = (@output_array, $cell);  # 直接加入输出数组
                            } else {
                                splice @FORMAT_array, 0, 1, '.';  # 替换基因型为缺失
                                my $new_cell = join ':', @FORMAT_array;  # 使用@FORMAT_array创建新的单元格
                                @output_array = (@output_array, $new_cell);  # 加入输出数组
                                $count_new_missing++;  # 增加新缺失基因型计数
                                print OUT_CH "$cells[1]\t$new_cell\n";  # 记录变化
                            }
                        }
                    }
                } elsif ($cell =~ m/^1:/) {  # 处理基因型为1的字段
                    my @FORMAT_array = split(/:/, $cell);  # 分割基因型字段
                    if (!defined $FORMAT_array[1] || $FORMAT_array[1] !~ /,/) {  # 判断FORMAT/DP字段是否存在且不包含逗号
                        push @output_array, $cell;  # 如果不存在或不包含逗号，直接加入输出数组
                    } elsif ($FORMAT_array[1] eq '.') {  # 判断FORMAT/DP字段是否为"."
                        push @output_array, $cell;  # 如果是"."，直接加入输出数组
                    } elsif ($FORMAT_array[1] =~ m/(\d+),(\d+)/) {  # 处理AD字段
                        my ($AD1, $AD2) = ($1, $2);  # 获取AD值
                        if ($AD1 == 0) {  # 如果参考等位基因没有支持
                            @output_array = (@output_array, $cell);  # 直接加入输出数组
                        } elsif ($AD2 == 0) {  # 如果其他等位基因没有支持，将基因型设为缺失
                            splice @FORMAT_array, 0, 1, '.';  # 替换基因型为缺失
                            my $new_cell = join ':', @FORMAT_array;  # 使用@FORMAT_array创建新的单元格
                            @output_array = (@output_array, $new_cell);  # 加入输出数组
                            $count_new_missing++;  # 增加新缺失基因型计数
                            print OUT_CH "$cells[1]\t$new_cell\n";  # 记录变化
                        } else {
                            my $AD_ratio = $AD1 / $AD2;  # 计算AD比率
                            if ($AD_ratio <= $DPR_ratio_threshold) {
                                @output_array = (@output_array, $cell);  # 直接加入输出数组
                            } else {
                                splice @FORMAT_array, 0, 1, '.';  # 替换基因型为缺失
                                my $new_cell = join ':', @FORMAT_array;  # 使用@FORMAT_array创建新的单元格
                                @output_array = (@output_array, $new_cell);  # 加入输出数组
                                $count_new_missing++;  # 增加新缺失基因型计数
                                print OUT_CH "$cells[1]\t$new_cell\n";  # 记录变化
                            }
                        }
                    }
                } else {
                    print OUT_MULTI "wierd genotype not 0 or 1\n $row\n";  # 记录无法处理的基因型
                }
            }
        }
        print OUT join ("\t", @output_array, "\n");  # 将处理后的数据写入输出文件
        @output_array = ();  # 重置输出数组
    }
}

# 输出统计信息
print "Number of new missing GTs is $count_new_missing\nNumber of new missing GTs at multiallelic sites is $multiallelic_new_missing\nNumber of multiallelic is $multiallelic_count\n";
print OUT_CH "Number of new missing GTs is $count_new_missing\nNumber of new missing GTs at multiallelic sites is $multiallelic_new_missing\nNumber of multiallelic is $multiallelic_count\n";

# 关闭所有文件句柄
close IN;
close OUT;
close OUT_CH;
close OUT_NON_VARIANT_CH;
close OUT_MULTI_CH;
close OUT_MULTI;

