#!/usr/bin/python
# -- coding: utf-8 --

import sys, os, argparse, string

parser=argparse.ArgumentParser(description = 'Find eccDNA in transposon by nanopore sequencing')

parser.add_argument('-i',  dest='input',    type=str, required=True, help='reads input')
parser.add_argument('-t',  dest='TEsize',   type=str, required=True, help='Size of transposon elements')
parser.add_argument('-m',  dest='min',      type=float, default=0.9, help='Minimal fraction of reads mapped')
parser.add_argument('-l',  dest='LTR',      type=str, required=True, help='LTR lengths')

args=parser.parse_args()

class Interval:
    def __init__(self, Tname, Tstart, Tend,strand):
        self.chr = Tname
        self.start = int(Tstart)
        self.end = int(Tend)
        self.strand = strand
    
    def __str__(self):
        return self.chr+":"+str(self.start)+"-"+str(self.end)+":"+self.strand

class fragment:
    def __init__(self, start, end):
        self.start = int(start)
        self.end = int(end)

def calculate_avg_gap(gaps_str):
    """计算GapsInRead的平均值"""
    if not gaps_str or gaps_str == "":
        return None
    try:
        gaps = [int(x) for x in gaps_str.split(';') if x.strip() != '']
        # 对每个gap取绝对值再求和
        #return sum(abs(g) for g in gaps) / len(gaps) if gaps else None
        return max(abs(g) for g in gaps) if gaps else None 
    except:
        return None

def load_ltr_lengths(ltr_file):
    """加载LTR长度信息"""
    te_ltr_lengths = {}
    ltr5_temp = {}
    ltr3_temp = {}
    
    for line in open(ltr_file, "r"):
        line = line.strip().split("\t")
        if len(line) >= 4:
            te_name = line[0]
            ltr_len = int(line[2]) - int(line[1])
            if line[3] == "five_prime_LTR":
                ltr5_temp[te_name] = ltr_len
            elif line[3] == "three_prime_LTR":
                ltr3_temp[te_name] = ltr_len
    
    for te_name in set(list(ltr5_temp.keys()) + list(ltr3_temp.keys())):
        te_ltr_lengths[te_name] = (ltr5_temp.get(te_name), ltr3_temp.get(te_name))
    
    return te_ltr_lengths

def determine_class(nintervals, ltr5, ltr3, gaps_str, te_name, te_ltr_lengths, te_involved):
    """判断Class类型"""
    # 第一步：判断是否关心
    # 多个TE的情况
    if "|" in te_involved:
        return "DontCare"
    
    # 超过2个片段的情况
    if nintervals > 2:
        return "DontCare"
    
    # 检查是否为LTR转座子
    if te_name not in te_ltr_lengths:
        return "non-LTR"
    
    try:
        ltr5_val = int(ltr5)
        ltr3_val = int(ltr3)
    except:
        return "unknown"
    
    # 第二步：分类判断
    if nintervals == 1:
        # Continuous的情况
        if ltr5_val == 0 and ltr3_val == 0:
            return "0-LTR"
        elif (ltr5_val == 1 and ltr3_val == 0) or (ltr5_val == 0 and ltr3_val == 1):
            return "trunc-1-LTR"
        elif ltr5_val == 1 and ltr3_val == 1:
            # FL-LTR判断
            avg_gap = calculate_avg_gap(gaps_str)
            
            if avg_gap is not None:
                ltr5_len, ltr3_len = te_ltr_lengths[te_name]
                
                if ltr5_len is not None and ltr3_len is not None:
                    avg_ltr_len = (ltr5_len + ltr3_len) / 2
                    
                    if avg_gap > 100 or abs(avg_gap - avg_ltr_len) <= 100:
                        return "FL-1-LTR"
            
            return "FL-2-LTR"
        else:
            return "unknown"
    
    elif nintervals == 2:
        # Non-continuous细分
        if ltr5_val == 0 and ltr3_val == 0:
            return "Non-continuous-0-LTR"
        elif (ltr5_val == 1 and ltr3_val == 0) or (ltr5_val == 0 and ltr3_val == 1):
            return "Non-continuous-1-LTR"
        elif ltr5_val == 1 and ltr3_val == 1:
            # FL-LTR判断
            avg_gap = calculate_avg_gap(gaps_str)
            
            if avg_gap is not None:
                ltr5_len, ltr3_len = te_ltr_lengths[te_name]
                
                if ltr5_len is not None and ltr3_len is not None:
                    avg_ltr_len = (ltr5_len + ltr3_len) / 2
                    
                    if avg_gap > 100 or abs(avg_gap - avg_ltr_len) <= 100:
                        return "Non-continuous-1-LTR-Merge"
            
            return "Non-continuous-2-LTR"
        else:
            return "unknown"
    
    else:
        # nintervals > 2 的情况已经在前面过滤了
        return "DontCare"

def filterEcDNAcandidates():
    minfract = float(args.min)
    GFPstart, GFPend = 6202, 8546
    
    # 读取TE大小和LTR长度
    TEsize_dic = {}
    for line in open(args.TEsize, "r"):
        parts = line.strip().split("\t")
        TEsize_dic[parts[0]] = int(parts[1])
    
    te_ltr_lengths = load_ltr_lengths(args.LTR)
    
    # 输出表头（包含Class）
    header = [
        "Read", "ReadLen", "Nintervals", "MinPasses", "Intervals", "IntervalPasses",
        "intervalPosInRead", "CycleFlag", "GapsInRead", "ContinuteFlag", "CoveredFracInRead",
        "ecDNAflag", "LTR5", "LTR3", "IfGFP", "JunctionPoints", "TEsInvolved", "NumerOfTEs", "Class"
    ]
    print("\t".join(header))
    
    for line in open(args.input, "r"):
        line = line.strip()
        if not line or line.startswith("Read"):
            continue
        
        fields = line.split("\t")
        if len(fields) < 11:  # 基本列数
            continue
        
        # 原始解析逻辑
        name = fields[0]
        readLen = fields[1]
        nFrag = int(fields[2])
        minPass = int(fields[3])
        
        intervals = []
        positions = []
        
        for i in fields[4].split("|"):
            parts = i.split(":")
            intervals.append(Interval(parts[0], parts[1].split("-")[0], parts[1].split("-")[1], parts[2]))
        
        for f in fields[6].split("|"):
            pos = f.split("-")
            positions.append(fragment(pos[0], pos[1]))
        
        CycleFlag = fields[7]
        ContinueFlag = fields[9]
        readsCovered = float(fields[10])
        
        # 原有的eccDNA判断逻辑
        ecDNAflag = False
        Junctions = []
        
        if readsCovered >= minfract and ContinueFlag == "True":
            if minPass > 1:
                if CycleFlag == "True":
                    ecDNAflag = True
                    for i in intervals:
                        Junctions.append(i.chr + ":" + str(i.start) + "$" + i.chr + ":" + str(i.end-1))
            else:
                if len(intervals) > 1:
                    for i in range(len(intervals)-1):
                        if intervals[i+1].chr == intervals[i].chr and intervals[i+1].strand == intervals[i].strand:
                            if intervals[i].strand == "+":
                                if (intervals[i+1].start + intervals[i+1].end)/2 < (intervals[i].start + intervals[i].end)/2:
                                    ecDNAflag = True
                                    Junctions.append(intervals[i].chr + ":" + str(intervals[i].end-1) + "$" + intervals[i+1].chr + ":" + str(intervals[i+1].start))
                            else:
                                if (intervals[i+1].start + intervals[i+1].end)/2 > (intervals[i].start + intervals[i].end)/2:
                                    ecDNAflag = True
                                    Junctions.append(intervals[i].chr + ":" + str(intervals[i].end-1) + "$" + intervals[i+1].chr + ":" + str(intervals[i+1].start))
        
        # LTR标志判断
        LTRflag = [0, 0]
        if ecDNAflag:
            for interval in intervals:
                if interval.chr in te_ltr_lengths:
                    ltr5_len, ltr3_len = te_ltr_lengths[interval.chr]
                    if ltr5_len is not None and interval.start < ltr5_len:
                        LTRflag[0] = 1
                    if ltr3_len is not None and interval.end > TEsize_dic.get(interval.chr, 0) - ltr3_len:
                        LTRflag[1] = 1
        
        # 报告基因判断
        reporterFlag = "endogenous"
        TEs = []
        for interval in intervals:
            if interval.chr not in TEs:
                TEs.append(interval.chr)
            if interval.chr == "HMS-Beagle-rpl14-GFPreporter":
                if max(interval.end - GFPstart, GFPend - interval.start) < (interval.end - interval.start + GFPend - GFPstart):
                    reporterFlag = "reporter"
                else:
                    pass
            else:
                reporterFlag = "NotHMS-Beagle"
        
        # Class判断
        gaps_str = fields[8]  # GapsInRead
        nintervals = int(fields[2])  # Nintervals列
        
        # 确定涉及的TE
        te_involved = "|".join(TEs)
        te_names = te_involved.split("|")
        
        if len(te_names) == 1:
            class_type = determine_class(nintervals, LTRflag[0], LTRflag[1], gaps_str, te_names[0], te_ltr_lengths, te_involved)
        else:
            class_type = "DontCare"
        
        # 输出（添加Class列）
        output_fields = [
            name, readLen, str(nFrag), str(minPass), fields[4], fields[5], fields[6],
            CycleFlag, gaps_str, ContinueFlag, str(readsCovered),
            str(ecDNAflag), str(LTRflag[0]), str(LTRflag[1]), reporterFlag,
            "|".join(Junctions), te_involved, str(len(TEs)), class_type
        ]
        print("\t".join(output_fields))

def main():
    filterEcDNAcandidates()

if __name__ == "__main__":
    main()
