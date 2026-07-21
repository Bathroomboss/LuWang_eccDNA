#!/usr/bin/python
# -- coding: utf-8 --

import sys, os, argparse, string
from subprocess import check_output
import numpy as np

parser=argparse.ArgumentParser(description = 'Find eccDNA in transposon by nanopore sequencing')

#parser.add_argument('-q',  dest='fastq',    type=str, required=True, help='Input nanopore sequencing reads in fastq')
parser.add_argument('-p',  dest='paf',      type=str, required=True, help='aligned paf file from minimap2')
#parser.add_argument('-t',  dest='TEsize',   type=str, required=True, help='Size of transposon elements')
#parser.add_argument('-o',  dest='output',   type=str, required=True, help='Output file')
parser.add_argument('-g',  dest='gap',      type=int, default=100,   help='Maximum gap between two subreads mapped locations. Default: 100')
parser.add_argument('-d',  dest='distance', type=int, default=100,   help='Distance between two sub reads in a long read. Default: 100')
parser.add_argument('-mq', dest='mapq',     type=int, default=30,     help='Minimum mapping quality. Default: 30')

args=parser.parse_args()

class Subread:
    """
    Define PAF class
    """
    def __init__(self, line):
       """
       Initiate each alignment in paf file
       """
       self.Rname = line[0]
       self.Rlen = int(line[1])
       self.Rstart = int(line[2])
       self.Rend = int(line[3])
       self.strand = line[4]
       self.Tname = line[5]
       self.Tlen = int(line[6])
       self.Tstart = int(line[7])
       self.Tend = int(line[8])
       self.mapq = int(line[11])
       self.cigar = line[-1].split(':')[2]

class Fragment:
    """
    Fragment in each read
    """
    def __init__(self, Rstart, Rend, strand,Tname, Tstart, Tend):
        self.start = Rstart
        self.end = Rend
        self.strand = strand
        self.interval = Interval(Tname, Tstart, Tend)

    def __str__(self):
        return str(self.start)+"\t"+str(self.end)+"\t"+self.strand+ \
                "\t"+self.interval.chr+"\t"+str(self.interval.start)+ \
                "\t"+str(self.interval.end)
    
    def isOverlap(self, frag):
        if self.end<=frag.start:
            return True
        else:
            return False
    
class IntervalCluster:
    """
    Mapped location cluster per reads
    """
    def __init__(self,Tname, Tstart, Tend, strand):
        self.chr = Tname
        self.start = Tstart
        self.end = Tend
        self.strand = strand
        self.subreadGroup=[]
        
    def __str__(self):       
        frags=[]
        intervals=[]
        for i in self.subreadGroup:
            frags.append(str(i.start)+":"+str(i.end)+":("+i.strand+")")
            intervals.append(i.interval.chr+":"+str(i.interval.start)+ \
                         "-"+str(i.interval.end)+":("+i.strand+")")
        
        return self.chr+":"+str(self.start)+"-"+str(self.end)+self.strand+\
               "\t"+";".join(frags)+"\t"+";".join(intervals)+"\t"+str(len(self.subreadGroup))
        #return self.chr+":"+str(self.start)+"-"+str(self.end)+self.strand+\
            #"\t"+str(self.nPass)+"\t"+str(len(self.subreadGroup))
    
    def isOverlap(self, interval,strand):
        overlapFlag=False
        gap=args.gap
        if self.chr==interval.chr and self.strand==strand:
            """
            if max(interval.end-self.start,self.end-interval.start) < (interval.end-interval.start+self.end-self.start):
                overlapLen=float(interval.end-interval.start+self.end-self.start-max(interval.end-self.start,self.end-interval.start))
                if overlapLen/(self.end-self.start)>=0.5 or overlapLen/(interval.end-interval.start)>=0.5:
                    overlapFlag=True
            """
            if abs(interval.end-self.end)<=gap or abs(interval.start-self.start)<=gap:
                overlapFlag=True
        return overlapFlag
            
    def add(self, frag):
        self.subreadGroup.append(frag)
        if self.start>frag.interval.start:
            self.start=frag.interval.start
        if self.end<frag.interval.end:
            self.end=frag.interval.end
            
    def getInfo(self):
        final_interval=self.chr+":"+str(self.start)+"-"+str(self.end)+":("+self.strand+")"
        frags=[]
        intervals=[]
        for i in self.subreadGroup:
            frags.append(str(i.start)+"-"+str(i.end))
            intervals.append(i.interval.chr+":"+str(i.interval.start)+ \
                         "-"+str(i.interval.end)+":("+i.strand+")")
        return final_interval,frags,intervals
    
    def updateFrag(self):
        newFrags=[]
        for i in self.subreadGroup:
            new_frag=Fragment(i.start,i.end,self.strand,self.chr,self.start,self.end)
            newFrags.append(new_frag)
        return newFrags

class Interval:
    """
    Mapped location in TEs
    """
    def __init__(self, Tname, Tstart, Tend):
        self.chr = Tname
        self.start = Tstart
        self.end = Tend
    
    def __str__(self):
        return self.chr+":"+str(self.start)+"-"+str(self.end)

class Read:
    def __init__(self, name=None, length=0):
        self.name=None
        self.length=0
        self.fragmentGroup=[]

    def isEmpty(self):
        return len(self.fragmentGroup)==0

    def add(self, fragment):
        self.fragmentGroup.append(fragment)

    def ordered(self):
        self.fragmentGroup.sort(key=lambda x: x.start)
        return self

    def checkIfSameTE(self):
        tmp_chr=[]
        for frags in self.fragmentGroup:
            tmp_chr.append(frags.interval.chr)
        if len(set(tmp_chr))==1:
            return True
        else:
            return False
        
    def fragIndex(self,frag):
        return self.fragmentGroup.index(frag)

    def calleccDNA(self,distance):
        self.ordered()
        distance=distance
        fragmentCluster_dic={}
        
        for i in range(len(self.fragmentGroup)):
            frag=self.fragmentGroup[i]
            inter_tmp=self.fragmentGroup[i].interval.chr+":"+str(self.fragmentGroup[i].interval.start)+"-"+ \
                                     str(self.fragmentGroup[i].interval.end)+":("+self.fragmentGroup[i].strand+")"
            if fragmentCluster_dic:
                overlap_flag=False
                for key in fragmentCluster_dic:
                    if fragmentCluster_dic[key].isOverlap(frag.interval,frag.strand):
                        fragmentCluster_dic[key].add(frag)
                        overlap_flag=True
                    else:
                        pass
                if overlap_flag==False:
                    fragmentCluster_dic[inter_tmp]=IntervalCluster(self.fragmentGroup[i].interval.chr,\
                                                                   self.fragmentGroup[i].interval.start\
                                                                   ,self.fragmentGroup[i].interval.end,\
                                                                   self.fragmentGroup[i].strand)
                    fragmentCluster_dic[inter_tmp].add(frag)
            else:
                fragmentCluster_dic[inter_tmp]=IntervalCluster(self.fragmentGroup[i].interval.chr, \
                                                               self.fragmentGroup[i].interval.start, \
                                                               self.fragmentGroup[i].interval.end, \
                                                               self.fragmentGroup[i].strand)
                fragmentCluster_dic[inter_tmp].add(frag)
        
        updated_frags=[]
        for cluster in fragmentCluster_dic:
            updated_frags+=fragmentCluster_dic[cluster].updateFrag()
        
        updated_frags.sort(key=lambda x: x.start)
        
        final_intervals=[]
        continues_flag=True
        distances=[]
        fragPos=[]

        startGap=updated_frags[0].start
        endGap=self.length-updated_frags[-1].end

        for j in range(len(updated_frags)):
            final_intervals.append(updated_frags[j].interval.chr+ \
                                   ":"+str(updated_frags[j].interval.start)+"-"+str(updated_frags[j].interval.end)+":"+updated_frags[j].strand)
            fragPos.append(str(updated_frags[j].start)+"-"+str(updated_frags[j].end))
            
            if j<len(updated_frags)-1:
                distances.append(updated_frags[j+1].start-updated_frags[j].end)
                if (updated_frags[j+1].start-updated_frags[j].end) > distance:
                    #print(updated_frags[j+1].start,updated_frags[j].end,abs(updated_frags[j+1].start-updated_frags[j].end))
                    continues_flag=False
                else:
                    pass
        fraction=float((self.length-startGap-endGap-sum(filter(lambda x:x>0,distances)))/self.length)

        final_intervals_dedup=list(set(final_intervals))
        final_intervals_dedup.sort(key=final_intervals.index)
        cycle_flag=True
        counts=[0]*len(final_intervals_dedup)
        for z in final_intervals:
            counts[final_intervals_dedup.index(z)]+=1

        if len(final_intervals)==len(final_intervals_dedup):
            cycle_flag=False
            #counts=[1]*len(final_intervals_dedup)
        else:
            for f in range(len(final_intervals)):
                if final_intervals[f]!=final_intervals_dedup[f%len(final_intervals_dedup)]:
                    cycle_flag=False
                else:
                    #counts[f%len(final_intervals_dedup)]+=1
                    pass
        #print(counts,min(counts))
        print(self.name+"\t"+str(self.length)+"\t"+str(len(final_intervals_dedup))+"\t"+\
              str(min(counts))+"\t"+"|".join(final_intervals_dedup)+"\t"+"|".join(map(str,counts))+\
              "\t"+"|".join(fragPos)+"\t"+str(cycle_flag)+"\t"+";".join(map(str,distances))+\
              "\t"+str(continues_flag)+"\t"+str(fraction))
        
def ecDNAcandidates():
    #with open(args.output, 'w') as out:
        #out.write.('\t'.join(('readname', 'MinPass', 'Nfragment', 'refLength', 'seqLength', 'fragments')) + '\n')
    gap = args.gap
    minMapq = args.mapq
    distance = args.distance
    
    readGroup = Read()

    total=int(check_output(["wc", "-l", args.paf]).split()[0])
    
    i=0
    print("Read\tReadLen\tNintervals\tMinPasses\tIntervals\tIntervalPasses\tintervalPosInRead\tCycleFlag\tGapsInRead\tContinuteFlag")
    for line in open(args.paf,"r"):
        i+=1
        line=line.strip().split("\t")
        subread=Subread(line)

        if subread.mapq >= minMapq:
            frag = Fragment(subread.Rstart, subread.Rend, subread.strand, subread.Tname, subread.Tstart, subread.Tend)
            if readGroup.isEmpty()==True:
                readGroup.name = subread.Rname
                readGroup.length = subread.Rlen
                readGroup.add(frag)
            else:
                if readGroup.name == subread.Rname:
                    readGroup.add(frag)
                    if i==total:
                        readGroup.calleccDNA(distance)
                    else:
                        pass
                else:
                    readGroup.calleccDNA(distance)
                    if i!=total:
                        readGroup = Read()
                        readGroup.name = subread.Rname
                        readGroup.length = subread.Rlen
                        readGroup.add(frag)
                    else:
                        pass
        else:
            if i==total:
                readGroup.calleccDNA(distance)
            else:
                pass

def main():
    ecDNAcandidates()


if __name__== "__main__":
    main()

