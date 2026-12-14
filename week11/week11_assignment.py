#!/usr/bin/env python3

#setup for 1
import sys
filename=sys.argv[1]
k=int(sys.argv[2])

#setup for 2
import networkx
import matplotlib.pyplot as plt

#Part1: FROM READS TO KMERS:
#1a: get substrings of length k from the strings in the .txt file
def get_kmers(read, k):
    kmers=[] #make a list
    for i in range(len(read) - k + 1):
        kmers.append(read[i:i+k])
    return kmers

#1b: generate a list of all 5-mers(k=5) from the list of reads in clean_reads.txt
all_kmers=[] #make a list
f=open(filename)
for line in f:
    read=line.rstrip() #read in each line, stripping the newline character
    all_kmers.extend(get_kmers(read, k)) #create one long list of all possible kmers
f.close() #open/close the file
print(len(all_kmers)) #print the total number of kmers given by all_kmers
print(all_kmers) #return the long all_kmers list

