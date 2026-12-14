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
    all_kmers.extend(get_kmers(read, k)) #create one long list of all possible kmers (I asked HOPGPT how to do this)
f.close() #open/close the file
# print(len(all_kmers)) #print the total number of kmers given by all_kmers
# print(all_kmers) #return the long all_kmers list

#Part2: BUILDING THE DE BRUIJN GRAPH:
#function to visualize DeBruijn graph (given by assignment):
def save_graph(graph, fname):
    G = networkx.DiGraph()
    nx_edges = []
    labels = {}
    for node, edges in graph.items():
        for edge, label in edges.items():
            nx_edges.append((node, edge, 1))
            labels[(node, edge)] = label
    G.add_weighted_edges_from(nx_edges)
    pos = networkx.planar_layout(G)
    plt.figure(figsize=(12,12))
    networkx.draw_networkx(
        G,
        pos,
        with_labels=True,
        arrows=True,
        node_size=1500,
        font_size=12,
        font_weight='bold',
        edge_color='gray',
        node_color='lightgray',
        connectionstyle="arc3,rad=0.1"
    )
    networkx.draw_networkx_edge_labels(G, pos, edge_labels=labels, label_pos=0.3)
    plt.axis('off')
    plt.tight_layout()
    plt.savefig(fname) #I kept getting a blank PNG while still getting a normal popup in 2a, so I asked HOPGPT for a fix, and it menitoned that I could order plt.savefig() before plt.show(), because when plt.savefig() runs after popup is closed, matplotlib clears the figure and so a clear/blank figure is what is saved as a .png
    #plt.show() commented out to stop pop-ups
    plt.close()   

#2a: take a list of k-mers and create a dictionary representing the DeBruijn graph
def build_debruijn_graph(kmers):
    graph= {} 
    for kmer in kmers:
        prefix= kmer[:-1] #k-1-mer without the last letter
        suffix= kmer[1:] #k-1-mer without the first-letter

        #adds prefixes/suffixes that don't exist as keys as 'empty'
        if prefix not in graph:
            graph[prefix]= {}
        if suffix not in graph:
            graph[suffix]= {}
        
        if suffix in graph[prefix]:
            graph[prefix][suffix] +=1 #adds 1 to the current 'count' of k-mers if that k-mer has already appeared. (I asked HOPGPT for help with this if/else statement after creating the graph{} dictionary with the prefix/suffix k-1-mers added together to make a k-mer)
        else:
            graph[prefix][suffix] =1 #otherwise, the count starts at 1
    return graph

#2b: run the function from 2a on all_kmers and print 
graph=build_debruijn_graph(all_kmers)
print(graph) #this would show the k-mers dictionaries at the command line. I asked HOPGPT how I could 'print' the graph because I already called save_graph and wasn't sure how to interpret the wording in the assignment question, and it gave me this line, which prints the dictionary in word form instead of in visual form as a .png. 
save_graph(graph, "debruijn_2b.png") #calls the given save_graph() function, with 'graph' defined as the DeBruijn graph of all_kmers from 1b. At the command line, I ran it with clean_reads.txt as sys.argv(1)/filename, to get the graph of all_kmers for the clean_reads file.