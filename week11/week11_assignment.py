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
# print(len(all_kmers)) #print the total number of kmers given by all_kmers (as a check)
# print(all_kmers) #return the long all_kmers list (as a check)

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
save_graph(graph, sys.argv[1].replace(".txt", ".png")) #calls the given save_graph() function, with 'graph' defined as the DeBruijn graph of all_kmers from 1b. At the command line, I ran it with clean_reads.txt as sys.argv(1)/filename, to get the graph of all_kmers for the specified file. Initially, I just had this named for 2b, the first time I ran the script, but realized that wouldn't work when I ran it again with repeat_reads for 4a, so I asked HOPGPT how to name the plots such that no overrides would occur, and this is the fix it came up with.

#Part3. RECONSTRUCTING THE GENOME:
#3a: function to find the start_node with no incoming edges
def start_node(graph):
    incoming_edges= []
    for node in graph: 
        for next_node in graph[node]:
            incoming_edges.append(next_node)
    for node in graph: #I initially did not have this second for loop, but I asked HOPGPT for help after the append step with returning a node that doesn't have incoming edges, and it mentioned that without two independent for loops, whether start_node will return a node as 'not having an incoming edge', depends on whether that node is first in the list. I tested it without, and it still gave the correct answer for clean_reads.txt.  
        if node not in incoming_edges: #this if the if statement HOPGPT gave me.
            return node
print(start_node(graph)) #prints the starting node from 3a

#3b: function to 'walk' from the starting node until a node with no overlap is found
def walk_graph(graph, start_node):
    sequence= start_node #start with the start_node, defined earlier in 3a
    current_node = start_node #loop through, 'walking' between k-mers from the DeBruijn graph
    while graph[current_node] != {}: #while the current node has an outgoing edge/is not the end node
        current_node= list(graph[current_node]) [0] #starts at the start_node item in the graph dictionary (graph will loop it)
        sequence += current_node[-1] #adds the last letter from current_node onto the sequence ('sequence' and 'current_node' are separate variables)
    return sequence
print(walk_graph(graph, start_node(graph))) #prints the recorded sequence 'walked' from the start_node to the 'end' (that lacks an outgoing edge). I initially got a KeyError when I tried to 'print' here with print(walk_graph(graph, start_node)), so I asked HOPGPT how to resolve this and what it was-- it gave me the start_node(graph)) fix, mentioning that start_node is a funciton, and start_node(graph)) would run the walk_graph function on start_node.

#Part4: WHEN ASSEMBLY GETS HARD: 
#4a: script can be run at the terminal with "python week11_assignment.py repeat_reads.txt 5". 
#(see README and repeat_reads.png)