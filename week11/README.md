# Week 11 README

## Part1: From Reads to K-mers:
### 1c. (Written, 2-3 sentences) Why do we break reads into k-mers instead of just trying to find overlaps between the full-length reads directly? Hint: think about computational cost with millions of reads.
- When finding overlaps between full-length reads directly, every full-length read is compared to every other, and as the amount of reads increases, the number of comparisons required grows by the square of the number of reads-- this quickly become unfeasible when there are millions of reads. However, when reads are broken into k-mers with overlapping prefixes and suffixes, a dictionary lookup can be used to match k-1mers(nodes), thereby only increasing the amount of comparisons linearly as the number of reads increases.

## Part2: Building the De Bruijn Graph:
### 2b. Run your function on all_kmers from Part 1b and print the resulting graph.
- *at the command line: python week11_assigment.py clean_reads.txt 5*
- *output in the terminal:*
    - 21
    - ['ATGGC', 'TGGCG', 'GGCGT', 'GGCGT', 'GCGTG', 'CGTGC', 'CGTGC', 'GTGCA', 'TGCAC', 'TGCAC', 'GCACG', 'CACGT', 'GCACG', 'CACGT', 'ACGTA', 'CACGT', 'ACGTA', 'CGTAT', 'ACGTA', 'CGTAT', 'GTATG']
    - {'ATGG': {'TGGC': 1}, 'TGGC': {'GGCG': 1}, 'GGCG': {'GCGT': 2}, 'GCGT': {'CGTG': 1}, 'CGTG': {'GTGC': 2}, 'GTGC': {'TGCA': 1}, 'TGCA': {'GCAC': 2}, 'GCAC': {'CACG': 2}, 'CACG': {'ACGT': 3}, 'ACGT': {'CGTA': 3}, 'CGTA': {'GTAT': 2}, 'GTAT': {'TATG': 1}, 'TATG': {}}

### 2c. (Written) Look at your printed graph. How many nodes have exactly one outgoing edge and one incoming edge? What does that tell you about the structure of this particular dataset (i.e., is there a unique, unambiguous path through it)? Why do the edges not all have the same weight?
- There are 11 nodes with 1 outgoing + 1 incoming edge. (The only two that do not are the starting/ATGG and ending/TATG nodes.) This indicates that the clean_reads file has a single, unique, unambiguous path through it, meaning that there is only one sequence that can be constructed from the k-mers made by the reads in the .txt file. Not all edges have the same weight because weight is the amount of reads that contain that edge/k-mer, which is variable because the reads overlap at different points on the sequence. 