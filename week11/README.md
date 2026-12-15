# Week 11 README

## Part1: From Reads to K-mers:

### 1c. (Written, 2-3 sentences) Why do we break reads into k-mers instead of just trying to find overlaps between the full-length reads directly? Hint: think about computational cost with millions of reads.

- When finding overlaps between full-length reads directly, every full-length read is compared to every other, and as the amount of reads increases, the number of comparisons required grows by the square of the number of reads-- this quickly become unfeasible when there are millions of reads. However, when reads are broken into k-mers with overlapping prefixes and suffixes, a dictionary lookup can be used to match k-1mers(nodes), thereby only increasing the amount of comparisons linearly as the number of reads increases.

## Part2: Building the De Bruijn Graph:

### 2b. Run your function on all_kmers from Part 1b and print the resulting graph.

- *at the command line: python week11_assigment.py clean_reads.txt 5*
- *output at the terminal:*
  - {'ATGG': {'TGGC': 1}, 'TGGC': {'GGCG': 1}, 'GGCG': {'GCGT': 2}, 'GCGT': {'CGTG': 1}, 'CGTG': {'GTGC': 2}, 'GTGC': {'TGCA': 1}, 'TGCA': {'GCAC': 2}, 'GCAC': {'CACG': 2}, 'CACG': {'ACGT': 3}, 'ACGT': {'CGTA': 3}, 'CGTA': {'GTAT': 2}, 'GTAT': {'TATG': 1}, 'TATG': {}}
  - *see also: clean_reads.png*

### 2c. (Written) Look at your printed graph. How many nodes have exactly one outgoing edge and one incoming edge? What does that tell you about the structure of this particular dataset (i.e., is there a unique, unambiguous path through it)? Why do the edges not all have the same weight?

- There are 11 nodes with 1 outgoing + 1 incoming edge. (The only two that do not are the starting/ATGG and ending/TATG nodes.) This indicates that the clean_reads file has a single, unique, unambiguous path through it, meaning that there is only one sequence that can be constructed from the k-mers made by the reads in the .txt file. Not all edges have the same weight because weight is the amount of reads that contain that edge/k-mer, which is variable because the reads overlap at different points on the sequence.

## Part3: Reconstructing the Genome:

### 3b. Run your function and print the reconstructed sequence. Does it match a sequence you could have guessed by eye from the original reads?

- *at the command line: python week11_assignment.py clean_reads.txt 5*
- *output at the terminal:*
  - *for start_node*: ATGG
  - *for walk_graph*: ATGGCGTGCACGTATG
- Maybe. Looking at the reads in clean_reads.txt, I probably could've made 'alignments', but this sequence initially seemed circular to me (although it would not be read as such based on this genome assembly script), so I wouldn't've known where to start. I may have arbitrarily chosen to start at either the first line or at an 'ATG' sequence (because it's the start codon). The 'overlapping' 'ATG', however, is only an overlap of 3, not enough for a k-mer, and is ignored when this assembly is done computationally.

## Part4: When Assembly Gets Hard:

### 4a. Run your code on this set of reads. When you visualize the De Bruijn graph for these reads (k=5), you should find that two nodes has two outgoing edges instead of one — this is the signature of a repeat in the genome that is longer than k-1.

- *at the command line: python week11_assigment.py repeat_reads.txt 5*
- *output at the terminal:*
  - {'CAAT': {'AATT': 1}, 'AATT': {'ATTC': 2, 'ATTG': 2}, 'ATTC': {'TTCG': 3}, 'TTCG': {'TCGG': 5}, 'TCGG': {'CGGA': 6}, 'CGGA': {'GGAT': 4, 'GGAA': 1}, 'GGAT': {'GATC': 5}, 'GATC': {'ATCT': 3}, 'ATCT': {'TCTT': 3}, 'TCTT': {'CTTT': 1}, 'CTTT': {'TTTC': 2}, 'TTTC': {'TTCG': 2}, 'GGAA': {'GAAT': 2}, 'GAAT': {'AATT': 2}, 'ATTG': {'TTGG': 1}, 'TTGG': {}}
  - *see also: repeat_reads.png*

### 4b. (Written) Find a valid sequence that could be represented by this graph. Is it the only one? Why or why not?

- One possible sequence involves this loop:
  - *CAAT-AATT-ATTC-TTCG-TCGG-CGGA-GGAT-GATC-ATCT-TCTT-CTTT-TTTC-TTCG-TCGG-CGGA-GGAA-GAAT-AATT-ATTG-TTGG*
  - *result:* CAATTCGGATCTTTCGGAATTGG
- Because there are multiple complete 'loops' within the 'walk', it is possible to instead first walk the loop towards the far left of the DeBruijn graph (which contains the GAAT node), then repeat through that loop before reaching the top right loop (which contains the TTTC node). While this is also valid (and produces CAATTCGGAATTCGGATCTTTCGGAATTGG), it is less parsimonious and constructs more assumed repeats when creating one sequence from these reads that don't just produce one possible alignment. There is more than one valid sequence, but each 'walk' shares enough nodes (TTCGGA) that those nodes + the letters on the sides of those nodes is longer than the length of any one read, so the 'correct' 'exit' (either *CGGA-\>GGAT* or *CGGA-\>GGAA*) cannot be determined here. *[I found these paths manually, and used HOPGPT to compare to repeat_reads.png and make sure there weren't any typos with my sequences].*

### 4c. (Written, 2-3 sentences) If you were an assembler developer, name one way you could reduce this ambiguity (e.g., something about read length, k-mer size, or paired-end information — one sentence of informed speculation is fine).

- A genome assembler could maybe use both the k-mers to keep the computational cost low and construct a sequence from overlapping reads, while also using paired-end sequencing to break ties between possible paths. Although library preparation would be more expensive, the advantage of paired–end here is that it can estimate sequence length/distance.
