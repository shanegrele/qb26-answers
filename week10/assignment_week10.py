#!/usr/bin/env python3

import sys
import numpy as np
from fasta import readFASTA

#====================#
# Read in parameters (Step 1.1) #
#====================#

# The scoring matrix is assumed to be named "sigma_file" and the 
# output filename is assumed to be named "out_file" in later code

# Parameters needed to run script at the command line
fasta_file = sys.argv[1] #this will be either the DNA or AA. sequence
sigma_file = sys.argv[2] #this will be the scoring matrix
gap_penalty = float(sys.argv[3]) #the gap penalty (-300 for DNA and -10 for AA for week10)
out_file = sys.argv[4] #filename for the final alignment, will be .txt

# Store the sequence ids and sequences
input_sequences = readFASTA(open(fasta_file)) #function from fasta.py
seq1_id, sequence1 = input_sequences[0] #human sequence from the fasta_file
seq2_id, sequence2 = input_sequences[1] #mouse sequence from the fasta_file


# Turn the scoring matrix into a dictionary
fs = open(sigma_file)
sigma = {}
alphabet = fs.readline().strip().split()
for line in fs:
	line = line.rstrip().split()
	for i in range(1, len(line)):
		sigma[(alphabet[i - 1], line[0])] = float(line[i])
fs.close()

#=====================#
# Initialize F matrix (Step 1.2) #
#=====================#

m = len(sequence1) #rows
n = len(sequence2) #columns

#F-matrix that stores optimal preexisting alignments before building to the final alignment
F = np.zeros((m + 1, n + 1))
for i in range(1, m + 1):
    F[i, 0] = F[i - 1, 0] + gap_penalty
for j in range(1, n + 1):
    F[0, j] = F[0, j - 1] + gap_penalty

#=============================#
# Initialize Traceback Matrix (Step 1.2) #
#=============================#

# I asked HOPGPT for help building the 'traceback matrix' here in 1.2, and how to use it when populating both matrices in step 1.3, and it said that it was not possible to use the [i, j] matrix to specify a diagonal move at this step, but that it is included in the traceback for loop when prioritizing sequence alignment.
TB = np.full((m + 1, n + 1), '', dtype=object) #traces back 

TB[0, 0] = 'done'
TB[0, 1:] = 'L' #if there's a gap in sequence 1, move left
TB[1:, 0] = 'U' #if there's a gap in sequence 2, move up


#===================#
# Populate Matrices (step 1.3) #
#===================#

#loop through rows in sequence 1 and columns in sequence 2 in the F-matrix
for i in range(1, m + 1): 
    for j in range(1, n + 1):
        match_score = F[i - 1, j - 1] + sigma[(sequence1[i - 1], sequence2[j - 1])]
        gap_in_seq1 = F[i, j - 1] + gap_penalty
        gap_in_seq2 = F[i - 1, j] + gap_penalty

        best_score = max(match_score, gap_in_seq1, gap_in_seq2) #maximize the score

        if match_score == best_score: #in the event of a tie...
            F[i, j] = match_score
            TB[i, j] = 'D' #diagonal move, sequence alignment is prioritized (see 1.2)
        elif gap_in_seq1 == best_score:
            F[i, j] = gap_in_seq1 #prioritize making a gap in sequence 1
            TB[i, j] = 'L'
        else:
            F[i, j] = gap_in_seq2 #lastly, resolve with a gap in sequence 2
            TB[i, j] = 'U'

#========================================#
# Follow traceback to generate alignment (Step 1.4) #
#========================================#

# The aligned sequences are assumed to be strings named sequence1_aligment
# and sequence2_alignment in later code

sequence1_alignment = ''
sequence2_alignment = ''

i, j = m, n

while TB[i, j] != 'done': #go through the traceback matrix to generate alignments
    direction = TB[i, j]

    if direction == 'D':
        sequence1_alignment = sequence1[i - 1] + sequence1_alignment
        sequence2_alignment = sequence2[j - 1] + sequence2_alignment
        i -= 1
        j -= 1
    elif direction == 'L':
        sequence1_alignment = '-' + sequence1_alignment
        sequence2_alignment = sequence2[j - 1] + sequence2_alignment
        j -= 1
    elif direction == 'U':
        sequence1_alignment = sequence1[i - 1] + sequence1_alignment
        sequence2_alignment = '-' + sequence2_alignment
        i -= 1
        
#=================================#
# Generate the identity alignment (Step 1.5) #
#=================================#

# This is just the bit between the two aligned sequences that
# denotes whether the two sequences have perfect identity
# at each position (a | symbol) or not.

identity_alignment = ''
for i in range(len(sequence1_alignment)):
    if sequence1_alignment[i] == sequence2_alignment[i]:
        identity_alignment += '|'
    else:
        identity_alignment += ' '


#===========================#
# Write alignment to output (Step 1.5) #
#===========================#

# Certainly not necessary, but this writes 100 positions at
# a time to the output, rather than all of it at once.

output = open(out_file, 'w')

for i in range(0, len(identity_alignment), 100):
	output.write(sequence1_alignment[i:i+100] + '\n')
	output.write(identity_alignment[i:i+100] + '\n')
	output.write(sequence2_alignment[i:i+100] + '\n\n\n')

output.close()

#=============================#
# Calculate sequence identity (Step 1.5) #
#=============================#

gaps_seq1 = sequence1_alignment.count('-')
gaps_seq2 = sequence2_alignment.count('-')

matches = identity_alignment.count('|')

percent_identity_seq1 = matches / len(sequence1) * 100
percent_identity_seq2 = matches / len(sequence2) * 100

alignment_score = F[m, n]

#======================#
# Print alignment info (Step 1.5) #
#======================#

# You need the number of gaps in each sequence, the sequence identity in
# each sequence, and the total alignment score

print("Alignment score:", alignment_score)
print("Gaps in sequence 1:", gaps_seq1)
print("Gaps in sequence 2:", gaps_seq2)
print("Percent identity of sequence 1:", percent_identity_seq1)
print("Percent identity of sequence 2:", percent_identity_seq2)