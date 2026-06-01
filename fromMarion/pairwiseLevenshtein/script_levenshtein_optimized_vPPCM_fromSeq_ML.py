import Levenshtein
import sys
import re
import time
import pandas as pd
import numpy as np

start = time.time()

infile_1=sys.argv[1]
infile_2=sys.argv[2]
output_file_path=sys.argv[3]
if len(sys.argv) > 4 :
    fromSeq=int(sys.argv[4])
else:
    fromSeq=-1
    
# Function to compute Levenshtein distance
def compute_levenshtein_distance(seq1, seq2):
    return Levenshtein.distance(seq1, seq2)

# Function to generate cyclic permutations of a sequence
def cyclic_permutations(sequence):
    rotations = []
    for i in range(len(sequence)):
        rotated_seq = sequence[i:] + sequence[:i]
        rotations.append(rotated_seq)
    return rotations


# Function to generate cyclic permutations of a sequence
def cyclic_permutations_opt(sequence, nChar):
    rotations = []
    for i in range(nChar):
        rotated_seq = sequence[i:] + sequence[:i]
        rotations.append(rotated_seq)
    return rotations

def reverse_complement(seq):
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'} 
    bases = list(seq) 
    bases = [complement[base] for base in bases] 
    return ''.join(reversed(bases))
    def reverse_complement(s):
        return complement(reversed(s[::-1]))

# Function to extend sequence up to N char
def extendMotif(seq, n):
    seqExt = seq
    n = int(n)
    while len(seqExt) < n:
        seqExt = seqExt + seq
    return seqExt[:n]
    #return seqExt[:(n-1)]

#print("Reverse Complement:")
#print(reverse_complement("TCGGGCCC"))

# Read sequences from the first tabular TXT file
file_path_1 = infile_1 # Replace with the path to your first input file
sequences_1 = {}
with open(file_path_1, 'r') as file:
    for line in file:
        line = line.strip().split('\t')
        if len(line) >= 2:
            sequence_name, sequence = line[0], line[1]
            sequences_1[sequence_name] = sequence
        else:
            print(f"Skipping line: {line}")

print(str(time.time()-start))

# Read sequences from the second tabular TXT file
file_path_2 = infile_2 # Replace with the path to your first input file
sequences_2 = {}
with open(file_path_2, 'r') as file:
    for line in file:
        line = line.strip().split('\t')
        if len(line) >= 2:
            sequence_name, sequence = line[0], line[1]
            sequences_2[sequence_name] = sequence
        else:
            print(f"Skipping line: {line}")

print(str(time.time()-start))
# Read Least Common Motifs (PPCM in french)
df = pd.read_csv("all_ppcms_upTo2kb.csv", sep=",", usecols = ['ppcm_2kbMax'], engine="pyarrow")
lcm = np.reshape(df["ppcm_2kbMax"], (2000, 2000))

print(str(time.time()-start))

# Create a list to store the results
results = []
with open(output_file_path, 'w') as output_file:
# Compute and store the shortest Levenshtein distance for each pair-wise comparison
    for name_1, seq1 in sequences_1.items():
        i = int(re.sub(">seq_","",name_1))
        if fromSeq >= 0 and i < fromSeq:
            continue
        l_1=len(seq1)
        for name_2, seq2 in sequences_2.items():
            j = int(re.sub(">seq_","",name_2))
            # Calculate Levenshtein distance for all cyclic permutations of seq2
            if (j > i) : 
                l_2=len(seq2)
                l_lcm = int(lcm[l_1-1, l_2-1])
                seq1_ext = extendMotif(seq1, l_lcm)
                seq2_ext = extendMotif(seq2, l_lcm)

                seq2_rotations = cyclic_permutations(seq2_ext)
                seq2_rc = extendMotif(reverse_complement(seq2),l_lcm)
                seq2_rotations_rc = cyclic_permutations(seq2_rc)
                final_list = list(set(seq2_rotations) | set(seq2_rotations_rc))

                min_distance = float('inf')
                n = 1
                for rotated_seq2 in final_list:
                    distance = compute_levenshtein_distance(seq1_ext, rotated_seq2)
                    if (distance < min_distance):
                        minSeqRotated=rotated_seq2
                        idRotated=n
                    n = n + 1    
                    min_distance = min(min_distance, distance)
                curtime=time.time()-start
                output_file.write(name_1 + "\t" + name_2 + "\t" + str(min_distance) + "\t" + str(100*min_distance/l_lcm) + "\t" + str(curtime) + "\t" + str(l_1) + "\t" + str(l_2) + "\t" + str(l_lcm) + "\n")
        output_file.flush()

output_file.close()
print(f"Results written to {output_file_path}")

end = time.time()
print(end - start)


