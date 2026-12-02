'''
MSA GENERATOR

(This program contains no AI-generated code - I programmed this myself :) )
'''

from Bio import SeqIO
from phylo_tree.phylo_tree import main_phylogenetic_tree
from .profile_alignment import main_profile_alignment
import math

def recursive_alignment(node, seq_dict):
    if node.left is None and node.right is None:
        seq_name = node.name
        return [seq_name], [str(seq_dict[seq_name])]
    else:
        left_names, left_seqs = recursive_alignment(node.left, seq_dict)
        right_names, right_seqs = recursive_alignment(node.right, seq_dict)
            
        merged_seqs = main_profile_alignment(left_seqs, right_seqs)
        merged_names = left_names + right_names
        
        return merged_names, merged_seqs

def print_alignment(aligned_names, aligned_seqs):
    print("")
    print("ALIGNMENT")
    print("")
    
    block_len = 100
    
    for block in range(math.ceil(len(aligned_seqs[0])/block_len)):
        for i in range(len(aligned_seqs)):
            print(aligned_seqs[i][block * block_len:(block + 1) * block_len], aligned_names[i])
        print("")
    
def main_msa(fasta_file_path, print_all=True):
    seq_dict = {}
    for record in SeqIO.parse(fasta_file_path, "fasta"):
        seq_dict[record.id] = record.seq
        
    tree, newick = main_phylogenetic_tree(fasta_file_path, print_all=True)
    
    if print_all == True:
        print("============================== RUNNING MULTIPLE SEQUENCE ALIGNMENT ==============================")
        
    aligned_names, aligned_seqs = recursive_alignment(tree, seq_dict)
    
    if print_all == True:
        print_alignment(aligned_names, aligned_seqs)
        
    return aligned_seqs
