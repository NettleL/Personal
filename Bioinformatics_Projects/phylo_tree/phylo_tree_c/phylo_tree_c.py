'''
PHYLOGENETIC TREE C

I initially began this project because I was learning linked lists in C
in my COMP1511 course, and I thought I could apply it in my own projects!
Therefore I wrote my node-handling in C initially, and developed a phylogenetic
tree that used C.

Later, I decided to rewrite my UPGMA code in python so it is easier to expand 
my phylogenetic tree developer into a pipeline (e.g. generating MSAs) so I have relegated
the C-based phylogenetic tree into its own folder - I do not intend to use this program 
as part of a pipeline

However I am very glad I did it - I learned a lot about C and it was quite incredibly fun!
'''

from .dist_matrix_c import main_dist_matrix

# to run upgma.c
import subprocess
import os
from pathlib import Path

# to convert node ids to names in the Newick tree
import re

# for ascii tree visualisation
from Bio import Phylo
from io import StringIO


# TO DO
# implement error handling!!
# comment

def run_upgma(matrix):
    current_dir = Path(__file__).resolve().parent
    upgma_file_path = current_dir / "upgma.c"
    upgma_exe = current_dir / "upgma.exe"
    
    try:
        subprocess.run(["gcc", str(upgma_file_path), "-o", str(upgma_exe)], capture_output=True, check=True)
        
        result = subprocess.run([str(upgma_exe)] + matrix, capture_output=True, text=True)
        print(result.stderr)
        
        print("----")
        newick = result.stdout.strip()
        return newick
    except subprocess.CalledProcessError as error:
        print("Failed due to following error: ")
        print(error.stderr)
    
    finally:
        if upgma_exe.exists():
            upgma_exe.unlink()
    

def add_names_to_newick(newick, records):
    named_newick = newick
    
    for index, (name, seq) in records.items():
        named_newick = re.sub(rf'(?<=[(,]){index}(?=:)', name, named_newick)
        # magic!!
        # lookbehind - thing ? before <= the match must be ( or ,
        # index you're looking for
        # lookforward - thing ? after match must be :
        
    return named_newick
    
def main_phylogenetic_tree(fasta_file_path, print_all=True):
    if print_all == True:
        print("""
            
            ============================== CREATING DISTANCE MATRIX ============================== 
        
        """)
    matrix, records = main_dist_matrix(fasta_file_path, print_all)
    
    if print_all == True:
        print("""
            
            ============================== RUNNING UPGMA ============================== 
        
        """)
    newick = run_upgma(matrix)
    named_newick = add_names_to_newick(newick, records)
    
    if print_all == True:
        print("")
        print(named_newick)
        print("")
        Phylo.draw_ascii(Phylo.read(StringIO(named_newick), "newick"), column_width=140)
        # changed column_width to 140 (default 80?) so
        # tree is wider/branch lengths stretched out (proportions remain the same)
        # so even short branches are moderately visible
    
    return named_newick