from .dist_matrix import *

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
        if upgma_exe.exists:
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