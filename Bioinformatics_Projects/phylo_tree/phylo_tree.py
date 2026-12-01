from .dist_matrix import main_dist_matrix
from .upgma import main_upgma

# for ascii tree visualisation
from Bio import Phylo
from io import StringIO

def main_phylogenetic_tree(fasta_file_path, print_all=True):
    if print_all == True:
        print("""
            
            ============================== CREATING DISTANCE MATRIX ============================== 
        
        """)
    matrix, records = main_dist_matrix(fasta_file_path, print_all)
    record_names = []
    for value in records.values():
        record_names.append(value[0])
        
    if print_all == True:
        print("""
            
            ============================== RUNNING UPGMA ============================== 
        
        """)
        
    root, newick = main_upgma(matrix, record_names)
    
    if print_all == True:
        print("")
        print(newick)
        print("")
        Phylo.draw_ascii(Phylo.read(StringIO(newick), "newick"), column_width=140)
        # changed column_width to 140 (default 80?) so
        # tree is wider/branch lengths stretched out (proportions remain the same)
        # so even short branches are moderately visible
    
    return root, newick