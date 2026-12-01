'''
RUN PHYLOGENETIC TREE

This is a wrapper script that allows me to run
my phylogenetic tree as a standalone program instead of as an element
in a bioinformatics pipeline.
'''

from .phylogenetic_tree import main_phylogenetic_tree

def main_run_phylogenetic_tree():
    fasta = input("Fasta File Path: ")
    main_phylogenetic_tree(fasta, print_all=True)

main_run_phylogenetic_tree()
    