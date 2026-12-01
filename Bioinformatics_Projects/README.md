These are my bioinformatics projects.

NOTES
I've tried to develop my projects as lil modules with proper software practices.
I'm not too familiar with proper software practices but I am learning!
I also need to comment and document a few files - I will do so!

CONTENTS

This folder contains
1.  sequence_alignment
    -   Needleman-Wunsch Global Sequence Aligner
    -   Smith-Waterman Local Sequence Aligner
2.  phylogenetic_tree
    -   Phylogenetic Tree Developer

HOW TO RUN FILES
To run the files, navigate to the Bioinformatics_Projects directory

1. sequence_alignment
python -m sequence_alignment.run_alignment

Note: I've created a pair of dummy test sequences at
sequence_alignment/tests/test_null.fasta


2. phylogenetic_tree
python -m phylogenetic_tree.run_phylogenetic_tree

Note: I've acquired real sequences from the UNIPROT database at
phylogenetic_tree/tests 
e.g. phylogenetic_tree/tests/test_insulin.fasta

