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
2.  phylo_tree
    -   Phylogenetic Tree Developer
    -   Phylogenetic Tree Developer (Using C)

HOW TO RUN FILES
To run the files, navigate to the Bioinformatics_Projects directory

1. sequence_alignment
python -m sequence_alignment.run_alignment

Note: I've created a pair of dummy test sequences at
sequence_alignment/tests/test_null.fasta


2. phylo_tree

python -m phylo_tree.run_phylo_tree
python -m phylo_tree.phylo_tree_c.run_phylo_tree_c

Note: I've acquired real sequences from the UNIPROT database at
-   phylo_tree/tests 
-   ./phylo_tree/tests (if you are using phylo_tree_c)

e.g. phylo_tree/tests/test_insulin.fasta

