# Bioinformatics Projects

These are my bioinformatics projects.

I've tried to develop my projects as modules with proper software practices - I am not too familiar with these practices but I am learning!

## Contents

This folder contains
1.  sequence_alignment
    -   Needleman-Wunsch Global Sequence Aligner
    -   Smith-Waterman Local Sequence Aligner
2.  phylo_tree
    -   Phylogenetic Tree Developer
    -   Phylogenetic Tree Developer Using C (note - does not free malloced memory)
3. msa
    -   Multiple Sequence Alignment Developer
    -   Global Profile Aligner

## How To Run Files

To run the files, navigate to the Bioinformatics_Projects directory

1. **sequence_alignment**

`python -m sequence_alignment.run_alignment`

2. **phylo_tree**

`python -m phylo_tree.run_phylo_tree`  
`python -m phylo_tree.phylo_tree_c.run_phylo_tree_c`

3. **msa**

`python -m msa.run_msa`  

## Test Sequences 
I have included test sequences in `tests` folder - these include both random sequences (`test_null*` files) and sequences from protein/DNA databases. They can be accessed via `tests/test_*.fasta`

Examples :  
* `tests/test_null_pair.fasta`
* `tests/test_myoglobin.fasta`
* `tests/test_insulin.fasta`

## Future Updates
*   **General**: Comment more extensively (+ function docstrings + header strings)
*   **General**: Improve all my algorithms to make them more similar to legitimate bioinformatics tools - e.g. able to handle larger genomes (BLAST)
*   **General**: Pad tables
*   **Sequence Alignment**: Add BLOSUM/PAM scoring matrices - add ability for user to input whether the sequence is protein or DNA
*   **Sequence Alignment**: Implement gap opening vs gap extension penalties
*   **Sequence Alignment**: Research (& implement) faster heuristic sequence alignment (to align large sequences)
*   **Phylogenetic Tree**: Free malloced memory
*   **MSA**: Implement consensus sequence!

## Future Projects
*   **Analysing Microarrays** (test on yeast cell cycle micro-arrays)
    *   Differential Gene Expression
    *   Hierarchical Clustering (Using UPGMA?) (K-means?)
*   **Sequence Assembly**
    *   De Bruijns Graphs?
    *   Greedy Method?
*   **Neural Networks**
*   **Hidden Markov Models**
*   **Secondary Structure Prediction**
    *   Garnier-Osguthorpe-Robson (GOR) algorithm
    *   Machine Learning Models
*   **Coalescent Theory** (Unsure how it works + its complexity - must research)
*   **Personal Website**
    *   Bioinformatics Projects (Interactive)
    *   Microbiology Photos (Annotated + including meta-data - pond sample number, location, common microorganisms etc.)