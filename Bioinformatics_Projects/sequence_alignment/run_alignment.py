'''
RUN ALIGNMENTS

This is a wrapper script that allows me to run
my alignments as a standalone program instead of as an element
in a bioinformatics pipeline.

Notes
-   Need to add better error handling - to all of my files.
'''

from Bio import SeqIO
from .global_alignment import main_global_alignment
from .local_alignment import main_local_alignment

def main_run_alignment():
    """
    This function runs my alignments
    It takes the following user inputs
    -   fasta file path
    -   find_all_alignments (whether the program should find all or just one alignment)
    -   global_or_local (whether to run global or local sequence alignment)
    """
    records = []
    file_path = input("FASTA File Path: ")
    
    for record in SeqIO.parse(file_path, "fasta"):
        records.append(record.seq)
    
    max_alignments_input = input("Maximum number of alignments found (enter a number or None to find all alignments): ")
    if max_alignments_input.lower() == "none":
        max_alignments = None
    else:
        try:
            max_alignments = int(max_alignments_input)
        except ValueError:
            print("ERROR: Invalid Input")
            return
        
    global_or_local_input = input("Global or Local Alignment? (glob/loc) ")
    
    if global_or_local_input == 'glob':
        main_global_alignment(records[0], records[1], max_alignments=max_alignments, print_all=True)
    elif global_or_local_input == 'loc':
        main_local_alignment(records[0], records[1], max_alignments=max_alignments, print_all=True)
    else:
        print("ERROR: Invalid Input")
        return
    
    
main_run_alignment()