from .msa import main_msa

def main_run_msa():
    fasta = input("Fasta File Path: ")
    seq_type = input("Sequence Type (prot/nuca): ") # protein / nucleic acid
    main_msa(fasta, seq_type, print_all=True)
    
main_run_msa()

# python -m msa.run_msa