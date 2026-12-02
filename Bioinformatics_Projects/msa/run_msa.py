from .msa import main_msa

def main_run_msa():
    fasta = input("Fasta File Path: ")
    main_msa(fasta, print_all=True)
    
main_run_msa()

# python -m msa.run_msa