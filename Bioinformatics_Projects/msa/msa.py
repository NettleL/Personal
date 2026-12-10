'''
MSA GENERATOR

(This program contains no AI-generated code - I programmed this myself :) )

Note
-   I use Zappo coloring scheme for proteins, which differentiates amino
    acids based on physicochemical properties.
-   I use UGENE coloring scheme for nucleic acids.
'''

from Bio import SeqIO
from phylo_tree.phylo_tree import main_phylogenetic_tree
from .amino_acid_dict import AMINO_ACID_INFO, NUCLEIC_ACID_INFO
from .profile_alignment import main_profile_alignment
import math
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
import numpy as np
from pathlib import Path

def recursive_alignment(node, seq_dict):
    if node.left is None and node.right is None:
        seq_name = node.name
        return [seq_name], [str(seq_dict[seq_name])]
    else:
        left_names, left_seqs = recursive_alignment(node.left, seq_dict)
        right_names, right_seqs = recursive_alignment(node.right, seq_dict)
            
        merged_seqs = main_profile_alignment(left_seqs, right_seqs)
        merged_names = left_names + right_names
        
        return merged_names, merged_seqs

def print_alignment(aligned_names, aligned_seqs):
    print("")
    print("ALIGNMENT")
    print("")
    
    block_len = 100
    
    for block in range(math.ceil(len(aligned_seqs[0])/block_len)):
        for i, seq in enumerate(aligned_seqs):
            print(seq[block * block_len:(block + 1) * block_len], aligned_names[i])
        print("")
        
def plot_alignment(aligned_names, aligned_seqs, seq_type):
    blocks = []
    colors = []
    
    block_len = 100
    row_height = 0.25
    font_size = 9
        
    seq_len = len(aligned_seqs[0])
    seq_no = len(aligned_seqs)
    block_no = math.ceil(seq_len/block_len)
    
    fig_height = block_no * seq_no * row_height
    fig, axes = plt.subplots(block_no, 1, figsize=(15, fig_height), layout="constrained")
    if block_no == 1:
        axes = [axes]
    
    for i, ax in enumerate(axes):
        start = i * block_len
        end = start + block_len
        
        block = []
        colors = np.ones((seq_no, block_len, 3))
        
        ax.block = block
        ax.block_no = start
        
        for j, seq in enumerate(aligned_seqs):
            line = list(seq[start:end])
            block.append(line)
            for k, char in enumerate(line):
                colors[j, k] = to_rgb(plot_colors(char, seq_type))
        
        ax.imshow(colors, aspect="auto")
        
        for j, line in enumerate(block):
            for k, char in enumerate(line):
                ax.text(k, j, char, ha="center", va="center", fontsize=font_size)
        
        ax.set_yticks(range(seq_no))
        ax.set_yticklabels(aligned_names, fontsize=font_size)
        xticks = np.arange(0, len(block[0]), 10)
        ax.set_xticks(xticks)
        ax.set_xticklabels(xticks + start + 1, fontsize=font_size)
        ax.xaxis.tick_top()
    
    if seq_type == "prot":
        fig.canvas.mpl_connect("motion_notify_event", plot_hover_label_prot)
    else:
        fig.canvas.mpl_connect("motion_notify_event", plot_hover_label_nuca)
        
    fig.canvas.manager.set_window_title("MSA")
    save_plot(fig)
    
    plt.show()

def save_plot(fig):
    output_dir = Path("msa/output")
    output_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_dir / "msa_output.svg", bbox_inches="tight")
    
def plot_colors(residue, seq_type):
    residue = residue.upper()
    if seq_type == "prot":
        if residue in ["I", "L", "V", "A", "M"]:
            color = "#fd7878"
        elif residue in ["F", "W", "Y"]:
            color = "#f4a15c"
        elif residue in ["K", "R", "H"]:
            color = "#0070c0"
        elif residue in ["D", "E"]:
            color = "#bd0000"
        elif residue in ["S", "T", "N", "Q"]:
            color = "#08c81a"
        elif residue in ["P", "G"]:
            color = "#ca0aca"
        elif residue in ["C"]:
            color = "#ffff00"
        else:
            color = "#ffffff"
    else:
        if residue == "A":
            color = "#fdff88"
        elif residue == "T":
            color = "#ff9ab1"
        elif residue == "G":
            color = "#49ace4"
        elif residue == "C":
            color = "#6dfa63"
        else:
            color = "#ffffff"
    return color

def plot_hover_label_prot(event):
    # event - a datapacket created by matplotlib when 
    # mouse is moved
    
    ax = event.inaxes
    if ax is None or ax.figure.canvas.toolbar is None:
        return
    ax.figure.canvas.toolbar.set_message("")
    
    if event.xdata is None or event.ydata is None:
        return
    
    col = int(round(event.xdata))
    row = int(round(event.ydata))
    
    if row < 0 or col < 0:
        return
    
    try:
        residue = ax.block[row][col]        
        # length of longest possible string (assuming 4-digit column number max)
        # [1234] {Isoleucine} ({I}) | {Aliphatic / Hydrophobic}
        max_len = 53
        block_no = ax.block_no
        if residue == "-":
            label = f"[{block_no + col + 1}] Gap"
        else:
            name, group = AMINO_ACID_INFO[residue]
            label = f"[{block_no + col + 1}] {name} ({residue}) | {group}"
        ax.figure.canvas.toolbar.set_message(label)
            
    except (IndexError, KeyError):
        return
    
def plot_hover_label_nuca(event):
    # event - a datapacket created by matplotlib when 
    # mouse is moved
    
    ax = event.inaxes
    if ax is None or ax.figure.canvas.toolbar is None:
        return
    ax.figure.canvas.toolbar.set_message("")
    
    if event.xdata is None or event.ydata is None:
        return
    
    col = int(round(event.xdata))
    row = int(round(event.ydata))
    
    if row < 0 or col < 0:
        return
    
    try:
        residue = ax.block[row][col]        
        # length of longest possible string (assuming 4-digit column number max)
        # [1234] {Isoleucine} ({I}) | {Aliphatic / Hydrophobic}
        max_len = 53
        block_no = ax.block_no
        if residue == "-":
            label = f"[{block_no + col + 1}] Gap"
        else:
            name = NUCLEIC_ACID_INFO[residue]
            label = f"[{block_no + col + 1}] {name} ({residue})"
        ax.figure.canvas.toolbar.set_message(label)
            
    except (IndexError, KeyError):
        return

def main_msa(fasta_file_path, seq_type, print_all=True):
    seq_dict = {}
    for record in SeqIO.parse(fasta_file_path, "fasta"):
        seq_dict[record.id] = record.seq
        
    tree, newick = main_phylogenetic_tree(fasta_file_path, print_all=True)
    
    if print_all == True:
        print("============================== RUNNING MULTIPLE SEQUENCE ALIGNMENT ==============================")
        
    aligned_names, aligned_seqs = recursive_alignment(tree, seq_dict)
    
    if print_all == True:
        print_alignment(aligned_names, aligned_seqs)
        plot_alignment(aligned_names, aligned_seqs, seq_type)
    return aligned_seqs
