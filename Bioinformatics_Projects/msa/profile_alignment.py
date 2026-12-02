'''
NEEDLEMAN-WUNSCH GLOBAL PROFILE ALIGNER

(This program contains no AI-generated code - I programmed this myself :) )
'''

from sequence_alignment.global_alignment import (MATCH_SCORE, MISMATCH_SCORE, GAP_SCORE)
import numpy as np

def form_count_profile(profile):
    count_profile = []
    cols = list(zip(*profile))
    
    for position in cols:
        counts = {}
        for residue in position:
            counts[residue] = counts.get(residue, 0) + 1
        count_profile.append(counts)
    return count_profile

def profile_cell_score(column1, column2, Score_gh, Score_gj, Score_ih):
    score1 = Score_gh + column_pair_score(column1, column2)
    score2 = Score_gj + column_gap_score(column2)
    score3 = Score_ih + column_gap_score(column1)

    # determines the maximum score
    final_cell_score = max(score1, score2, score3)
    
    # initialises and fills a list the directions of the preceding cells (d, u, l)
    # that were used to calculate the cell score
    trace_arrow = []
    
    if final_cell_score == score1:
        trace_arrow = ['d'] # diagonal
    elif final_cell_score == score2:
        trace_arrow = ['u'] # upper
    elif final_cell_score == score3:
        trace_arrow = ['l'] # left
  
    return final_cell_score, trace_arrow

def column_pair_score(column1, column2):
    score = 0
    for residue1, count1 in column1.items():
        for residue2, count2 in column2.items():
            if residue1 == "-" and residue2 == "-":
                pair_score = 0
            elif residue1 == "-" or residue2 == "-":
                pair_score= GAP_SCORE
            elif residue1 == residue2:
                pair_score = MATCH_SCORE
            else:
                pair_score = MISMATCH_SCORE
            score += count1 * count2 * pair_score
    return score
     
def column_gap_score(column):
    score = 0
    for residue, count in column.items():
        if residue != '-':
            score += count * GAP_SCORE
    return score
    
def form_profile_matrix(count_profile1, count_profile2):
    gap_column = {"-":1}
    count_profile1 = [gap_column] + count_profile1 # add a gap
    count_profile2 = [gap_column] + count_profile2 # add a gap
    
    # initialises a table of cell scores with a default score of 0    
    df = np.zeros((len(count_profile2), len(count_profile1)))
    
    # initialises a table of directions with a default value of []
    traceback_df = np.empty((len(count_profile2), len(count_profile1)), dtype=object)
    
    for i in range(len(count_profile2)):
        for j in range(len(count_profile1)):
            traceback_df[i, j] = []
    
    # fill in cells
    # changed to enumerate - more pythonic
    # (+ stops giving me the squiggly blue underline)
    for j, element1 in enumerate(count_profile1):
        for i, element2 in enumerate(count_profile2):
            # initialising table
            if i == 0 and j == 0:
                # initialise first cell
                df[i,j] = 0
                traceback_df[i,j] = []
            elif i == 0:
                # initialise the jth element of the first row by adding
                # the gap score of the jth column to the score of the
                # element before (j - 1)
                df[i, j] = df[i, j-1] + column_gap_score(count_profile1[j])
                traceback_df[i, j] = ['l']
            elif j == 0:
                # initialise the ith element of the first column similarly
                df[i, j] = df[i-1, j] + column_gap_score(count_profile2[i])
                traceback_df[i, j] = ['u']
            else: # determine value of cell ij in both tables using cell_score()
                score, trace_value = profile_cell_score(count_profile1[j],
                                                        count_profile2[i],
                                                        df[i-1, j-1],
                                                        df[i-1, j],
                                                        df[i, j-1])
                df[i, j] = score
                traceback_df[i, j] = trace_value
    return df, traceback_df

def single_path_traceback(traceback_matrix):
    i = len(traceback_matrix) - 1
    j = len(traceback_matrix[0]) - 1
    
    path = []
    
    while i > 0 or j > 0:
        arrow = traceback_matrix[i][j][0]
        path.append((i, j, arrow))
        
        if arrow == 'd':
            i -= 1
            j -= 1
        elif arrow == 'u':
            i -= 1
        else:
            j -= 1
        
    path.reverse()
    return path
        

    
def form_profile_alignments(profile1, profile2, traceback):
    aligned_profile = [""] * (len(profile1) + len(profile2))
    offset = len(profile1)
    
    for i, j, step in traceback:
        # added a gap column - therefore the columns in the profile and the columns
        # in the traceback matrix are off by one. subtract 1 from i & j to convert
        # traceback matrix indices into profile indices
        col1 = j - 1
        col2 = i - 1
        if step is None:
            continue
        elif step == 'd':
            aligned_profile = add_col_to_profile(aligned_profile, profile1, 0, col1)
            aligned_profile = add_col_to_profile(aligned_profile, profile2, offset, col2)
        elif step == 'u':
            aligned_profile = add_col_to_profile(aligned_profile, profile1, 0, "-")
            aligned_profile = add_col_to_profile(aligned_profile, profile2, offset, col2)
        elif step == 'l':
            aligned_profile = add_col_to_profile(aligned_profile, profile1, 0, col1)
            aligned_profile = add_col_to_profile(aligned_profile, profile2, offset, "-")
    return aligned_profile

def add_col_to_profile(full_profile, profile, offset, col):
    for seq_num, sequence in enumerate(profile):
        if col == "-":
            full_profile[seq_num + offset] += "-"
        else:
            full_profile[seq_num + offset] += sequence[col]        
    return full_profile

def main_profile_alignment(profile1, profile2):
    count_prof_1 = form_count_profile(profile1)
    count_prof_2 = form_count_profile(profile2)
    
    alignment_matrix, traceback_matrix = form_profile_matrix(count_prof_1, count_prof_2)
    traceback = single_path_traceback(traceback_matrix)
    aligned_profile = form_profile_alignments(profile1, profile2, traceback)
        
    return aligned_profile