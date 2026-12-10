'''
SMITH-WATERMAN LOCAL SEQUENCE ALIGNER

I developed this smith-waterman algorithm!

I began developing this program after learning how to manually locally align two sequences in my UNSW BINF2010 lecture!
(Thank you to the BINF2020 Lecturers + Tutors!)

Notes
-   It is a bit slow + can only align short sequences. 
    It can comfortably align approx. 100-residue sequences but I haven't tested the limits of my program.
-   This program can either return all optimal alignments or a single alignment
-   This uses a simple scoring system and aligns any sequence (not just nucleic acids/proteins).
    I want to try implementing matrices like BLOSUM and PAM!

(This program contains no AI-generated code - I programmed this myself :) )
'''

import time
import numpy as np
import matplotlib.pyplot as plt

# constants
# note: maybe later add the ability for the user to change these constants??
MATCH_SCORE = 1
MISMATCH_SCORE = -1
GAP_SCORE = -2

# CHANGED
# using bitmasks - each traceback cell has a score
# the nth bit in the 3-bit number (0 or 1)
# represents whether the nth direction (diagonal/up/left) is
# saved on the traceback cell or not
DIAGONAL = 1    # 001
UP = 2          # 010
LEFT = 4        # 100

MAX_ALIGNMENT_DEFAULT = 10
TIMEOUT_DEFAULT = 60

def cell_score(residue1, residue2, Score_gh, Score_gj, Score_ih, max_alignments):
    '''
    Determines the score for each cell in the score matrix
    The score of cell_ij is dependent on the scores of the cells preceding it
    
    Note
        - s_ij (lowercase) = score for aligning only aᵢ with bⱼ (match or mismatch)
        - S_ij (uppercase) = score of optimal alignment of a₁..aᵢ with b₁..bⱼ -> i.e. a preceding cell
    
    Note on Parameters:
    (g refers to position i-1 and h refers to position j-1)
        - Score_gh: score of cell i-1, j-1
        - Score_gj: score of cell i-1, j
        - Score_ih: score of cell i, j-1
    
    Three scores are calculated and the maximum score is used
        1. Score_gh + s_ij (match/mismatch):            dependent on the score of the diagonal (upper left) cell (d)
        2. Score_gj + GAP_SCORE (gap in alignment 1):   dependent on the score of the upper cell (u)
        3. Score_ih + GAP_SCORE (gap in alignment 2):   dependent on the score of the left cell (l)
    However if the maximum is less than 0, the cell score is assigned 0
    If the score is 0, the alignment ends, so the preceding cells were not used
    
    Note that out of the three score calculations, the maximum score may come from multiple scores
    
    For a given cell, it returns the cell score and a list of the preceding cells (d, u, l) that were used to calculate it
    '''
    
    # calculating scores
    if residue1 == residue2:
        sij = MATCH_SCORE
    else:
        sij = MISMATCH_SCORE

    score1 = Score_gh + sij
    score2 = Score_gj + GAP_SCORE
    score3 = Score_ih + GAP_SCORE

    # determines the maximum
    final_cell_score = max(0, score1, score2, score3)
    
    # initialises and fills a list the directions of the preceding cells (d, u, l)
    # that were used to calculate the cell score
    
    # CHANGED
    trace_arrow = 0
    if final_cell_score > 0: # if cell score is less than 0, no direction is added
        if max_alignments == 1:
            if final_cell_score == score1:
                trace_arrow = DIAGONAL
            elif final_cell_score == score2:
                trace_arrow = UP
            elif final_cell_score == score3:
                trace_arrow = LEFT
        else:
            if final_cell_score == score1:
                trace_arrow |= DIAGONAL # diagonal
            if final_cell_score == score2:
                trace_arrow |= UP # upper
            if final_cell_score == score3:
                trace_arrow |= LEFT # left
                
    return final_cell_score, trace_arrow

def form_matrix(sequence1, sequence2, max_alignments):
    '''
    Given two sequences,
        1. Converts the sequences to a list of residues, adding a gap at the start
        2. Creates two dataframes
            a. a cell alignment score table
            b. a traceback table (which contains the directions of the preceding cells used to determine that cells score)
        3. Fills in the cells of both dataframes
        4. Returns both sequences and both dataframes
    '''
    
    residues1 = ['-'] + list(sequence1) # add a gap
    residues2 = ['-'] + list(sequence2) # add a gap
    len_residues1 = len(residues1) # CHANGED
    len_residues2 = len(residues2)
        
    # initialises a table of cell scores with a default score of 0
    # note: don't use residues - so index + column vals are unique    
    df = np.zeros((len_residues2, len_residues1), dtype=np.int32) # CHANGED
    
    # initialises a table of directions with a default value of []
    traceback_df = np.zeros((len_residues2, len_residues1), dtype=np.uint8) # CHANGED
    
    # fill in cells
    for j in range(len_residues1):
        for i in range(len_residues2):
            # initialise table - if i or j = 0, use initialising values
            # smith-waterman - initialise to 0
            if i == 0 or j == 0:
                df[i, j] = 0
                traceback_df[i, j] = 0
            else: # determine value of cell ij in both tables using cell_score()
                score, trace_value = cell_score(residues1[j],
                                                residues2[i],
                                                df[i-1, j-1],
                                                df[i-1, j],
                                                df[i, j-1],
                                                max_alignments)
                df[i, j] = score
                traceback_df[i, j] = trace_value
    return residues1, residues2, df, traceback_df

def total_traceback(alignment_matrix, traceback_matrix, max_alignments, timeout):
    '''
    Using the traceback matrix
    1. Determines the endpoint which the traceback starts from (maximum value)
    2. Runs a total traceback (using single_traceback() function)
    and adds the traceback path to the list of final paths
    3. Returns the list of final paths
    
    Note: smith-waterman - need alignment matrix as well as traceback matrix (needleman-wunsch) - to find maximum values
    '''
    
    # note: dont use dictionary for storing tracebacks
    final_paths = []
    
    # determines list of endpoints to start traceback from (smith-waterman - maximum score)
    max_value = alignment_matrix.max()
    if max_value == 0:
        return []
    
    #note: need asterisk for argument unpacking
    max_positions = list(zip(*np.where(alignment_matrix == max_value)))
    
    # runs a traceback from each max_point
    for max_i, max_j in max_positions:
        state = {
            "max_alignments": max_alignments,
            "paths_found": 0,
            "start_time": time.time(),
            "timeout": timeout,
            "timeout_triggered": False
        }
        if max_alignments == 1:
            paths = single_path_traceback(max_i, max_j, alignment_matrix, traceback_matrix)
        else:
            paths = single_traceback(max_i, max_j, alignment_matrix, traceback_matrix, state)
        
        
        if state["timeout_triggered"]:
            print(f"WARNING: Traceback timeout reached ({state['timeout']}s). Returned {state['paths_found']} alignments.")
        
        # adds reversed path to final_paths
        for path in paths:
            final_paths.extend([path[::-1]])

    return final_paths

def single_traceback(i, j, alignment_matrix, traceback_matrix, state, current_path=None):
    '''
    Recursively implements a traceback through the traceback_matrix to find all possible alignments.
    
    The function uses the values (d, u, l) of cell_ij in the traceback matrix.
    If this is the first call/use of the function (no current_path is provided), the current_path is initialised.
    Otherwise - i.e. when single_traceback() is recursively called within the function - the function uses the given current_path
    
    If the path is complete (smith-waterman - cell value = 0), the function returns the current_path as one finished traceback route.
    
    Otherwise, the function traces back (using directions d, u, l) to a previous cell,
    appends this movement to the current_path, and calls this function again with the new updated path.
    Therefore, if there are multiple arrows, the function recursively calls itself multiple times (once for each arrow),
    making multiple new paths (if these new paths have multiple arrows, the function recursively calls itself, making more paths e.tc.)
    until all possible paths have been traced. Once all the paths are finished (i, j = 0, 0), the function appends them to the list of paths.
    
    Therefore, while the function traces back one step at a time, when it is called by total_traceback(), it recursively calls itself multiple times
    until it and returns a list of all possible paths (where each path is a list of tuples).
    
    Note on variables:
    - current_path contains the traceback path of one single branch of the recursion
    - once the path is complete, it is returned (to single_traceback(), which called itself) and adds to paths
    - finally, the list of paths is returned to total_traceback()
    
    Note: Quite difficult :(( - never wrote this type of recursion before
    '''
    
    # CHANGED EVERYTHING
    
    # i.e. when the function is called by total_traceback - starts new empty current_path
    if current_path is None:
        current_path = []
    
    if (state["max_alignments"] is not None and state["paths_found"] >= state["max_alignments"]):
        return []
    if time.time() - state["start_time"] > state["timeout"]:
        state["timeout_triggered"] = True
        return []
    
    # if current_path is completed (smith-waterman - cell score = 0), return it to the instance of single_traceback() that called it
    if alignment_matrix[i, j] == 0:
        state["paths_found"] += 1
        return [current_path + [(i, j, None)]] # note: current_path.append() returns None :((
    
    paths = [] # list of final paths
    arrow_mask = traceback_matrix[i, j] # retrieves arrows for a single cell (for a single traceback)
    
    # note: recursion yippee :))) was a bit hard to do - never done this type of recursion before    
    # function recursively calls itself, continuing the traceback from new_path
    # until finally this collectively returns a list of all complete paths
    # which is all added to paths
    
    if arrow_mask & DIAGONAL: # if bitwise mask contains 1 in the bit representing DIAGONAL
        new_path = current_path + [(i, j, 'd')]
        paths.extend(single_traceback(i-1, j-1, alignment_matrix, traceback_matrix, state, new_path))

    if arrow_mask & UP: # if bitwise mask contains 1 in the bit representing UP
        new_path = current_path + [(i, j, 'u')]
        paths.extend(single_traceback(i-1, j, alignment_matrix, traceback_matrix, state, new_path))

    if arrow_mask & LEFT: # if bitwise mask contains 1 in the bit representing LEFT
        new_path = current_path + [(i, j, 'l')]
        paths.extend(single_traceback(i, j-1, alignment_matrix, traceback_matrix, state, new_path))
            
    return paths # full list of paths

def single_path_traceback(max_i, max_j, alignment_matrix, traceback_matrix):
    i = max_i
    j = max_j
    path = []
    
    while (i > 0 or j > 0) and alignment_matrix[i][j] != 0:
        arrow_mask = traceback_matrix[i][j]
        
        if arrow_mask & DIAGONAL:
            arrow = 'd'
        elif arrow_mask & UP:
            arrow = 'u'
        else:
            arrow = 'l'
        path.append((i, j, arrow))
        
        if arrow == 'd':
            i -= 1
            j -= 1
        elif arrow == 'u':
            i -= 1
        else:
            j -= 1

    return [path]
    
def form_alignment(residues1, residues2, unique_final_paths):
    '''
    Uses the list of paths returned by total_traceback() to reconstruct an alignment.
    For each path (i.e. each list of movements), each movement represents one of the following:
    - diagonal - match/mismatch
    - up - gap in sequence 1
    - left - gap in sequence 2
    Therefore the function uses the paths to form their associated alignments.
    '''
    
    # list of alignments - will have one for each path
    alignments = []
    
    for path in unique_final_paths: # for each path
        alignment1 = '' # initialises a string which will contain aligned sequence 1
        alignment2 = '' # initialises a string which will contain aligned sequence 2
                
        for (i, j, step) in path: # for each step in the path
            if step == 'd': # match/mismatch (no gaps - add residue1[j] to alignment 1 and residue2[i] to alignment2)
                alignment1 += residues1[j]
                alignment2 += residues2[i]
            if step == 'u': # gap in alignment 1 - add gap to alignment 1 and residue2[i] to alignment2
                alignment1 += '-'
                alignment2 += residues2[i]
            if step == 'l': # gap in alignment 2 - add residue1[j] to alignment 1 and gap to alignment 2
                alignment1 += residues1[j]
                alignment2 += '-'
        alignments.append((alignment1, alignment2))
    return(alignments)

def deduplicate_alignments(alignments):
    '''
    Deduplicates alignments - determines if the alignments are duplicates based on the strings formed in form_alignment()
    '''
    
    # contains a set of all seen alignments
    seen = set() # note: tuples are weird - can't do a list
    unique_paths = [] # list of unique paths
    
    # for each alignment (pair containing sequence1, sequence2) returned by form_alignment()
    for sequence1, sequence2 in alignments:
        if (sequence1, sequence2) not in seen: # if the alignment is unique (not seen before) 
            seen.add((sequence1, sequence2)) # add to seen
            unique_paths.append((sequence1, sequence2)) # add to unique paths
    return unique_paths

def alignment_viewer(alignments):
    '''
    Using a list of all optimal alignments - i.e pairs of two sequences - for each alignment,
    the function creates a string that is printed between the two sequences.
    For each position in the alignment, the middle string contains
    - | (for matches)
    - * (for mismatches)
    -   (for gaps)
    Therefore the function provides a better visualisation for the alignment
    '''
    
    all_visualised_alignments = [] # list of all visualised alignments - is returned
    
    for alignment in alignments: # for each alignment
        alignment1 = alignment[0] # alignment1 = aligned sequence 1
        alignment2 = alignment[1] # alignment2 = aligned sequence 2
        middle_row = ''# initialises empty middle row
        for count in range(len(alignment1)): # for each position in the alignment
            if alignment1[count] == '-' or alignment2[count] == '-': # if either aligned sequence has a gap
                middle_row += ' '
            elif alignment1[count] == alignment2[count]: # if the residues match
                middle_row += '|'
            else: # if the residues don't match
                middle_row += '*'
                
        visualised_alignment = []
        
        # chops the alignment into small 100-residue sections to better visualise long alignments
        for i in range(0, len(alignment1), 100):
            segment = "\n".join([alignment1[i:i+100], middle_row[i:i+100], alignment2[i:i+100]]) # joins each line, separated by a newline
            visualised_alignment.append(segment)
        all_visualised_alignments.append(visualised_alignment)
    return all_visualised_alignments

# note: for aesthetics
def alignment_plot(alignment_matrix, paths):
    '''
    Plots the alignment matrix and traceback paths taken to form the optimal alignments using matplotlib
    '''
    
    plt.matshow(alignment_matrix) # plots alignment matrix
    
    # for each path, plots the traceback path on the same plot
    for path in paths:
        # initialise two lists to contain x & y coordinates
        x = []
        y = []
        
        # for each step in path, add coordinates to x and y lists
        for step in path:
            # note: to match matrix coordinates - x = j (columns) and y = i (rows)
            x.append(step[1])
            y.append(step[0])
        plt.plot(x, y, 'k')
    plt.show() # shows plot


# CHANGED
def main_local_alignment(sequence1, sequence2, max_alignments=MAX_ALIGNMENT_DEFAULT, timeout=TIMEOUT_DEFAULT, print_all=True):
    '''
    Runs total local alignment program
    '''
    if max_alignments is not None and max_alignments < 1:
        print(f"ERROR: max_alignments must be >= 1 OR None. max_alignments changed to {MAX_ALIGNMENT_DEFAULT}")
        max_alignments = MAX_ALIGNMENT_DEFAULT
        
    # forms the alignment and traceback matrices
    residues1, residues2, alignment_matrix, traceback_matrix = form_matrix(sequence1, sequence2, max_alignments)
    
    # determines the optimal alignment
    # smith-waterman - optimal alignment is the maximum cell score (in the alignment matrix)
    optimal_alignment_score = alignment_matrix.max(axis=None)
    
    if print_all == True:
        # prints the matrices
        print('')
        print('ALIGNMENT MATRIX')
        print(alignment_matrix)
        print("Optimal Alignment Score =", optimal_alignment_score)
        print('')
        print('TRACEBACK MATRIX')
        print(traceback_matrix)
        print('')
    
    # runs the traceback - collects list of all optimal paths
    traceback = total_traceback(alignment_matrix, traceback_matrix, max_alignments, timeout)
    
    # translates each path in the traceback list into an alignment
    alignments = form_alignment(residues1, residues2, traceback)
    
    # uses the list of alignments to deduplicate the alignments
    unique_alignments = deduplicate_alignments(alignments)
    
    if print_all == True:
        # visualises the alignments (in text form)
        visualised_alignments = alignment_viewer(unique_alignments)
        
        # prints out each visualised alignment
        for alignment in visualised_alignments:
            print('ALIGNMENT')
            for segment in alignment:
                print(segment)
                print('')
        
        # plots the alignment matrix and traceback path
        alignment_plot(alignment_matrix, traceback)
        
    return unique_alignments
