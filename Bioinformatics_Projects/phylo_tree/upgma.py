import math

class Node:
    def __init__(
        self,
        name=None,
        height=0.0,
        size=1,
        left=None,
        right=None
    ):
        self.name = name
        self.height = height
        self.size = size
        self.left = left
        self.right = right

def create_nodes(names):
    active_nodes = {}
    
    for i, name in enumerate(names):
        active_nodes[i] = Node(name=name)
        
    return active_nodes

def find_shortest_distance(dist_matrix, active_nodes):
    cell_row = None
    cell_col = None
    
    shortest_dist = math.inf
    active_nodes_list = list(active_nodes.keys())


    for row in active_nodes_list:
        for col in active_nodes_list:
            dist = dist_matrix[row][col]
            if row < col and dist is not None and dist < shortest_dist:
                shortest_dist = dist
                cell_row = row
                cell_col = col
                    
    return cell_row, cell_col, shortest_dist
        
def merge_nodes(active_nodes, row, col, dist):
    node_a = active_nodes[row]
    node_b = active_nodes[col]

    merged_node = Node(height=dist/2,
                       size=node_a.size + node_b.size,
                       left=node_a,
                       right=node_b
                   )
    
    active_nodes[row] = merged_node
    del active_nodes[col]


def update_dist_matrix(dist_matrix, active_nodes, row, col):
    node_a = active_nodes[row].left
    node_b = active_nodes[row].right
    
    size_a = node_a.size
    size_b = node_b.size
    
    elem_no = len(dist_matrix)
    
    for i in range(elem_no):
        cell_a = dist_matrix[row][i]
        cell_b = dist_matrix[col][i]
        if (i != row and i != col and
            cell_a is not None and
            cell_b is not None):
            new_dist = (cell_a * size_a + cell_b * size_b) / (size_a + size_b)
            
            dist_matrix[row][i] = new_dist
            dist_matrix[i][row] = new_dist
            
    for j in range(elem_no):
        dist_matrix[col][j] = None
        dist_matrix[j][col] = None

def build_full_newick(root):
    newick = build_newick(root, None) + ";"
    return newick
        
def build_newick(node, parent_height):
    if (node.left is None and node.right is None):
        if parent_height is None:
            return node.name
        else: 
            branch_height = parent_height - node.height
            return f"{node.name}:{branch_height:.2f}"
    else:
        left_newick = build_newick(node.left, node.height)
        right_newick = build_newick(node.right, node.height)
        
        current_newick = f"({left_newick},{right_newick})"
        
        if parent_height is None:
            return current_newick
        else:
            branch_height = parent_height - node.height
            return current_newick + f":{branch_height:.2f}"
        
def main_upgma(dist_matrix, names):
    active_nodes = create_nodes(names)
    
    while len(active_nodes) > 1:
        row, col, dist = find_shortest_distance(dist_matrix, active_nodes)
        merge_nodes(active_nodes, row, col, dist)
        update_dist_matrix(dist_matrix, active_nodes, row, col)
        
    root = list(active_nodes.values())[0]
    newick = build_full_newick(root)
    
    return root, newick