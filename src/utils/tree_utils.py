"""
Tree processing utility functions for phylogenetic analysis.
Provides helper functions for rooting, bootstrapping, and annotation of phylogenetic trees.
"""

from typing import Dict, List, Optional
from Bio.Phylo.BaseTree import Tree, Clade

def find_clade_by_name(tree: Tree, name: str) -> Optional[Clade]:
    """
    Finds a clade (node or leaf) in a tree by its exact string name.
    
    Parameters
    ----------
    tree : Bio.Phylo.BaseTree.Tree
        The phylogenetic tree.
    name : str
        The target name of the clade/tip.
        
    Returns
    -------
    Bio.Phylo.BaseTree.Clade or None
        The matching clade if found, otherwise None.
    """
    for terminal in tree.get_terminals():
        if terminal.name == name:
            return terminal
    for nonterminal in tree.get_nonterminals():
        if nonterminal.name == name:
            return nonterminal
    return None

def root_tree_by_outgroup(tree: Tree, outgroup_name: str) -> bool:
    """
    Roots a phylogenetic tree using a specified outgroup clade/tip name.
    
    Parameters
    ----------
    tree : Bio.Phylo.BaseTree.Tree
        The phylogenetic tree to be rooted (modified in-place).
    outgroup_name : str
        The exact name of the outgroup tip.
        
    Returns
    -------
    bool
        True if rooting was successful, False otherwise.
    """
    outgroup_node = find_clade_by_name(tree, outgroup_name)
    if outgroup_node is not None:
        try:
            tree.root_with_outgroup(outgroup_node)
            return True
        except ValueError:
            # Outgroup might already be at the root or invalid branch split
            return False
    return False

def extract_bootstrap_values(tree: Tree) -> Dict[str, float]:
    """
    Extracts bootstrap values from a tree. In Biopython Newick trees,
    bootstrap values are often stored as the confidence score or
    the node name (if parsed from Newick strings containing support values).
    
    Parameters
    ----------
    tree : Bio.Phylo.BaseTree.Tree
        The phylogenetic tree.
        
    Returns
    -------
    Dict[str, float]
        Dictionary mapping internal node string representation or index to support values.
    """
    bootstrap_vals = {}
    # Iterate through internal nodes
    for idx, clade in enumerate(tree.get_nonterminals()):
        val = None
        if clade.confidence is not None:
            val = float(clade.confidence)
        elif clade.name is not None:
            # Sometimes bootstrap values are parsed as names
            try:
                val = float(clade.name)
            except ValueError:
                pass
        
        if val is not None:
            node_key = clade.name if clade.name else f"node_{idx}"
            bootstrap_vals[node_key] = val
            
    return bootstrap_vals

def assign_colors_by_metadata(
    tree: Tree,
    metadata: Dict[str, str],
    color_map: Dict[str, str]
) -> None:
    """
    Assigns colors to terminals (tips) and their parent branches in the tree
    based on a metadata mapping (e.g., tip_name -> domain_of_life).
    
    Parameters
    ----------
    tree : Bio.Phylo.BaseTree.Tree
        The phylogenetic tree (modified in-place).
    metadata : Dict[str, str]
        Dictionary mapping terminal names to metadata categories.
    color_map : Dict[str, str]
        Dictionary mapping metadata categories to hex/matplotlib color codes.
    """
    # Initialize terminal colors
    for terminal in tree.get_terminals():
        category = metadata.get(terminal.name, "unknown")
        color = color_map.get(category, "grey")
        terminal.color = color
        
    # Propagate colors up the tree where branches lead exclusively to the same category
    # This is done by post-order traversal of non-terminals
    for clade in tree.get_nonterminals(order="postorder"):
        child_colors = {child.color for child in clade.clades if hasattr(child, 'color') and child.color}
        if len(child_colors) == 1:
            clade.color = list(child_colors)[0]
        else:
            clade.color = "grey"
