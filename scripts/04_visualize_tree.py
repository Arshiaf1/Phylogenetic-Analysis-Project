#!/usr/bin/env encoding=utf-8
"""
Step 4: Visualize the phylogenetic tree.
Roots the tree, colors branches by domain of life, formats tip labels,
adds bootstrap support values (>= 70), and saves figures as high-resolution PNGs.
"""

import sys
import csv
import copy
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import Bio.Phylo

# Ensure we can import from src/
sys.path.append(str(Path(__file__).resolve().parent.parent))
from src.utils.tree_utils import root_tree_by_outgroup, assign_colors_by_metadata

# Define domain colors (harmonious, publication-grade palette)
DOMAIN_COLORS = {
    "Bacteria": "#1f77b4",   # Steel Blue
    "Archaea": "#ff7f0e",    # Warm Orange
    "Eukaryota": "#2ca02c"   # Forest Green
}

def load_metadata(metadata_path: Path) -> dict:
    """
    Loads sequence metadata mapping accession number to details.
    """
    metadata = {}
    with open(metadata_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            metadata[row["Accession"]] = row
    return metadata

def parse_accession_from_name(name: str) -> str:
    """
    Extracts the accession number from standard headers like 'Ecoli_P0A7G6_RECA'.
    """
    parts = name.split("_")
    if len(parts) >= 2:
        return parts[1]
    return name

def create_tree_plot(
    tree,
    metadata,
    output_path,
    title,
    show_bootstrap=True,
    min_bootstrap=70
):
    """
    Plots the tree using Matplotlib and saves it to a file.
    """
    fig = plt.figure(figsize=(10, 8), dpi=300)
    ax = fig.add_subplot(1, 1, 1)
    
    # Format labels and assign colors
    # We make a copy of the tree to avoid modifying the original
    tree_copy = copy.deepcopy(tree)
    
    # 1. Color assignments on copy
    meta_by_tip = {}
    for terminal in tree_copy.get_terminals():
        acc = parse_accession_from_name(terminal.name)
        meta = metadata.get(acc, {})
        domain = meta.get("Domain", "unknown")
        meta_by_tip[terminal.name] = domain
        
    assign_colors_by_metadata(tree_copy, meta_by_tip, DOMAIN_COLORS)
    
    # 2. Filter bootstrap support values
    for nonterminal in tree_copy.get_nonterminals():
        if nonterminal.confidence is not None:
            val = float(nonterminal.confidence)
            if show_bootstrap and val >= min_bootstrap:
                # Format bootstrap to integer percentage
                nonterminal.confidence = int(val)
            else:
                nonterminal.confidence = None
        else:
            nonterminal.confidence = None
            
    # 3. Rename tips to publication format (Scientific Name (Gene))
    label_colors = {}
    for terminal in tree_copy.get_terminals():
        acc = parse_accession_from_name(terminal.name)
        meta = metadata.get(acc, {})
        species = meta.get("Species", terminal.name)
        gene = meta.get("Gene", "homolog")
        
        new_name = f"{species} ({gene})"
        terminal.name = new_name
        
        domain = meta.get("Domain", "unknown")
        label_colors[new_name] = DOMAIN_COLORS.get(domain, "grey")
        
    # Plot using Bio.Phylo.draw
    # We pass do_show=False to allow matplotlib adjustments
    Bio.Phylo.draw(
        tree_copy,
        show_confidence=show_bootstrap,
        do_show=False,
        axes=ax,
        label_colors=label_colors
    )
    
    # Add title and labels
    ax.set_title(title, fontsize=14, fontweight="bold", pad=20)
    ax.set_xlabel("Evolutionary Distance (p-distance)", fontsize=11, labelpad=10)
    ax.set_ylabel("", fontsize=11)
    
    # Add legend
    legend_patches = [
        mpatches.Patch(color=DOMAIN_COLORS["Bacteria"], label="Bacteria (RecA)"),
        mpatches.Patch(color=DOMAIN_COLORS["Archaea"], label="Archaea (RadA)"),
        mpatches.Patch(color=DOMAIN_COLORS["Eukaryota"], label="Eukaryota (RAD51)")
    ]
    ax.legend(handles=legend_patches, loc="lower left", frameon=True, facecolor="white", edgecolor="none")
    
    # Adjust layout to make room for tip labels
    plt.subplots_adjust(left=0.08, right=0.72, top=0.92, bottom=0.1)
    
    # Save figure
    plt.savefig(output_path, dpi=300)
    plt.close()
    print(f"Saved figure to {output_path}")

def main():
    project_root = Path(__file__).resolve().parent.parent
    tree_path = project_root / "results" / "tree" / "reca_nj_bootstrap.nwk"
    metadata_path = project_root / "data" / "metadata" / "sequence_metadata.csv"
    
    output_clean = project_root / "figures" / "reca_phylogeny.png"
    output_annotated = project_root / "figures" / "reca_phylogeny_annotated.png"
    
    # Duplicate outputs to results/figures/ as specified in project structure
    results_figures_dir = project_root / "results" / "figures"
    results_figures_dir.mkdir(parents=True, exist_ok=True)
    output_clean_res = results_figures_dir / "reca_phylogeny.png"
    output_annotated_res = results_figures_dir / "reca_phylogeny_annotated.png"
    
    if not tree_path.exists():
        print(f"Tree file not found: {tree_path}")
        sys.exit(1)
    if not metadata_path.exists():
        print(f"Metadata file not found: {metadata_path}")
        sys.exit(1)
        
    print("Loading tree and metadata...")
    tree = Bio.Phylo.read(tree_path, "newick")
    metadata = load_metadata(metadata_path)
    
    # Root the tree by the Bacteria outgroup
    print("Rooting tree on the branch splitting Bacteria from Archaea/Eukaryota...")
    # Find one of the bacterial accessions to root on
    bacteria_accs = [acc for acc, m in metadata.items() if m["Domain"] == "Bacteria"]
    # We find a terminal name corresponding to a bacterium
    bacteria_tip_name = None
    for terminal in tree.get_terminals():
        acc = parse_accession_from_name(terminal.name)
        if acc in bacteria_accs:
            # We can use E. coli (P0A7G6) as the outgroup or the clade of all bacteria
            # Let's find the MRCA of all bacteria to root the tree at the branch splitting Bacteria
            pass
            
    # Use MRCA of all Bacteria to root the tree
    bacteria_terminals = []
    for terminal in tree.get_terminals():
        acc = parse_accession_from_name(terminal.name)
        if acc in bacteria_accs:
            bacteria_terminals.append(terminal)
            
    if bacteria_terminals:
        if len(bacteria_terminals) == 1:
            tree.root_with_outgroup(bacteria_terminals[0])
        else:
            mrca_bacteria = tree.common_ancestor(bacteria_terminals)
            tree.root_with_outgroup(mrca_bacteria)
            
    print("Tree rooted successfully.")
    
    # Plot 1: Clean tree (no bootstrap support values)
    print("Generating clean tree figure...")
    create_tree_plot(
        tree=tree,
        metadata=metadata,
        output_path=output_clean,
        title="Phylogeny of the RecA/RadA/RAD51 Protein Superfamily",
        show_bootstrap=False
    )
    # Copy to results/figures/
    import shutil
    shutil.copy2(output_clean, output_clean_res)
    
    # Plot 2: Annotated tree (with bootstrap support >= 70)
    print("Generating annotated tree figure...")
    create_tree_plot(
        tree=tree,
        metadata=metadata,
        output_path=output_annotated,
        title="Phylogeny of the RecA/RadA/RAD51 Superfamily (Bootstrap Support)",
        show_bootstrap=True,
        min_bootstrap=70
    )
    shutil.copy2(output_annotated, output_annotated_res)

if __name__ == "__main__":
    main()
