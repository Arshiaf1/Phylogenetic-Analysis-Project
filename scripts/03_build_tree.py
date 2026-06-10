#!/usr/bin/env encoding=utf-8
"""
Step 3: Trim alignment, calculate distances, and build a Neighbor-Joining (NJ) tree
with 100 bootstrap replicates. Saves Newick tree files.
"""

import sys
import copy
import random
from pathlib import Path
from Bio import AlignIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor
from Bio.Phylo.Consensus import get_support
import Bio.Phylo

# Set random seed for reproducibility
random.seed(42)

def trim_alignment_columns(alignment: MultipleSeqAlignment, max_gap_fraction: float = 0.5) -> MultipleSeqAlignment:
    """
    Trims alignment columns that have a gap fraction greater than the threshold.
    """
    num_seqs = len(alignment)
    align_len = alignment.get_alignment_length()
    
    keep_columns = []
    for col_idx in range(align_len):
        col_chars = [record.seq[col_idx] for record in alignment]
        gap_count = col_chars.count("-")
        gap_fraction = gap_count / num_seqs
        if gap_fraction <= max_gap_fraction:
            keep_columns.append(col_idx)
            
    trimmed_records = []
    for record in alignment:
        new_seq_str = "".join(record.seq[idx] for idx in keep_columns)
        new_record = SeqRecord(
            Seq(new_seq_str),
            id=record.id,
            name=record.name,
            description=record.description
        )
        trimmed_records.append(new_record)
        
    trimmed_align = MultipleSeqAlignment(trimmed_records)
    print(f"Alignment trimmed from {align_len} to {len(keep_columns)} columns (max gap threshold: {max_gap_fraction*100}%).")
    return trimmed_align

def generate_bootstrap_alignment(alignment: MultipleSeqAlignment) -> MultipleSeqAlignment:
    """
    Generates a single bootstrap replicate alignment by resampling columns with replacement.
    """
    align_len = alignment.get_alignment_length()
    sampled_indices = [random.randint(0, align_len - 1) for _ in range(align_len)]
    
    rep_records = []
    for record in alignment:
        new_seq_str = "".join(record.seq[idx] for idx in sampled_indices)
        new_record = SeqRecord(
            Seq(new_seq_str),
            id=record.id,
            name=record.name,
            description=record.description
        )
        rep_records.append(new_record)
        
    return MultipleSeqAlignment(rep_records)

def main():
    project_root = Path(__file__).resolve().parent.parent
    align_path = project_root / "results" / "alignment" / "reca_aligned.fasta"
    trimmed_align_path = project_root / "results" / "alignment" / "reca_aligned_trimmed.fasta"
    tree_dir = project_root / "results" / "tree"
    tree_dir.mkdir(parents=True, exist_ok=True)
    
    nj_tree_path = tree_dir / "reca_nj.nwk"
    bootstrap_tree_path = tree_dir / "reca_nj_bootstrap.nwk"
    
    if not align_path.exists():
        print(f"Alignment file not found: {align_path}")
        sys.exit(1)
        
    print(f"Loading alignment from {align_path}...")
    alignment = AlignIO.read(align_path, "fasta")
    
    # Trim the alignment
    trimmed_align = trim_alignment_columns(alignment, max_gap_fraction=0.5)
    AlignIO.write(trimmed_align, trimmed_align_path, "fasta")
    print(f"Saved trimmed alignment to {trimmed_align_path}")
    
    # Setup calculator and constructor
    # 'identity' computes p-distance (fraction of pairwise mismatches)
    calculator = DistanceCalculator("identity")
    constructor = DistanceTreeConstructor(calculator, "nj")
    
    print("Building primary Neighbor-Joining (NJ) tree...")
    primary_tree = constructor.build_tree(trimmed_align)
    
    # Save a copy of the primary tree before bootstrapping (without support values)
    # We strip confidence/support values from this tree
    tree_no_support = copy.deepcopy(primary_tree)
    for clade in tree_no_support.find_clades():
        clade.confidence = None
        
    Bio.Phylo.write(tree_no_support, nj_tree_path, "newick")
    print(f"Saved primary tree (without support) to {nj_tree_path}")
    
    # Generate bootstrap replicates
    num_replicates = 100
    print(f"Generating {num_replicates} bootstrap replicates and building trees...")
    bootstrap_trees = []
    
    for i in range(num_replicates):
        if (i + 1) % 20 == 0 or (i + 1) == num_replicates:
            print(f"  Processed {i + 1}/{num_replicates} replicates...")
        rep_align = generate_bootstrap_alignment(trimmed_align)
        rep_tree = constructor.build_tree(rep_align)
        bootstrap_trees.append(rep_tree)
        
    print("Calculating bootstrap support values...")
    # get_support maps the number of times each clade in primary_tree appears in bootstrap_trees.
    # Since we run exactly 100 replicates, the count is equal to the percentage (0-100).
    support_tree = get_support(primary_tree, bootstrap_trees)
    
    # Save the tree with bootstrap support values
    Bio.Phylo.write(support_tree, bootstrap_tree_path, "newick")
    print(f"Saved tree with bootstrap support to {bootstrap_tree_path}")

if __name__ == "__main__":
    main()
