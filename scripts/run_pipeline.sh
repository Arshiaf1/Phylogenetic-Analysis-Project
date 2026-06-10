#!/usr/bin/env bash
# Unix/macOS runner script for the RecA/RadA/RAD51 Phylogenetic Analysis Pipeline

set -e # Exit immediately if any command returns a non-zero status

echo "======================================================================"
echo "Running RecA/RadA/RAD51 Phylogenetic Analysis Pipeline"
echo "======================================================================"

echo "[1/4] Fetching sequences from UniProt..."
python scripts/01_fetch_sequences.py

echo ""
echo "[2/4] Aligning sequences via Clustal Omega..."
python scripts/02_align_sequences.py

echo ""
echo "[3/4] Trimming alignment and building Neighbor-Joining tree..."
python scripts/03_build_tree.py

echo ""
echo "[4/4] Rooting and visualizing phylogenetic tree..."
python scripts/04_visualize_tree.py

echo ""
echo "======================================================================"
echo "Pipeline completed successfully!"
echo "Final figures are saved in the 'figures/' and 'results/figures/' directories."
echo "Newick tree files are saved in the 'results/tree/' directory."
echo "======================================================================"
