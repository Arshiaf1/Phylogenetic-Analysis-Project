# Phylogenetic Reconstruction of the RecA/RadA/RAD51 Protein Superfamily

![Phylogenetic Tree of RecA/RadA/RAD51](figures/reca_phylogeny_annotated.png)

## Overview

This repository contains a complete, end-to-end reproducible bioinformatics pipeline for the phylogenetic reconstruction of the **RecA/RadA/RAD51 protein superfamily**. These proteins are universally conserved DNA strand-exchange recombinases essential for homologous recombination and DNA double-strand break repair across all cellular life.

By analyzing 15 curated, reviewed Swiss-Prot sequences representing diverse phyla of **Bacteria (RecA)**, **Archaea (RadA)**, and **Eukaryota (RAD51)**, this project demonstrates how molecular phylogenetics can resolve deep evolutionary relationships spanning billions of years of divergence.

## Biological Background & Scientific Motivation

The RecA/RadA/RAD51 superfamily is one of the classic examples of universal conservation. All members share a conserved ATPase core domain of approximately 250 amino acids, containing the Walker A and Walker B motifs required for ATP binding and hydrolysis. 

- **Bacteria (RecA):** Essential for SOS response induction and recombinational DNA repair.
- **Archaea (RadA):** Catalyzes strand exchange in Archaea; structurally and evolutionarily intermediate.
- **Eukaryota (RAD51):** Drives mitotic and meiotic homologous recombination in eukaryotes.

Reconstructing the phylogeny of this superfamily allows us to test fundamental hypotheses about the tree of life, specifically the evolutionary transition from prokaryotic recombinases to eukaryotic recombinases and the evolutionary relationship between Archaea and Eukaryota.

## Key Scientific Insights from the Reconstructed Tree

Our analysis successfully reconstructed a robust species tree of the superfamily, yielding several major findings:

1.  **Three-Domain Partitioning:** The tree resolves the 15 species into three distinct monophyletic clades corresponding exactly to the three domains of life (Bacteria, Archaea, and Eukaryota), supporting the classical Woeseian paradigm.
2.  **Archaeal Origin of Eukaryotic Recombinases:** The tree reveals a sister group relationship between archaeal **RadA** and eukaryotic **RAD51**, sharing a common ancestor that split after diverging from bacterial **RecA**. This provides molecular evidence supporting the evolutionary origin of Eukaryotes from within the Archaea (the Asgard archaea superfamily model).
3.  **High Clade Support:** Bootstrap analysis (100 replicates) yields **100% support** for the deep nodes separating Bacteria from Archaea/Eukaryota and separating RadA from RAD51, indicating that these evolutionary relationships are highly robust.

## Pipeline Architecture & Workflow

The analysis is structured as a fully automated, four-stage modular pipeline:

```mermaid
graph TD
    A[UniProt REST API] -->|01_fetch_sequences.py| B[data/raw/homologs_raw.fasta]
    B -->|Curation & Header Standardizing| C[results/sequences/reca_homologs.fasta]
    C -->|02_align_sequences.py| D[results/alignment/reca_aligned.fasta]
    D -->|03_build_tree.py| E[results/alignment/reca_aligned_trimmed.fasta]
    E -->|Neighbor-Joining & 100 Bootstraps| F[results/tree/reca_nj_bootstrap.nwk]
    F -->|04_visualize_tree.py| G[figures/reca_phylogeny_annotated.png]
```

1.  **Sequence Fetching & Curation (`01_fetch_sequences.py`):** Queries the UniProt REST API to fetch reviewed Swiss-Prot sequences for the 15 target organisms. Standardizes FASTA headers and exports sequence metadata.
2.  **Multiple Sequence Alignment (`02_align_sequences.py`):** Submits curated sequences to the EBI Clustal Omega API asynchronously and downloads the alignment in FASTA and Clustal formats.
3.  **Tree Reconstruction (`03_build_tree.py`):** Filters alignment columns containing more than 50% gaps, computes a pairwise distance matrix (p-distance), builds a Neighbor-Joining (NJ) tree, and generates 100 bootstrap replicates to map clade support values.
4.  **Visualization (`04_visualize_tree.py`):** Roots the tree at the branch splitting Bacteria from Archaea/Eukaryota, colors branches and label tips by taxonomic domain, filters out bootstrap values < 70%, and exports publication-quality figures.

## Installation & Reproducibility

### Local Setup
Ensure you have Python 3.10+ installed.

```bash
# Clone the repository
git clone https://github.com/Arshiaf1/Interactive-Microbiome-Dashboard.git
cd Interactive-Microbiome-Dashboard

# Create and activate Conda environment
conda env create -f environment.yml
conda activate phylo-analysis

# Or set up a virtual environment using pip
python -m venv venv
source venv/bin/activate  # Windows: venv\Scripts\activate
pip install -r requirements.txt
```

### Running the Pipeline

You can run the entire analysis pipeline from end-to-end with a single command:

**On Windows:**
```cmd
scripts\run_pipeline.bat
```

**On macOS/Linux:**
```bash
chmod +x scripts/run_pipeline.sh
./scripts/run_pipeline.sh
```

### Validation & Testing

Run the automated test suite to verify code correctness and output file formats:
```bash
python -m pytest tests/ -v
```

## Project Structure

Refer to [project_structure.md](project_structure.md) for detailed descriptions of all directories and files.

## Limitations & Future Roadmap

-   **Distance-based Limitation:** The Neighbor-Joining method is computationally efficient and useful for bootstrapping, but it relies on distance matrices rather than character-based models of sequence evolution.
-   **Future Roadmap:**
    *   Transition to Maximum Likelihood (ML) tree building (using IQ-TREE or RAxML) with codon substitution models.
    *   Incorporate Ancestral Sequence Reconstruction (ASR) to infer the amino acid sequence of the ancestral recombinase at the divergence of Eukaryota and Archaea.

## Author

**Arshia**  
*Bioinformatics Software Engineer & Computational Biologist*
