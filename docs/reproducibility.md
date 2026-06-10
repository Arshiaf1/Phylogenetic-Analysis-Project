# Reproducibility Guide

This document describes how to set up the environment and execute the phylogenetic analysis pipeline from scratch.

## Prerequisites

- **Python:** Version 3.10 or higher.
- **Package Manager:** `conda` (Miniconda/Anaconda) is recommended, but standard `pip` can also be used.
- **Internet Access:** Necessary for the first-time run to fetch sequences from the UniProt API and submit alignment jobs to the EBI Clustal Omega API.

## Environment Installation

### Option 1: Conda (Recommended)

To create a clean environment using the provided `environment.yml` file, run:

```bash
conda env create -f environment.yml
conda activate phylo-analysis
```

### Option 2: Pip

If you prefer standard virtual environments, create one and install the packages listed in `requirements.txt`:

```bash
# Create and activate a virtual environment
python -m venv venv
# On Windows:
venv\Scripts\activate
# On macOS/Linux:
source venv/bin/activate

# Install dependencies
pip install -r requirements.txt
```

---

## Executing the Pipeline

The pipeline is split into four numbered Python scripts located in the `scripts/` directory. They must be run sequentially.

### 1. Fetch Sequences

Fetch RecA, RadA, and RAD51 homologous sequences for the 15 target species from UniProt:

```bash
python scripts/01_fetch_sequences.py
```

*   **Inputs:** None (queries UniProt REST API online).
*   **Outputs:**
    *   `data/raw/homologs_raw.fasta` (Raw sequence file)
    *   `data/metadata/sequence_metadata.csv` (CSV sheet containing accession numbers and taxonomies)
    *   `results/sequences/reca_homologs.fasta` (Curated and formatted sequences)

### 2. Perform Multiple Sequence Alignment

Align the curated sequences using the EBI Clustal Omega REST API:

```bash
python scripts/02_align_sequences.py
```

*   **Inputs:** `results/sequences/reca_homologs.fasta`
*   **Outputs:**
    *   `results/alignment/reca_aligned.fasta` (Aligned FASTA format)
    *   `results/alignment/reca_aligned.clustal` (Clustal alignment format)

### 3. Build Phylogenetic Tree

Trim the alignment and compute the Neighbor-Joining tree with 100 bootstrap replicates:

```bash
python scripts/03_build_tree.py
```

*   **Inputs:** `results/alignment/reca_aligned.fasta`
*   **Outputs:**
    *   `results/tree/reca_nj.nwk` (Unrooted tree file in Newick format)
    *   `results/tree/reca_nj_bootstrap.nwk` (Tree file containing bootstrap values)

### 4. Visualize the Tree

Root the tree and plot the resulting dendrogram, saving it as publication-quality figures:

```bash
python scripts/04_visualize_tree.py
```

*   **Inputs:** `results/tree/reca_nj_bootstrap.nwk` and `data/metadata/sequence_metadata.csv`
*   **Outputs:**
    *   `figures/reca_phylogeny.png` (Domain-colored tree diagram)
    *   `figures/reca_phylogeny_annotated.png` (Tree diagram annotated with bootstrap support)

---

## One-Step Execution

For convenient end-to-end execution, you can run the pipeline wrapper script.

### On Windows (PowerShell/CMD):
```cmd
scripts\run_pipeline.bat
```

### On macOS/Linux:
```bash
chmod +x scripts/run_pipeline.sh
./scripts/run_pipeline.sh
```

---

## Verification and Testing

To verify the installation and the validity of the sequence and alignment outputs, run the automated test suite:

```bash
python -m pytest tests/ -v
```
