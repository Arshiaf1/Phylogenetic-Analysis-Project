# Phylogenetic Analysis Workflow

This document describes the step-by-step methodology and execution workflow of the RecA/RadA/RAD51 phylogenetic analysis pipeline.

```mermaid
graph TD
    A[UniProt REST API Query] -->|01_fetch_sequences.py| B[data/raw/homologs_raw.fasta]
    B -->|01_fetch_sequences.py| C[results/sequences/reca_homologs.fasta]
    C -->|02_align_sequences.py| D[results/alignment/reca_aligned.fasta]
    D -->|03_build_tree.py| E[results/tree/reca_nj_bootstrap.nwk]
    E -->|04_visualize_tree.py| F[figures/reca_phylogeny.png]
    E -->|04_visualize_tree.py| G[figures/reca_phylogeny_annotated.png]
```

## Step 1: Sequence Retrieval & Curation (`01_fetch_sequences.py`)

1.  **UniProt REST API Fetching:**
    *   Query the UniProtKB database for reviewed (`reviewed:true`) entries corresponding to the target protein family name (`gene:recA` or `gene:radA` or `gene:rad51` or `protein_name:"DNA repair protein Rad51"`).
    *   Filter by the specific NCBI taxonomy IDs of our 15 selected reference organisms to ensure high-quality and verified sequences.
2.  **Raw Output:**
    *   Save all successfully fetched protein sequences in FASTA format to [homologs_raw.fasta](../data/raw/homologs_raw.fasta).
    *   Generate a metadata table mapping the accession code, entry name, species, taxonomic domain, and sequence length, saved to [sequence_metadata.csv](../data/metadata/sequence_metadata.csv).
3.  **Curation and Filtering:**
    *   Perform automated checks on sequence length, removing outliers or fragments (expected range: 280–450 amino acids).
    *   Clean fasta headers to format them as `>Organism_name_Accession` to ensure compatibility with downstream phylogenetic software.
    *   Write the finalized sequence set to [reca_homologs.fasta](../results/sequences/reca_homologs.fasta).

## Step 2: Multiple Sequence Alignment (`02_align_sequences.py`)

1.  **Alignment Engine:**
    *   Send the curated sequences to the **EBI Clustal Omega REST API** asynchronously, polling for completion status.
    *   As a fallback (or for offline runs), support local alignment tool execution or Biopython-based global alignment utilities.
2.  **Alignment Validation:**
    *   Assert that all output sequences are aligned to the same length (including gaps).
    *   Validate that alignment contains conserved motifs like the Walker A loop (`GP***GKT`) and Walker B loop (`*D**D`).
3.  **Outputs:**
    *   Save the aligned sequence in FASTA format: [reca_aligned.fasta](../results/alignment/reca_aligned.fasta).
    *   Save the alignment in Clustal format for human readability: [reca_aligned.clustal](../results/alignment/reca_aligned.clustal).

## Step 3: Distance-based Tree Reconstruction (`03_build_tree.py`)

1.  **Alignment Trimming:**
    *   Remove highly variable N-terminal and C-terminal overhangs.
    *   Filter out columns in the alignment containing more than 50% gap characters to minimize noise in distance calculation.
2.  **Distance Matrix Calculation:**
    *   Load the trimmed alignment using `Bio.AlignIO`.
    *   Compute a pairwise genetic distance matrix. Since these are highly divergent protein sequences spanning domains of life, we use the **BLOSUM62 substitution matrix** scoring scheme to compute evolutionary distances.
3.  **Tree Construction:**
    *   Use the **Neighbor-Joining (NJ)** algorithm from `Bio.Phylo.TreeConstruction` to reconstruct the unrooted species tree.
4.  **Bootstrapping (100 replicates):**
    *   Resample columns of the alignment with replacement to generate 100 bootstrap replicate alignments.
    *   Reconstruct an NJ tree for each replicate.
    *   Map the replicate trees onto the original NJ tree to compute bootstrap support values (percentage of trees in which each node/clade is resolved).
5.  **Outputs:**
    *   Save the primary NJ tree in Newick format: [reca_nj.nwk](../results/tree/reca_nj.nwk).
    *   Save the tree with bootstrap support values: [reca_nj_bootstrap.nwk](../results/tree/reca_nj_bootstrap.nwk).

## Step 4: Phylogenetic Tree Visualization (`04_visualize_tree.py`)

1.  **Tree Rooting:**
    *   Root the unrooted tree at the branch splitting Bacteria from Archaea/Eukaryota (using the bacterial clade or specifically *Escherichia coli* RecA as the outgroup relative to the archaeal/eukaryotic clade).
2.  **Domain-specific Styling:**
    *   Color branches and text labels to clearly demarcate the three domains of life:
        *   **Bacteria:** Blue
        *   **Archaea:** Orange/Yellow
        *   **Eukaryota:** Green
3.  **Bootstrap Annotation:**
    *   Annotate internal nodes with their calculated bootstrap values. To avoid cluttering, only values $\ge 70\%$ are shown.
4.  **Output Figures:**
    *   Export a clean publication-quality tree layout to [reca_phylogeny.png](../figures/reca_phylogeny.png).
    *   Export an annotated version with metadata table details to [reca_phylogeny_annotated.png](../figures/reca_phylogeny_annotated.png).
