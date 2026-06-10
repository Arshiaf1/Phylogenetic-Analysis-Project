# Target Selection Rationale: The RecA/RadA/RAD51 Superfamily

## Introduction

To perform a phylogenetically robust analysis that traces the evolutionary history of all three domains of life (Bacteria, Archaea, and Eukaryota), we selected the **RecA/RadA/RAD51 protein superfamily** as our target. These proteins are DNA strand-exchange proteins (recombinases) that play a critical, universally conserved role in homologous recombination, DNA double-strand break repair, and genome stability.

## Biological Significance

- **RecA (Bacteria):** Essential for homologous recombination, SOS response regulation, and DNA repair.
- **RadA (Archaea):** The archaeal homolog, structurally and functionally intermediate between bacterial RecA and eukaryotic RAD51.
- **RAD51 (Eukaryota):** The eukaryotic homolog, essential for mitotic and meiotic recombination.

The superfamily shares a highly conserved core domain containing Walker A and Walker B motif ATPase loops. This core domain (~250 amino acids) remains alignable even between highly divergent organisms, while the variable N- and C-terminal domains contain domain-specific adaptations.

## Selection Criteria

1. **Universal Conservations:** Represented in almost all known free-living cellular organisms, allowing a complete reconstruction of the tree of life.
2. **Homology:** Clear evolutionary relationships with well-documented vertical inheritance patterns, minimizing the confounding effects of lateral gene transfer (LGT).
3. **High-Quality Curation:** Abundant reviewed, experimentally validated sequences are available in Swiss-Prot (UniProtKB/Swiss-Prot).
4. **Structural and Sequence Divergence:** Sufficient sequence divergence to reconstruct deep evolutionary branches, while maintaining enough structural conservation to yield reliable multiple sequence alignments.

## Selected Reference Organisms

A curated set of 15 species has been selected to represent major phyla across all three domains:

### 1. Bacteria (RecA)
*   **Escherichia coli (strain K12):** Gammaproteobacteria. The classical model bacterium; serves as the query reference sequence.
*   **Bacillus subtilis (strain 168):** Bacillota (Firmicutes). Model Gram-positive bacterium.
*   **Thermus thermophilus (strain HB8):** Deinococcus-Thermus. Thermophilic bacterium with highly stable proteins.
*   **Mycobacterium tuberculosis (strain ATCC 25618 / H37Rv):** Actinomycetota. High GC-content Gram-positive pathogen.
*   **Synechocystis sp. (strain PCC 6803):** Cyanobacteria. Model photosynthetic bacterium.

### 2. Archaea (RadA)
*   **Halobacterium salinarum (strain ATCC 700922 / JCM 10975 / NRC-1):** Halobacteriota. Halophilic archaeon.
*   **Methanocaldococcus jannaschii (strain DSM 2661 / JAL-1):** Methanobacteriota. Hyperthermophilic methanogen.
*   **Sulfolobus solfataricus (strain ATCC 35092 / DSM 1617 / JCM 11322 / P2):** Thermoproteota (Crenarchaeota). Thermoacidophilic archaeon.
*   **Thermococcus kodakarensis (strain KOD1):** Thermoproteota. Hyperthermophilic archaeon.
*   **Archaeoglobus fulgidus (strain ATCC 49558 / VC-16):** Halobacteriota. Sulfate-reducing hyperthermophilic archaeon.

### 3. Eukaryota (RAD51)
*   **Homo sapiens (Human):** Chordata. Mammalian model.
*   **Saccharomyces cerevisiae (Baker's yeast):** Ascomycota. Unicellular eukaryotic model.
*   **Arabidopsis thaliana (Mouse-ear cress):** Streptophyta. Plant model.
*   **Drosophila melanogaster (Fruit fly):** Arthropoda. Invertebrate animal model.
*   **Caenorhabditis elegans (Nematode):** Nematoda. Invertebrate animal model.

## Outgroup Rationale

In phylogenetic reconstruction of bacterial RecA or eukaryotic RAD51, archaeal RadA serves as a biological outgroup. According to the current consensus of the evolutionary history of life, Eukaryotes and Archaea share a more recent common ancestor than either does with Bacteria. The inclusion of RadA and RecA together allows root determination along the deep divergence between Bacteria and Archaea/Eukaryota.
