# Project Structure

```
phylogenetic-analysis/
│
├── README.md                         # Main entry point
├── LICENSE                           # MIT License
├── .gitignore                        # Python + bioinformatics patterns
├── environment.yml                   # Conda environment specification
├── requirements.txt                  # pip requirements
├── CONTRIBUTING.md                   # Contribution guidelines
├── project_structure.md              # This file
│
├── data/
│   ├── raw/                          # Source sequences as downloaded
│   │   ├── query_reca_ecoli.fasta    # E. coli K-12 RecA (reference query)
│   │   └── homologs_raw.fasta        # All fetched homolog sequences
│   ├── metadata/
│   │   └── sequence_metadata.csv     # Accession, organism, domain, phylum, length
│   └── processed/
│       └── homologs_curated.fasta    # Curated/filtered sequence set
│
├── scripts/                          # Numbered, executable pipeline scripts
│   ├── 01_fetch_sequences.py         # UniProt sequence retrieval
│   ├── 02_align_sequences.py         # Multiple sequence alignment (MAFFT / Clustal Omega)
│   ├── 03_build_tree.py              # NJ tree construction with bootstrap support
│   ├── 04_visualize_tree.py          # Publication-quality tree figures
│   ├── run_pipeline.sh               # Unix/macOS one-command pipeline runner
│   └── run_pipeline.bat              # Windows one-command pipeline runner
│
├── src/
│   └── utils/
│       ├── sequence_utils.py         # FASTA parsing, validation, composition stats
│       └── tree_utils.py             # Tree rooting, support extraction, clade queries
│
├── notebooks/
│   ├── 01_target_overview.ipynb      # Target selection, sequence context, dataset summary
│   └── 02_phylogenetic_report.ipynb  # Full analysis report with embedded figures
│
├── results/
│   ├── sequences/
│   │   └── reca_homologs.fasta       # Final curated sequence set (input to alignment)
│   ├── alignment/
│   │   ├── reca_aligned.fasta        # Multiple sequence alignment (FASTA)
│   │   ├── reca_aligned_trimmed.fasta# Alignment after column trimming
│   │   └── reca_aligned.clustal      # Alignment in ClustalW format
│   ├── tree/
│   │   ├── reca_nj.nwk               # NJ tree (Newick, no support values)
│   │   └── reca_nj_bootstrap.nwk     # NJ tree with bootstrap support values
│   ├── figures/                      # Intermediate figure exports (mirrors figures/)
│   └── tables/
│       └── alignment_stats.csv       # Per-sequence alignment coverage statistics
│
├── figures/                          # Final publication-quality figures
│   ├── reca_phylogeny.png            # Clean phylogeny with colored tip labels
│   └── reca_phylogeny_annotated.png  # Annotated phylogeny with bootstrap values
│
├── docs/
│   ├── target_selection.md           # Target justification and candidate comparison
│   ├── analysis_workflow.md          # Step-by-step methodology
│   └── reproducibility.md            # Environment setup and reproduction instructions
│
├── env/
│   └── README.md                     # Environment setup notes
│
└── tests/
    ├── test_sequences.py             # FASTA parsing and sequence validation tests
    └── test_alignment.py             # Alignment format and quality tests
```

## Data Flow

```
UniProt REST API
      ↓
01_fetch_sequences.py
      ↓
data/raw/homologs_raw.fasta
results/sequences/reca_homologs.fasta
data/metadata/sequence_metadata.csv
      ↓
02_align_sequences.py
(MAFFT / MUSCLE / Clustal Omega)
      ↓
results/alignment/reca_aligned.fasta
      ↓
03_build_tree.py
(Neighbor Joining, BLOSUM62, 100 bootstrap replicates)
      ↓
results/tree/reca_nj_bootstrap.nwk
      ↓
04_visualize_tree.py
      ↓
figures/reca_phylogeny.png
figures/reca_phylogeny_annotated.png
```
