"""
Unit tests for sequence utilities (src/utils/sequence_utils.py)
and sequence validation.
"""

from pathlib import Path
import pytest
from src.utils.sequence_utils import (
    parse_fasta,
    clean_fasta_header,
    validate_amino_acid_sequence,
    get_sequence_composition
)

def test_clean_fasta_header():
    """
    Test standardizing UniProt headers.
    """
    raw_header = "sp|P0A7G6|RECA_ECOLI Protein RecA OS=Escherichia coli OX=83333 GN=recA PE=1 SV=1"
    assert clean_fasta_header(raw_header) == "Ecoli_P0A7G6_RECA"
    
    raw_header_2 = "sp|Q06609|RA51_HUMAN DNA repair protein RAD51 homolog 1 OS=Homo sapiens OX=9606 GN=RAD51 PE=1 SV=1"
    assert clean_fasta_header(raw_header_2) == "Human_Q06609_RA51"
    
    fallback_header = "Alternative_Sequence_Without_Standard_Formats"
    assert clean_fasta_header(fallback_header) == "Alternative_Sequence_Without_Standard_Formats"

def test_validate_amino_acid_sequence():
    """
    Test validating standard and ambiguous amino acid letters.
    """
    # Standard sequence
    assert validate_amino_acid_sequence("MDENKQKALAAALGQIEKQFGKGSIMRLGEDRSMDVETISTGSLSLDIALGAGGLPMGRIVEIYGPESSGKTTLTLQVIAAAQREGKTC") is True
    # Invalid characters (J/U/O are allowed ambiguous, but Z/X/B too. Numbers or punctuation like #, $ should fail)
    assert validate_amino_acid_sequence("MDENKQKALAAALGQIE#") is False
    assert validate_amino_acid_sequence("") is False

def test_get_sequence_composition():
    """
    Test amino acid frequency calculations.
    """
    seq = "AAAAA"
    comp = get_sequence_composition(seq)
    assert comp == {"A": 100.0}
    
    seq_2 = "ACDEF"
    comp_2 = get_sequence_composition(seq_2)
    assert len(comp_2) == 5
    for val in comp_2.values():
        assert val == 20.0

def test_curated_sequence_file():
    """
    Verify the final reca_homologs.fasta file created by the pipeline.
    """
    project_root = Path(__file__).resolve().parent.parent
    curated_fasta = project_root / "results" / "sequences" / "reca_homologs.fasta"
    
    assert curated_fasta.exists(), "Curated FASTA file does not exist. Run scripts/01_fetch_sequences.py first."
    
    seqs = parse_fasta(curated_fasta)
    assert len(seqs) == 15, f"Expected 15 curated sequences, but found {len(seqs)}"
    
    for header, seq in seqs:
        # Check standard headers
        assert len(header.split("_")) >= 3, f"Header '{header}' does not follow expected 'Species_Accession_Gene' format"
        # Check length range (no inteins, no fragments)
        assert 300 <= len(seq) <= 410, f"Curated sequence '{header}' has unexpected length {len(seq)} aa"
        # Validate sequence character integrity
        assert validate_amino_acid_sequence(seq) is True
