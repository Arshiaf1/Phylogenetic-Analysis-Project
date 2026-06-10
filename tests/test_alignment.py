"""
Unit tests for Multiple Sequence Alignment (MSA) files
and trimming validation.
"""

from pathlib import Path
from src.utils.sequence_utils import parse_fasta

def test_raw_alignment():
    """
    Validate that the raw alignment file exists and is formatted correctly.
    """
    project_root = Path(__file__).resolve().parent.parent
    align_path = project_root / "results" / "alignment" / "reca_aligned.fasta"
    
    assert align_path.exists(), "Alignment file does not exist. Run scripts/02_align_sequences.py first."
    
    seqs = parse_fasta(align_path)
    assert len(seqs) == 15, f"Expected 15 aligned sequences, but found {len(seqs)}"
    
    align_len = len(seqs[0][1])
    for header, seq in seqs:
        assert len(seq) == align_len, f"Sequence '{header}' length does not match alignment length {align_len}"
        assert seq.replace("-", ""), f"Sequence '{header}' is empty (only gaps)"

def test_trimmed_alignment():
    """
    Validate that the trimmed alignment file exists, is shorter than raw alignment,
    and has no columns with >50% gaps.
    """
    project_root = Path(__file__).resolve().parent.parent
    raw_path = project_root / "results" / "alignment" / "reca_aligned.fasta"
    trimmed_path = project_root / "results" / "alignment" / "reca_aligned_trimmed.fasta"
    
    assert trimmed_path.exists(), "Trimmed alignment file does not exist. Run scripts/03_build_tree.py first."
    
    raw_seqs = parse_fasta(raw_path)
    trimmed_seqs = parse_fasta(trimmed_path)
    
    assert len(trimmed_seqs) == 15, f"Expected 15 trimmed sequences, but found {len(trimmed_seqs)}"
    
    raw_len = len(raw_seqs[0][1])
    trimmed_len = len(trimmed_seqs[0][1])
    
    assert trimmed_len < raw_len, f"Trimming failed: trimmed length ({trimmed_len}) is not less than raw length ({raw_len})"
    
    # Check that no column in trimmed alignment has >50% gaps
    num_seqs = len(trimmed_seqs)
    for col_idx in range(trimmed_len):
        col_chars = [record[1][col_idx] for record in trimmed_seqs]
        gap_count = col_chars.count("-")
        gap_fraction = gap_count / num_seqs
        assert gap_fraction <= 0.5, f"Column {col_idx} in trimmed alignment has {gap_fraction*100}% gaps, which exceeds 50%"
