"""
Sequence processing utility functions for phylogenetic analysis.
Provides functions for FASTA parsing, validation, and curation of amino acid sequences.
"""

import re
from pathlib import Path
from typing import Dict, List, Tuple

def parse_fasta(file_path: Path) -> List[Tuple[str, str]]:
    """
    Parses a FASTA file and returns a list of (header, sequence) tuples.
    
    Parameters
    ----------
    file_path : pathlib.Path
        Path to the FASTA file.
        
    Returns
    -------
    List[Tuple[str, str]]
        List of (header, sequence) tuples.
    """
    sequences = []
    current_header = None
    current_seq = []
    
    with open(file_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_header is not None:
                    sequences.append((current_header, "".join(current_seq)))
                current_header = line[1:]
                current_seq = []
            else:
                current_seq.append(line)
        if current_header is not None:
            sequences.append((current_header, "".join(current_seq)))
            
    return sequences

def clean_fasta_header(header: str) -> str:
    """
    Cleans a FASTA header line to generate a standardized ID for downstream analysis.
    Typically converts 'sp|P0A7E9|RECA_ECOLI RecA protein...' into 'E_coli_P0A7E9'.
    
    Parameters
    ----------
    header : str
        The raw FASTA header line (excluding the '>' symbol).
        
    Returns
    -------
    str
        Standardized identifier containing genus, species abbreviation, and accession.
    """
    # Try parsing UniProt header: sp|Accession|EntryName Description
    uniprot_pattern = r"^sp\|([^|]+)\|(\w+)\s+(.*)$"
    match = re.match(uniprot_pattern, header)
    if match:
        accession = match.group(1)
        entry_name = match.group(2)
        # Entry name is typically GENE_SPECI (e.g., RECA_ECOLI)
        parts = entry_name.split("_")
        if len(parts) >= 2:
            gene = parts[0]
            species = parts[1].capitalize()
            return f"{species}_{accession}_{gene}"
        return f"{entry_name}_{accession}"
        
    # Fallback to alphanumeric cleaning
    cleaned = re.sub(r"[^\w\s|-]", "", header)
    cleaned = re.sub(r"\s+", "_", cleaned)
    return cleaned

def validate_amino_acid_sequence(sequence: str) -> bool:
    """
    Validates that a sequence contains only standard single-letter amino acid codes.
    Allowed: A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y (and X, B, Z, J, U, O for degenerate)
    
    Parameters
    ----------
    sequence : str
        The amino acid sequence to validate.
        
    Returns
    -------
    bool
        True if the sequence is valid, False otherwise.
    """
    if not sequence:
        return False
    # Check for standard + common ambiguous amino acids
    valid_chars = set("ACDEFGHIKLMNPQRSTVWYXBZJUO*")
    return all(char.upper() in valid_chars for char in sequence)

def get_sequence_composition(sequence: str) -> Dict[str, float]:
    """
    Calculates the frequency of each amino acid residue in the sequence.
    
    Parameters
    ----------
    sequence : str
        The amino acid sequence.
        
    Returns
    -------
    Dict[str, float]
        Dictionary mapping each residue to its percentage frequency.
    """
    if not sequence:
        return {}
    
    length = len(sequence)
    composition = {}
    for char in sequence.upper():
        composition[char] = composition.get(char, 0) + 1
        
    return {k: (v / length) * 100 for k, v in composition.items()}

def curate_sequence_set(
    input_file: Path,
    output_file: Path,
    min_length: int = 280,
    max_length: int = 450
) -> List[Tuple[str, str]]:
    """
    Filters a sequence set by length, validates amino acids, and standardizes headers.
    Writes the curated sequences to output_file.
    
    Parameters
    ----------
    input_file : pathlib.Path
        Path to raw FASTA.
    output_file : pathlib.Path
        Path where curated FASTA will be written.
    min_length : int
        Minimum sequence length threshold.
    max_length : int
        Maximum sequence length threshold.
        
    Returns
    -------
    List[Tuple[str, str]]
        List of curated (header, sequence) tuples.
    """
    raw_seqs = parse_fasta(input_file)
    curated_seqs = []
    
    for header, seq in raw_seqs:
        seq = seq.strip().replace(" ", "")
        if not (min_length <= len(seq) <= max_length):
            continue
        if not validate_amino_acid_sequence(seq):
            continue
            
        new_header = clean_fasta_header(header)
        curated_seqs.append((new_header, seq))
        
    # Write curated set
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with open(output_file, "w", encoding="utf-8") as f:
        for header, seq in curated_seqs:
            f.write(f">{header}\n{seq}\n")
            
    return curated_seqs
