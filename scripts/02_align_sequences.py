#!/usr/bin/env encoding=utf-8
"""
Step 2: Perform Multiple Sequence Alignment (MSA) using EBI Clustal Omega REST API.
Submits the curated sequences, polls for status, downloads results in FASTA & Clustal formats,
and performs basic validation.
"""

import sys
import time
from pathlib import Path
import requests

# Ensure we can import from src/
sys.path.append(str(Path(__file__).resolve().parent.parent))
from src.utils.sequence_utils import parse_fasta

SUBMIT_URL = "https://www.ebi.ac.uk/Tools/services/rest/clustalo/run"
STATUS_URL = "https://www.ebi.ac.uk/Tools/services/rest/clustalo/status/{job_id}"
RESULT_URL = "https://www.ebi.ac.uk/Tools/services/rest/clustalo/result/{job_id}/{res_type}"

def submit_alignment_job(fasta_content: str) -> str:
    """
    Submits the FASTA content to the EBI Clustal Omega REST API.
    """
    data = {
        "email": "arshia.bioinformatics@example.com",
        "title": "RecA-RadA-RAD51-Phylogeny",
        "sequence": fasta_content,
        "stype": "protein",
        "guidetreeout": "false",
        "dnamatrix": "dnaman",
        "clustalcolors": "false",
        "order": "aligned"
    }
    
    print("Submitting MSA job to EBI Clustal Omega...")
    response = requests.post(SUBMIT_URL, data=data)
    response.raise_for_status()
    
    job_id = response.text.strip()
    print(f"Job submitted successfully. Job ID: {job_id}")
    return job_id

def poll_job_status(job_id: str, interval: int = 5, timeout: int = 300) -> bool:
    """
    Polls the EBI server for the job status.
    """
    elapsed = 0
    print("Waiting for alignment job to complete...")
    
    while elapsed < timeout:
        url = STATUS_URL.format(job_id=job_id)
        response = requests.get(url)
        response.raise_for_status()
        status = response.text.strip()
        
        print(f"Status: {status} ({elapsed}s elapsed)")
        
        if status == "FINISHED":
            return True
        elif status in ("ERROR", "FAILURE"):
            print(f"Job failed with status: {status}")
            return False
            
        time.sleep(interval)
        elapsed += interval
        
    print("Job timed out.")
    return False

def retrieve_result(job_id: str, res_type: str) -> str:
    """
    Retrieves the job result in the specified format.
    """
    url = RESULT_URL.format(job_id=job_id, res_type=res_type)
    response = requests.get(url)
    response.raise_for_status()
    return response.text

def validate_alignment(alignment_path: Path):
    """
    Validates that the output alignment is formatted correctly and non-empty.
    """
    seqs = parse_fasta(alignment_path)
    if not seqs:
        raise ValueError("Alignment file is empty.")
        
    length = len(seqs[0][1])
    print(f"Validation: Found {len(seqs)} aligned sequences.")
    print(f"Alignment length: {length} positions.")
    
    for header, seq in seqs:
        if len(seq) != length:
            raise ValueError(f"Sequence '{header}' length ({len(seq)}) does not match alignment length ({length}).")
        if not seq.replace("-", ""):
            raise ValueError(f"Sequence '{header}' consists entirely of gaps.")
            
    # Check for columns that are all gaps
    for col_idx in range(length):
        column = [seq[col_idx] for _, seq in seqs]
        if all(char == "-" for char in column):
            raise ValueError(f"Found column at position {col_idx} that consists entirely of gaps.")
            
    print("Alignment validation passed successfully!")

def main():
    project_root = Path(__file__).resolve().parent.parent
    input_path = project_root / "results" / "sequences" / "reca_homologs.fasta"
    align_dir = project_root / "results" / "alignment"
    align_dir.mkdir(parents=True, exist_ok=True)
    
    fasta_out_path = align_dir / "reca_aligned.fasta"
    clustal_out_path = align_dir / "reca_aligned.clustal"
    
    if not input_path.exists():
        print(f"Input file not found: {input_path}")
        sys.exit(1)
        
    with open(input_path, "r", encoding="utf-8") as f:
        fasta_content = f.read()
        
    try:
        job_id = submit_alignment_job(fasta_content)
        success = poll_job_status(job_id)
        
        if not success:
            print("MSA job did not finish successfully.")
            sys.exit(1)
            
        print("Retrieving aligned FASTA (type: fa)...")
        fasta_align = retrieve_result(job_id, "fa")
        with open(fasta_out_path, "w", encoding="utf-8") as f:
            f.write(fasta_align)
        print(f"Saved aligned FASTA to {fasta_out_path}")
        
        print("Retrieving Clustal format (type: aln-clustal_num)...")
        clustal_align = retrieve_result(job_id, "aln-clustal_num")
        with open(clustal_out_path, "w", encoding="utf-8") as f:
            f.write(clustal_align)
        print(f"Saved Clustal alignment to {clustal_out_path}")
        
        # Validate output
        validate_alignment(fasta_out_path)
        
    except Exception as e:
        print(f"Error occurred during sequence alignment: {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()
