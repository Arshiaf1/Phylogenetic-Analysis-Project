#!/usr/bin/env encoding=utf-8
"""
Step 1: Fetch RecA/RadA/RAD51 sequences from UniProt REST API.
Retrieves reviewed sequences for 15 target species, generates metadata, and curates them.
"""

import csv
import sys
from pathlib import Path
import requests

# Ensure we can import from src/
sys.path.append(str(Path(__file__).resolve().parent.parent))
from src.utils.sequence_utils import curate_sequence_set

# Target Swiss-Prot accessions representing the 3 domains of life (reviewed, no inteins)
TARGETS = {
    # Bacteria (RecA)
    "P0A7G6": {"domain": "Bacteria", "phylum": "Pseudomonadota", "species": "Escherichia coli"},
    "P16971": {"domain": "Bacteria", "phylum": "Bacillota", "species": "Bacillus subtilis"},
    "Q5SHB2": {"domain": "Bacteria", "phylum": "Deinococcota", "species": "Thermus thermophilus"},
    "Q59560": {"domain": "Bacteria", "phylum": "Actinomycetota", "species": "Mycobacterium smegmatis"},
    "P74737": {"domain": "Bacteria", "phylum": "Cyanobacteria", "species": "Synechocystis sp. PCC 6803"},
    # Archaea (RadA)
    "B0R7Y4": {"domain": "Archaea", "phylum": "Halobacteriota", "species": "Halobacterium salinarum"},
    "Q49593": {"domain": "Archaea", "phylum": "Methanobacteriota", "species": "Methanocaldococcus jannaschii"},
    "Q55075": {"domain": "Archaea", "phylum": "Thermoproteota", "species": "Sulfolobus solfataricus"},
    "O74036": {"domain": "Archaea", "phylum": "Thermoproteota", "species": "Pyrococcus furiosus"},
    "O29269": {"domain": "Archaea", "phylum": "Halobacteriota", "species": "Archaeoglobus fulgidus"},
    # Eukaryota (RAD51)
    "Q06609": {"domain": "Eukaryota", "phylum": "Chordata", "species": "Homo sapiens"},
    "P25454": {"domain": "Eukaryota", "phylum": "Ascomycota", "species": "Saccharomyces cerevisiae"},
    "P94102": {"domain": "Eukaryota", "phylum": "Streptophyta", "species": "Arabidopsis thaliana"},
    "Q27297": {"domain": "Eukaryota", "phylum": "Arthropoda", "species": "Drosophila melanogaster"},
    "Q91918": {"domain": "Eukaryota", "phylum": "Chordata", "species": "Xenopus laevis"}
}

UNIPROT_API_URL = "https://rest.uniprot.org/uniprotkb/search"

def fetch_uniprot_data() -> list:
    """
    Queries the UniProt REST API to fetch JSON data for the target accessions.
    """
    accession_query = " OR ".join([f"accession:{acc}" for acc in TARGETS.keys()])
    params = {
        "query": accession_query,
        "format": "json",
        "size": 50
    }
    
    print("Querying UniProt REST API...")
    response = requests.get(UNIPROT_API_URL, params=params)
    response.raise_for_status()
    
    data = response.json()
    return data.get("results", [])

def main():
    # Define paths
    project_root = Path(__file__).resolve().parent.parent
    raw_dir = project_root / "data" / "raw"
    metadata_dir = project_root / "data" / "metadata"
    processed_dir = project_root / "data" / "processed"
    results_seq_dir = project_root / "results" / "sequences"
    
    raw_dir.mkdir(parents=True, exist_ok=True)
    metadata_dir.mkdir(parents=True, exist_ok=True)
    processed_dir.mkdir(parents=True, exist_ok=True)
    results_seq_dir.mkdir(parents=True, exist_ok=True)
    
    raw_fasta_path = raw_dir / "homologs_raw.fasta"
    query_fasta_path = raw_dir / "query_reca_ecoli.fasta"
    metadata_csv_path = metadata_dir / "sequence_metadata.csv"
    curated_fasta_path = results_seq_dir / "reca_homologs.fasta"
    
    try:
        results = fetch_uniprot_data()
    except Exception as e:
        print(f"Error querying UniProt API: {e}")
        sys.exit(1)
        
    print(f"Retrieved {len(results)} records from UniProt.")
    
    # Process results
    metadata_rows = []
    raw_fasta_lines = []
    query_fasta_lines = []
    
    for entry in results:
        accession = entry.get("primaryAccession")
        if accession not in TARGETS:
            continue
            
        seq_obj = entry.get("sequence", {})
        seq_str = seq_obj.get("value", "")
        seq_len = seq_obj.get("length", 0)
        
        # Get organism metadata
        org_obj = entry.get("organism", {})
        scientific_name = org_obj.get("scientificName", "")
        taxon_id = org_obj.get("taxonId", "")
        
        # Get gene name
        genes = entry.get("genes", [])
        gene_name = genes[0].get("geneName", {}).get("value", "N/A") if genes else "N/A"
        
        # Get recommended name
        protein_desc = entry.get("proteinDescription", {})
        rec_name = protein_desc.get("recommendedName", {}).get("fullName", {}).get("value", "Unknown RecA/RadA/RAD51 homolog")
        
        target_info = TARGETS[accession]
        domain = target_info["domain"]
        phylum = target_info["phylum"]
        species_name = target_info["species"]
        
        # UniProt format fasta header
        header = f"sp|{accession}|{gene_name}_{domain[:3].upper()} {rec_name} OS={scientific_name} OX={taxon_id} GN={gene_name} PE=1 SV=1"
        
        raw_fasta_lines.append(f">{header}\n{seq_str}\n")
        
        # Reference sequence for E. coli
        if accession == "P0A7G6":
            query_fasta_lines.append(f">{header}\n{seq_str}\n")
            
        metadata_rows.append({
            "Accession": accession,
            "Species": species_name,
            "ScientificName": scientific_name,
            "TaxonID": taxon_id,
            "Domain": domain,
            "Phylum": phylum,
            "Gene": gene_name,
            "ProteinName": rec_name,
            "Length": seq_len
        })
        
    # Save raw FASTA
    with open(raw_fasta_path, "w", encoding="utf-8") as f:
        f.writelines(raw_fasta_lines)
    print(f"Saved raw sequences to {raw_fasta_path}")
    
    # Save query FASTA
    with open(query_fasta_path, "w", encoding="utf-8") as f:
        f.writelines(query_fasta_lines)
    print(f"Saved E. coli RecA query sequence to {query_fasta_path}")
    
    # Save metadata CSV
    metadata_fields = [
        "Accession", "Species", "ScientificName", "TaxonID",
        "Domain", "Phylum", "Gene", "ProteinName", "Length"
    ]
    with open(metadata_csv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=metadata_fields)
        writer.writeheader()
        writer.writerows(metadata_rows)
    print(f"Saved sequence metadata to {metadata_csv_path}")
    
    # Standardize & curate sequence set using library function
    print("Running curation and standardization of headers...")
    curated_seqs = curate_sequence_set(raw_fasta_path, curated_fasta_path)
    print(f"Curated {len(curated_seqs)} sequences and saved to {curated_fasta_path}")
    
    # Copy curated sequences to data/processed for completeness
    processed_fasta_path = processed_dir / "homologs_curated.fasta"
    with open(processed_fasta_path, "w", encoding="utf-8") as f:
        for header, seq in curated_seqs:
            f.write(f">{header}\n{seq}\n")
    print(f"Saved duplicates to {processed_fasta_path} for workflow compatibility.")

if __name__ == "__main__":
    main()
