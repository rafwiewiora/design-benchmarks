#!/usr/bin/env python3
"""
Create SDF files for all query and target ligands
- Query ligands: Copy from ground_truth/*/ligand_files/
- Target ligands: Get SMILES from PDB API and generate 3D structures with RDKit
"""

import os
import sys
import csv
import requests
import shutil
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit import RDLogger

# Suppress RDKit warnings
RDLogger.DisableLog('rdApp.*')

def get_ligand_smiles_from_pdb(ligand_code):
    """
    Get SMILES for a ligand from PDB API
    """
    try:
        # PDB API endpoint for chemical components
        url = f"https://data.rcsb.org/rest/v1/core/chemcomp/{ligand_code}"
        response = requests.get(url, timeout=10)
        response.raise_for_status()

        data = response.json()
        if 'rcsb_chem_comp_descriptor' in data:
            descriptors = data['rcsb_chem_comp_descriptor']
            # Try different SMILES fields
            for field in ['smiles', 'smiles_stereo', 'canonical_smiles']:
                if field in descriptors and descriptors[field]:
                    return descriptors[field]

        print(f"No SMILES found for {ligand_code}")
        return None

    except Exception as e:
        print(f"Error getting SMILES for {ligand_code}: {e}")
        return None

def smiles_to_3d_sdf(smiles, output_sdf, title="ligand"):
    """
    Convert SMILES to 3D SDF using RDKit
    """
    try:
        # Parse SMILES
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            print(f"Failed to parse SMILES: {smiles}")
            return False

        # Add hydrogens
        mol = Chem.AddHs(mol)

        # Generate 3D coordinates
        if AllChem.EmbedMolecule(mol, randomSeed=42) == -1:
            print(f"Failed to generate 3D coordinates for SMILES: {smiles}")
            return False

        # Optimize geometry
        AllChem.MMFFOptimizeMolecule(mol)

        # Write to SDF
        writer = Chem.SDWriter(output_sdf)
        mol.SetProp("_Name", title)
        writer.write(mol)
        writer.close()

        print(f"Generated 3D SDF for {title}: {output_sdf}")
        return True

    except Exception as e:
        print(f"Error converting SMILES to 3D: {e}")
        return False

def create_ligand_folders():
    """
    Create folders and collect all ligands
    """
    # Create output directories
    ligands_dir = "ligands"
    queries_dir = os.path.join(ligands_dir, "queries")
    targets_dir = os.path.join(ligands_dir, "targets")

    os.makedirs(queries_dir, exist_ok=True)
    os.makedirs(targets_dir, exist_ok=True)

    return ligands_dir, queries_dir, targets_dir

def process_query_ligands(queries_dir, ground_truth_dir):
    """
    Copy query ligands from ground_truth
    """
    copied = 0
    for query_dir in os.listdir(ground_truth_dir):
        query_path = os.path.join(ground_truth_dir, query_dir)
        if not os.path.isdir(query_path):
            continue

        ligand_files_dir = os.path.join(query_path, "ligand_files")
        if not os.path.exists(ligand_files_dir):
            continue

        # Find SDF files
        sdf_files = [f for f in os.listdir(ligand_files_dir) if f.endswith('.sdf')]
        if not sdf_files:
            continue

        # Copy the first SDF file
        src_sdf = os.path.join(ligand_files_dir, sdf_files[0])
        dst_sdf = os.path.join(queries_dir, f"{query_dir}.sdf")

        shutil.copy2(src_sdf, dst_sdf)
        copied += 1

    print(f"Copied {copied} query ligand SDFs")
    return copied

def process_target_ligands(targets_dir, ligand_mapping):
    """
    Generate target ligand SDFs from SMILES
    """
    generated = 0
    failed = 0

    for pdb_id, ligand_codes in ligand_mapping.items():
        for ligand_code in ligand_codes:
            # Get SMILES from PDB API
            smiles = get_ligand_smiles_from_pdb(ligand_code)
            if smiles is None:
                print(f"Skipping {ligand_code} - no SMILES found")
                failed += 1
                continue

            # Generate 3D SDF
            output_sdf = os.path.join(targets_dir, f"{pdb_id}_{ligand_code}.sdf")
            if smiles_to_3d_sdf(smiles, output_sdf, f"{pdb_id}_{ligand_code}"):
                generated += 1
            else:
                failed += 1

    print(f"Generated {generated} target ligand SDFs, failed: {failed}")
    return generated, failed

def extract_ligand_codes_from_annotations():
    """
    Extract ligand codes from annotations.csv instead of PDB files
    """
    ligand_mapping = {}

    with open('annotations.csv', 'r') as f:
        reader = csv.reader(f)
        header = next(reader)
        for row in reader:
            if len(row) > 19:
                ligand_ccd = row[1]  # ligand_ccd_code
                target_system = row[17]  # target_system
                if target_system and ligand_ccd:
                    pdb_id = target_system.split('__')[0].lower()
                    if pdb_id not in ligand_mapping:
                        ligand_mapping[pdb_id] = set()
                    ligand_mapping[pdb_id].add(ligand_ccd)

    # Convert sets to lists
    for pdb_id in ligand_mapping:
        ligand_mapping[pdb_id] = list(ligand_mapping[pdb_id])

    return ligand_mapping

def main():
    # Directories
    ground_truth_dir = "/Users/rafalwiewiora/Downloads/ground_truth"
    target_structures_dir = "target_structures"

    # Create output folders
    ligands_dir, queries_dir, targets_dir = create_ligand_folders()

    # Process query ligands
    print("Processing query ligands...")
    query_count = process_query_ligands(queries_dir, ground_truth_dir)

    # Extract ligand codes from annotations.csv
    print("Extracting ligand codes from annotations.csv...")
    ligand_mapping = extract_ligand_codes_from_annotations()
    print(f"Found ligands in {len(ligand_mapping)} unique PDB IDs")

    # Process target ligands
    print("Processing target ligands...")
    target_count, failed_count = process_target_ligands(targets_dir, ligand_mapping)

    # Summary
    print("\nSummary:")
    print(f"  Query ligands copied: {query_count}")
    print(f"  Target ligands generated: {target_count}")
    print(f"  Target ligands failed: {failed_count}")
    print(f"  Total ligands: {query_count + target_count}")
    print(f"  Output directory: {ligands_dir}")

    # Create a README
    readme_path = os.path.join(ligands_dir, "README.md")
    with open(readme_path, 'w') as f:
        f.write("# Ligand SDF Collection\n\n")
        f.write("This directory contains 3D SDF files for all query and target ligands.\n\n")
        f.write("## Structure:\n")
        f.write("- `queries/`: Ligand SDFs copied from ground_truth data\n")
        f.write("- `targets/`: Ligand SDFs generated from PDB SMILES data\n\n")
        f.write("## Generation:\n")
        f.write("- Query ligands: Direct copy from ground_truth/*/ligand_files/\n")
        f.write("- Target ligands: SMILES retrieved from PDB API, 3D coordinates generated with RDKit\n\n")
        f.write(f"Total: {query_count + target_count} ligand structures\n")

if __name__ == "__main__":
    main()
