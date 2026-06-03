#!/usr/bin/env python3
"""
Shape overlay analysis for query vs target ligands using RDKit
"""

import os
import sys
import csv
import subprocess
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger
from rdkit.Chem.rdShapeHelpers import ShapeTanimotoDist
import numpy as np

# Suppress RDKit warnings
RDLogger.DisableLog('rdApp.*')

def extract_ligand_from_pdb(pdb_file, output_sdf):
    """
    Extract the main ligand from PDB file (largest non-water HETATM molecule)
    """
    try:
        # Read the PDB file and find all HETATM residue names
        het_residues = {}
        with open(pdb_file, 'r') as f:
            for line in f:
                if line.startswith('HETATM'):
                    residue_name = line[17:20].strip()
                    if residue_name not in ['HOH', 'WAT', 'SO4', 'PO4', 'CL', 'NA', 'MG', 'CA', 'ZN', 'FE']:
                        if residue_name not in het_residues:
                            het_residues[residue_name] = []
                        het_residues[residue_name].append(line.rstrip())

        if not het_residues:
            print(f"No ligand HETATM records found in {pdb_file}")
            return None

        # Find the residue with the most atoms (likely the main ligand)
        main_ligand = max(het_residues.items(), key=lambda x: len(x[1]))
        ligand_code, hetatm_lines = main_ligand

        print(f"Extracting ligand {ligand_code} with {len(hetatm_lines)} atoms from {pdb_file}")

        # Create a temporary PDB file with just the ligand
        temp_pdb = output_sdf.replace('.sdf', '_temp.pdb')
        with open(temp_pdb, 'w') as f:
            f.write('HEADER    LIGAND EXTRACTION\n')
            for line in hetatm_lines:
                f.write(line + '\n')
            f.write('END\n')

        # Convert PDB to SDF using RDKit
        mol = Chem.MolFromPDBFile(temp_pdb, removeHs=False)
        if mol is None:
            print(f"Failed to parse ligand {ligand_code} from {temp_pdb}")
            os.remove(temp_pdb)
            return None

        # Add hydrogens and generate 3D coordinates if needed
        mol = Chem.AddHs(mol)
        if mol.GetNumConformers() == 0:
            AllChem.EmbedMolecule(mol, randomSeed=42)

        # Write to SDF
        writer = Chem.SDWriter(output_sdf)
        writer.write(mol)
        writer.close()

        os.remove(temp_pdb)
        return mol

    except Exception as e:
        print(f"Error extracting ligand from {pdb_file}: {e}")
        return None

def load_ligand_sdf(sdf_file):
    """
    Load ligand from SDF file
    """
    try:
        suppl = Chem.SDMolSupplier(sdf_file)
        mol = next(suppl)
        if mol is None:
            print(f"Failed to load molecule from {sdf_file}")
            return None
        return mol
    except Exception as e:
        print(f"Error loading {sdf_file}: {e}")
        return None

def compute_shape_similarity(mol1, mol2):
    """
    Compute shape similarity between two molecules using ShapeTanimotoDist
    """
    try:
        if mol1 is None or mol2 is None:
            return None

        # Prepare molecules (add hydrogens, generate 3D coords if needed)
        mol1 = Chem.AddHs(mol1)
        mol2 = Chem.AddHs(mol2)

        # Generate 3D coordinates if not present
        if mol1.GetNumConformers() == 0:
            AllChem.EmbedMolecule(mol1, randomSeed=42)
        if mol2.GetNumConformers() == 0:
            AllChem.EmbedMolecule(mol2, randomSeed=42)

        # Compute shape similarity using Tanimoto distance
        # ShapeTanimotoDist returns distance (0=identical, higher=different)
        # Convert to similarity score (1=identical, 0=different)
        distance = ShapeTanimotoDist(mol1, mol2)
        similarity = 1.0 / (1.0 + distance)  # Convert distance to similarity

        return similarity

    except Exception as e:
        print(f"Error computing shape similarity: {e}")
        return None

def analyze_ligand_shapes(query_target_pairs, ground_truth_dir, target_structures_dir, output_file):
    """
    Analyze shape similarity for all query-target pairs
    """
    results = []

    for i, (query_id, target_id, ligand_ccd) in enumerate(query_target_pairs):
        print(f"Analyzing pair {i+1}: {query_id} vs {target_id}")

        # Parse system IDs to get ligand chain info
        query_info = parse_system_id(query_id)
        target_info = parse_system_id(target_id)

        # Load query ligand
        query_ligand_dir = os.path.join(ground_truth_dir, query_id, 'ligand_files')
        if os.path.exists(query_ligand_dir):
            sdf_files = [f for f in os.listdir(query_ligand_dir) if f.endswith('.sdf')]
            if sdf_files:
                query_sdf = os.path.join(query_ligand_dir, sdf_files[0])  # Take first SDF file
                query_mol = load_ligand_sdf(query_sdf)
            else:
                print(f"No SDF files found for query {query_id}")
                query_mol = None
        else:
            print(f"Ligand directory not found for query {query_id}")
            query_mol = None

        # Load target ligand
        target_pdb = os.path.join(target_structures_dir, f"{target_info['pdb_id']}_chains.pdb")
        if os.path.exists(target_pdb):
            # Extract main ligand from target PDB
            target_sdf = os.path.join(target_structures_dir, f"{target_info['pdb_id']}_ligand.sdf")
            target_mol = extract_ligand_from_pdb(target_pdb, target_sdf)
        else:
            print(f"Target PDB not found for {target_id}")
            target_mol = None

        # Compute shape similarity
        if query_mol is not None and target_mol is not None:
            similarity_score = compute_shape_similarity(query_mol, target_mol)
            if similarity_score is not None:
                print(".3f")
                results.append({
                    'query_id': query_id,
                    'target_id': target_id,
                    'shape_similarity': round(similarity_score, 3),
                    'query_atoms': query_mol.GetNumAtoms(),
                    'target_atoms': target_mol.GetNumAtoms()
                })
            else:
                print(f"Failed to compute shape similarity for {query_id} vs {target_id}")
                results.append({
                    'query_id': query_id,
                    'target_id': target_id,
                    'shape_similarity': None,
                    'query_atoms': query_mol.GetNumAtoms() if query_mol else 0,
                    'target_atoms': target_mol.GetNumAtoms() if target_mol else 0
                })
        else:
            print(f"Missing molecules for {query_id} vs {target_id}")
            results.append({
                'query_id': query_id,
                'target_id': target_id,
                'shape_similarity': None,
                'query_atoms': query_mol.GetNumAtoms() if query_mol else 0,
                'target_atoms': target_mol.GetNumAtoms() if target_mol else 0
            })

    # Save results to CSV
    import csv
    with open(output_file, 'w', newline='') as csvfile:
        fieldnames = ['query_id', 'target_id', 'shape_similarity', 'query_atoms', 'target_atoms']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    print(f"\nShape analysis complete! Results saved to {output_file}")
    return results

def parse_system_id(system_id):
    """
    Parse system ID format: {pdb_id}__{model}__{chains}__{ligand_chain}
    """
    parts = system_id.split('__')
    if len(parts) != 4:
        raise ValueError(f"Invalid system ID format: {system_id}")

    pdb_id = parts[0].lower()
    model = int(parts[1])

    # Parse chains - format is like "1.A" or "1.A_1.B_1.C"
    chain_part = parts[2]
    protein_chains = chain_part.split('_') if '_' in chain_part else [chain_part]

    # Ligand chain
    ligand_chain = parts[3] if parts[3] else None

    return {
        'pdb_id': pdb_id,
        'model': model,
        'protein_chains': protein_chains,
        'ligand_chain': ligand_chain,
        'system_id': system_id
    }

def main():
    # Get query-target pairs (same as process_structures.py)
    query_target_pairs = []
    seen_queries = set()

    with open('annotations.csv', 'r') as f:
        reader = csv.reader(f)
        header = next(reader)  # Skip header
        for row in reader:
            if len(row) > 19:  # Make sure we have enough columns
                ligand_ccd = row[1]  # ligand_ccd_code
                query_system = row[17]  # query_system
                target_system = row[18]  # target_system
                if query_system and target_system and ligand_ccd and query_system not in seen_queries:
                    query_target_pairs.append((query_system, target_system, ligand_ccd))
                    seen_queries.add(query_system)
                    if len(query_target_pairs) >= 100:  # Same limit as process_structures.py
                        break

    print(f"Analyzing shape similarity for {len(query_target_pairs)} query-target pairs")

    # Directories
    ground_truth_dir = "/Users/rafalwiewiora/Downloads/ground_truth"
    target_structures_dir = "target_structures"
    output_file = "ligand_shape_similarity.csv"

    # Run analysis
    results = analyze_ligand_shapes(query_target_pairs, ground_truth_dir, target_structures_dir, output_file)

    # Print summary
    valid_scores = [r for r in results if r['shape_similarity'] is not None]
    if valid_scores:
        scores = [r['shape_similarity'] for r in valid_scores]
        print("\nSummary:")
        print(f"  Pairs analyzed: {len(results)}")
        print(f"  Valid shape scores: {len(valid_scores)}")
        print(f"  Mean shape similarity: {np.mean(scores):.3f}")
        print(f"  Median shape similarity: {np.median(scores):.3f}")
        print(f"  Std shape similarity: {np.std(scores):.3f}")

if __name__ == "__main__":
    main()
