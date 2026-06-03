#!/usr/bin/env python3
"""
Calculate shape overlay percentages between query and target ligands
using RDKit on the extracted ligands from aligned PyMOL systems
"""

import os
import sys
import csv
import subprocess
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger
from rdkit.Chem.rdShapeHelpers import ShapeTverskyIndex

# Suppress RDKit warnings
RDLogger.DisableLog('rdApp.*')

def export_ligands_from_pymol_session(session_file, output_dir):
    """
    Export ligand coordinates from PyMOL session as SDF files
    """
    # Create PyMOL script to export ligands
    export_script = f"""
import pymol
from pymol import cmd

# Load the session
cmd.load("{session_file}")

# Export each ligand pair
"""

    # Get all ligand pairs from annotations.csv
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

    print(f"Found {len(query_target_pairs)} query-target pairs to analyze")

    # Export ligands for all pairs
    for i, (query_id, target_id, ligand_ccd) in enumerate(query_target_pairs):
        export_script += f"""
cmd.save("{output_dir}/query_ligand_{i}.sdf", "query_ligand_{i}")
cmd.save("{output_dir}/target_ligand_{i}.sdf", "target_ligand_{i}")
print("Exported ligand pair {i}")
"""

    export_script += """
print("Ligand export complete")
"""

    # Write and run the export script
    script_file = "export_ligands.pml"
    with open(script_file, 'w') as f:
        f.write(export_script)

    print("Exporting ligands from PyMOL session...")
    result = subprocess.run(["pymol", "-c", script_file], capture_output=True, text=True)
    print(result.stdout)
    if result.stderr:
        print("Errors:", result.stderr)

    # Clean up
    os.remove(script_file)

    return output_dir

def load_ligand_sdf(sdf_file):
    """
    Load ligand from SDF file
    """
    if not os.path.exists(sdf_file):
        print(f"SDF file not found: {sdf_file}")
        return None

    try:
        # Check file size first
        if os.path.getsize(sdf_file) < 100:
            print(f"SDF file too small: {sdf_file}")
            return None

        # Try SDMolSupplier first
        suppl = Chem.SDMolSupplier(sdf_file)
        mol = next(suppl)

        if mol is None:
            print(f"SDMolSupplier failed for {sdf_file}, trying MolFromMolFile")
            # Try alternative loading method
            mol = Chem.MolFromMolFile(sdf_file)

        # If still None, try with sanitize=False for problematic molecules
        if mol is None:
            print(f"Standard loading failed for {sdf_file}, trying unsanitized load")
            try:
                suppl = Chem.SDMolSupplier(sdf_file, sanitize=False)
                mol = next(suppl)
                if mol:
                    print(f"Loaded with sanitize=False: {mol.GetNumAtoms()} atoms, using unsanitized")
            except:
                pass

        if mol is None:
            print(f"All loading methods failed for {sdf_file}")
            return None

        # Ensure 3D coordinates
        if mol.GetNumConformers() == 0:
            print(f"No 3D coordinates in {sdf_file}, attempting to generate")
            mol = Chem.AddHs(mol)
            AllChem.EmbedMolecule(mol, randomSeed=42)

        # Basic validation
        if mol.GetNumAtoms() < 3:
            print(f"Molecule in {sdf_file} has too few atoms: {mol.GetNumAtoms()}")
            return None

        return mol

    except Exception as e:
        print(f"Error loading {sdf_file}: {e}")
        return None

def calculate_shape_overlap(mol1, mol2):
    """
    Calculate shape overlap percentage between two molecules
    Returns percentage (0-100) of query molecule's shape that overlaps with target
    """
    try:
        if mol1 is None or mol2 is None:
            return None

        # Basic validation
        if mol1.GetNumAtoms() < 3 or mol2.GetNumAtoms() < 3:
            print(f"Molecules too small for shape comparison: {mol1.GetNumAtoms()} vs {mol2.GetNumAtoms()} atoms")
            return None

        # Ensure both molecules have 3D coordinates
        if mol1.GetNumConformers() == 0:
            try:
                mol1 = Chem.AddHs(mol1)
                AllChem.EmbedMolecule(mol1, randomSeed=42)
            except:
                print("Failed to generate 3D coordinates for mol1")
                return None

        if mol2.GetNumConformers() == 0:
            try:
                mol2 = Chem.AddHs(mol2)
                AllChem.EmbedMolecule(mol2, randomSeed=42)
            except:
                print("Failed to generate 3D coordinates for mol2")
                return None

        # Calculate asymmetric shape overlap: what % of query (mol1) shape overlaps with target (mol2)
        # Using Tversky index with alpha=1, beta=0: measures |A∩B| / (|A∩B| + |A-B|)
        # This gives the fraction of query shape that overlaps with target shape
        tversky_index = ShapeTverskyIndex(mol1, mol2, 1.0, 0.0)  # alpha=1, beta=0

        # Convert to percentage
        overlap_percentage = tversky_index * 100

        return round(overlap_percentage, 1)

    except Exception as e:
        print(f"Error calculating shape overlap: {e}")
        return None

def analyze_ligand_shape_overlaps(ligands_dir, output_file, query_target_pairs):
    """
    Analyze shape overlaps for all ligand pairs using existing SDF files
    """
    results = []

    for i, (query_id, target_id, ligand_ccd) in enumerate(query_target_pairs):
        # Find the correct SDF files
        query_sdf = os.path.join(ligands_dir, "queries", f"{query_id}.sdf")

        # For target, find the SDF file by PDB ID
        # First try to match the expected ligand_ccd, otherwise take the first available
        target_sdf = None
        target_dir = os.path.join(ligands_dir, "targets")
        if os.path.exists(target_dir):
            # Parse target_system to get PDB ID
            target_parts = target_id.split('__')
            if len(target_parts) >= 2:
                pdb_id = target_parts[0].lower()  # PDB ID is first part

                # First, try the expected ligand code
                expected_filename = f"{pdb_id}_{ligand_ccd}.sdf"
                expected_path = os.path.join(target_dir, expected_filename)
                if os.path.exists(expected_path):
                    target_sdf = expected_path
                else:
                    # If not found, take the first available SDF for this PDB
                    for sdf_file in os.listdir(target_dir):
                        if sdf_file.startswith(f"{pdb_id}_") and sdf_file.endswith('.sdf'):
                            target_sdf = os.path.join(target_dir, sdf_file)
                            break

        # Load molecules
        query_mol = load_ligand_sdf(query_sdf) if os.path.exists(query_sdf) else None
        target_mol = load_ligand_sdf(target_sdf) if target_sdf and os.path.exists(target_sdf) else None

        if query_mol and target_mol:
            # Calculate shape overlap
            overlap_percentage = calculate_shape_overlap(query_mol, target_mol)

            if overlap_percentage is not None:
                print(f"Pair {i+1}: {overlap_percentage:.1f}% shape overlap ({query_mol.GetNumAtoms()} vs {target_mol.GetNumAtoms()} atoms)")
                results.append({
                    'pair': i+1,
                    'query_id': query_id,
                    'target_id': target_id,
                    'shape_overlap_percent': overlap_percentage,
                    'query_atoms': query_mol.GetNumAtoms(),
                    'target_atoms': target_mol.GetNumAtoms()
                })
            else:
                print(f"Failed to calculate shape overlap for pair {i+1}")
                results.append({
                    'pair': i+1,
                    'query_id': query_id,
                    'target_id': target_id,
                    'shape_overlap_percent': None,
                    'query_atoms': query_mol.GetNumAtoms() if query_mol else 0,
                    'target_atoms': target_mol.GetNumAtoms() if target_mol else 0
                })
        else:
            print(f"Missing molecules for pair {i+1}: query exists={os.path.exists(query_sdf) if query_sdf else False}, target exists={os.path.exists(target_sdf) if target_sdf else False}")
            results.append({
                'pair': i+1,
                'query_id': query_id,
                'target_id': target_id,
                'shape_overlap_percent': None,
                'query_atoms': 0,
                'target_atoms': 0
            })

    # Save results
    with open(output_file, 'w', newline='') as csvfile:
        fieldnames = ['pair', 'query_id', 'target_id', 'shape_overlap_percent', 'query_atoms', 'target_atoms']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    print(f"\nShape overlap analysis complete! Results saved to {output_file}")

    return results

def main():
    # Configuration
    ligands_dir = "ligands"  # Use existing ligand SDF files
    output_file = "ligand_shape_overlaps.csv"

    # Get all ligand pairs from annotations.csv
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

    print(f"Found {len(query_target_pairs)} query-target pairs to analyze")

    # Analyze shape overlaps using existing SDF files
    results = analyze_ligand_shape_overlaps(ligands_dir, output_file, query_target_pairs)

    # Print summary
    valid_results = [r for r in results if r['shape_overlap_percent'] is not None]
    if valid_results:
        overlaps = [r['shape_overlap_percent'] for r in valid_results]
        print("\nSummary:")
        print(f"  Pairs analyzed: {len(query_target_pairs)}")
        print(f"  Valid calculations: {len(valid_results)}")
        print(f"  Mean overlap: {sum(overlaps)/len(overlaps):.1f}%")
        print(f"  Max overlap: {max(overlaps):.1f}%")
        print(f"  Min overlap: {min(overlaps):.1f}%")

    print(f"\nAnalysis complete! Check {output_file} for detailed results.")
    print(f"Analysis used ligand SDF files from {ligands_dir}/")

if __name__ == "__main__":
    main()
