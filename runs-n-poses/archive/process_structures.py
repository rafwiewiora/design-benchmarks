#!/usr/bin/env python3
"""
Script to download target PDB structures, extract chains, and create PyMOL alignment session
for comparing query vs target systems from annotations.csv
"""

import os
import sys
import csv
import requests
import subprocess
import shutil
from pathlib import Path

def parse_system_id(system_id):
    """
    Parse system ID format: {pdb_id}__{model}__{chains}__{ligand_chain}

    Examples:
    - 8c70__1__1.A__1.B -> pdb: 8c70, model: 1, chains: ['1.A'], ligand: '1.B'
    - 5m0e__1__1.A__1.D_1.T_1.U_1.V -> pdb: 5m0e, model: 1, chains: ['1.A', '1.D', '1.T', '1.U', '1.V'], ligand: None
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

def download_pdb(pdb_id, output_dir):
    """Download PDB file from PDB database"""
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
    output_file = os.path.join(output_dir, f"{pdb_id}.pdb")

    if os.path.exists(output_file):
        print(f"PDB file {output_file} already exists, skipping download")
        return output_file

    print(f"Downloading {pdb_id} from {url}")
    response = requests.get(url)
    response.raise_for_status()

    with open(output_file, 'w') as f:
        f.write(response.text)

    return output_file

def extract_chains(pdb_file, chains, output_file):
    """Extract specific chains from PDB file using pdb-tools"""
    try:
        # Use pdb_selchain to extract chains
        chain_ids = [chain.split('.')[-1] for chain in chains]  # Extract chain letters
        chain_arg = ','.join(chain_ids)
        chain_selector = f"-{chain_arg}"

        cmd = ['pdb_selchain', chain_selector, pdb_file]
        print(f"Running: {' '.join(cmd)}")

        with open(output_file, 'w') as f:
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
            f.write(result.stdout)

        print(f"Extracted chains to {output_file}")
        return True

    except subprocess.CalledProcessError as e:
        print(f"Error extracting chains: {e}")
        print(f"stderr: {e.stderr}")
        return False
    except FileNotFoundError:
        print("pdb-tools not found. Please install with: pip install pdb-tools")
        return False

def create_pymol_script(query_target_pairs, output_dir, session_file):
    """Create PyMOL script for alignment"""
    script_content = """
import pymol
from pymol import cmd

# Initialize PyMOL
cmd.reinitialize()

# Load and align structures
"""

    # Load and align systems in interleaved order: target_1, query_1, target_2, query_2, etc.
    for i, (query_id, target_id, ligand_ccd) in enumerate(query_target_pairs):
        query_info = parse_system_id(query_id)
        target_info = parse_system_id(target_id)
        target_pdb = os.path.join(output_dir, f"{target_info['pdb_id']}_chains.pdb")
        query_cif = f"/Users/rafalwiewiora/Downloads/ground_truth/{query_id}/system.cif"

        script_content += f"""
# Load target system {i+1}: {target_id}
cmd.load("{target_pdb}", "target_{i+1}")
cmd.hide("everything", "target_{i+1}")
cmd.show("cartoon", "target_{i+1} and polymer")
cmd.show("sticks", "target_{i+1} and not polymer")
cmd.color("red", "target_{i+1} and polymer")
cmd.color("orange", "target_{i+1} and not polymer")

"""

        # For targets after the first, align them to target_1
        if i > 0:
            script_content += f"""
# Align target_{i+1} to target_1 as reference
try:
    alignment_result = cmd.align("target_{i+1}", "target_1", object="target_alignment_{i+1}")
    cmd.delete("target_alignment_{i+1}")
    print("Target {i+1} aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_{i+1} to target_1")
"""

        script_content += f"""
# Load query system {i+1}: {query_id}
cmd.load("{query_cif}", "query_{i+1}")
cmd.hide("everything", "query_{i+1}")
cmd.show("cartoon", "query_{i+1} and polymer")
cmd.show("sticks", "query_{i+1} and not polymer")
cmd.color("blue", "query_{i+1} and polymer")
cmd.color("cyan", "query_{i+1} and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_{i+1}", "target_{i+1}", object="query_alignment_{i+1}")
    cmd.delete("query_alignment_{i+1}")
    print("Query {i+1} aligned to target_{i+1} (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_{i+1} to target_{i+1}")
"""

        # Add ligand overlays immediately after each pair
        query_info = parse_system_id(query_id)
        target_info = parse_system_id(target_id)

        # Find ligand SDF files
        query_sdf = f"ligands/queries/{query_id}.sdf"
        target_ligand_file = None

        # Find target ligand SDF
        target_ligand_dir = "ligands/targets"
        if os.path.exists(target_ligand_dir):
            for sdf_file in os.listdir(target_ligand_dir):
                if sdf_file.startswith(f"{target_info['pdb_id']}_") and sdf_file.endswith('.sdf'):
                    target_ligand_file = os.path.join(target_ligand_dir, sdf_file)
                    break

        # Extract ligands from the aligned full systems (excluding waters and ions)
        script_content += f"""
# Extract ligands from aligned full systems for pair {i+1} (excluding waters/ions)
cmd.create("target_ligand_{i+1}", "target_{i+1} and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_{i+1}")
cmd.show("sticks", "target_ligand_{i+1}")
cmd.color("orange", "target_ligand_{i+1}")
cmd.set("stick_radius", 0.3, "target_ligand_{i+1}")

cmd.create("query_ligand_{i+1}", "query_{i+1} and not polymer")
cmd.hide("everything", "query_ligand_{i+1}")
cmd.show("sticks", "query_ligand_{i+1}")
cmd.color("cyan", "query_ligand_{i+1}")
cmd.set("stick_radius", 0.3, "query_ligand_{i+1}")
"""

    script_content += f"""
# Final view setup
cmd.orient()
cmd.zoom("all", 0)
cmd.bg_color("white")

# Save session
cmd.save("{session_file}")
print("PyMOL session saved to {session_file}")
"""

    return script_content

def main():
    # Get first 10 query-target pairs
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
                if query_system and target_system and query_system not in seen_queries:
                    query_target_pairs.append((query_system, target_system, ligand_ccd))
                    seen_queries.add(query_system)
                    if len(query_target_pairs) >= 100:
                        break

    print(f"Processing {len(query_target_pairs)} query-target pairs:")
    for query, target, ligand_ccd in query_target_pairs:
        print(f"  {query} -> {target} (ligand: {ligand_ccd})")

    # Create output directory
    output_dir = "target_structures"
    os.makedirs(output_dir, exist_ok=True)

    # Process each target system
    for query_id, target_id, _ in query_target_pairs:
        try:
            target_info = parse_system_id(target_id)
            print(f"\nProcessing target: {target_id}")

            # Download PDB file
            pdb_file = download_pdb(target_info['pdb_id'], output_dir)

            # Extract specific chains based on system ID mapping
            # Map system ID chain names to PDB chain names
            pdb_chains_to_extract = []
            for chain_id in target_info['protein_chains']:
                # Extract the actual chain letter (last character)
                pdb_chain = chain_id.split('.')[-1] if '.' in chain_id else chain_id[-1]
                pdb_chains_to_extract.append(pdb_chain)

            # Also include ligand chain if it maps to a different PDB chain
            if target_info['ligand_chain']:
                ligand_pdb_chain = target_info['ligand_chain'].split('.')[-1] if '.' in target_info['ligand_chain'] else target_info['ligand_chain'][-1]
                if ligand_pdb_chain not in pdb_chains_to_extract:
                    pdb_chains_to_extract.append(ligand_pdb_chain)

            # Remove duplicates
            pdb_chains_to_extract = list(set(pdb_chains_to_extract))

            print(f"Extracting chains {pdb_chains_to_extract} from {target_info['pdb_id']} (based on system ID)")

            # First, try to extract the mapped chains
            output_file = os.path.join(output_dir, f"{target_info['pdb_id']}_chains.pdb")
            success = False

            if pdb_chains_to_extract:
                if extract_chains(pdb_file, pdb_chains_to_extract, output_file):
                    # Check if the extracted file has any ATOM/HETATM records
                    try:
                        result = subprocess.run(['bash', '-c', f"grep -c '^[AH]ETATM' {output_file}"],
                                              capture_output=True, text=True, check=True)
                        atom_count = int(result.stdout.strip())
                        if atom_count > 0:
                            print(f"Successfully processed {target_id}")
                            success = True
                        else:
                            print(f"Mapped chains {pdb_chains_to_extract} not found, trying fallback")
                    except:
                        print(f"Error checking atom count, trying fallback")

            # Fallback: extract all available chains if mapping failed or no chains specified
            if not success:
                available_chains = []
                try:
                    result = subprocess.run(['bash', '-c', f"grep '^[AH]ETATM' {pdb_file} | awk '{{print substr($0,22,1)}}' | sort | uniq"],
                                          capture_output=True, text=True, check=True)
                    available_chains = result.stdout.strip().split('\n')
                    available_chains = [c for c in available_chains if c.strip()]
                    print(f"Fallback: extracting all available chains {available_chains}")
                except:
                    print(f"Error determining available chains")

                if available_chains:
                    if extract_chains(pdb_file, available_chains, output_file):
                        print(f"Successfully processed {target_id} (fallback)")
                    else:
                        print(f"Failed to extract chains for {target_id}")
                else:
                    # Last resort: copy the entire PDB file
                    shutil.copy2(pdb_file, output_file)
                    print(f"Copied entire PDB file for {target_id} (last resort)")

        except Exception as e:
            print(f"Error processing {target_id}: {e}")
            continue

    # Create PyMOL script
    session_file = "alignment_session.pse"
    pymol_script = create_pymol_script(query_target_pairs, output_dir, session_file)

    script_file = "pymol_alignment.py"
    with open(script_file, 'w') as f:
        f.write(pymol_script)

    print(f"\nPyMOL script created: {script_file}")
    print(f"To run PyMOL alignment: pymol -c {script_file}")

    # Run PyMOL alignment
    print("\nRunning PyMOL alignment...")
    try:
        result = subprocess.run(['pymol', '-c', script_file], capture_output=True, text=True)
        if result.returncode == 0:
            print(f"PyMOL session saved to {session_file}")
        else:
            print(f"PyMOL error: {result.stderr}")
    except FileNotFoundError:
        print("PyMOL not found. Please run the script manually: pymol -c pymol_alignment.py")

if __name__ == "__main__":
    main()
