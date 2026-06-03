#!/usr/bin/env python3
"""
Create PyMOL session showing only ligands for query-target pairs
"""

import os
import csv
from pathlib import Path

def create_ligand_pymol_session(num_pairs=10):
    """
    Create PyMOL session with ligands only
    """
    # Get query-target pairs (same as process_structures.py)
    query_target_pairs = []
    seen_queries = set()

    with open('annotations.csv', 'r') as f:
        reader = csv.reader(f)
        header = next(reader)  # Skip header
        for row in reader:
            if len(row) > 19:  # Make sure we have enough columns
                query_system = row[17]  # query_system
                target_system = row[18]  # target_system
                if query_system and target_system and query_system not in seen_queries:
                    query_target_pairs.append((query_system, target_system))
                    seen_queries.add(query_system)
                    if len(query_target_pairs) >= num_pairs:
                        break

    print(f"Creating PyMOL session for {len(query_target_pairs)} ligand pairs")

    # Create PyMOL script
    script_content = f"""
import pymol
from pymol import cmd

# Initialize PyMOL
cmd.reinitialize()
cmd.bg_color("white")

# Load target ligands first (for alignment reference)
"""

    # Load all target ligands
    for i, (query_id, target_id) in enumerate(query_target_pairs):
        # Parse target system to find ligand code
        target_info = parse_system_id(target_id)

        # Find the ligand SDF file
        target_ligand_dir = "ligands/targets"
        target_sdf = None

        # Look for SDF files matching this target
        if os.path.exists(target_ligand_dir):
            for sdf_file in os.listdir(target_ligand_dir):
                if sdf_file.startswith(f"{target_info['pdb_id']}_") and sdf_file.endswith('.sdf'):
                    target_sdf = os.path.join(target_ligand_dir, sdf_file)
                    break

        if target_sdf:
            script_content += f"""
# Load target ligand {i+1}: {target_id}
cmd.load("{target_sdf}", "target_ligand_{i+1}")
cmd.hide("everything", "target_ligand_{i+1}")
cmd.show("sticks", "target_ligand_{i+1}")
cmd.color("red", "target_ligand_{i+1}")
cmd.set("stick_radius", 0.3, "target_ligand_{i+1}")

"""

    # Align targets to target_1
    script_content += """
# Align all target ligands to target_ligand_1 as reference
"""
    for i in range(1, len(query_target_pairs)):
        script_content += f"""
try:
    cmd.align("target_ligand_{i+1}", "target_ligand_1", object="target_align_{i+1}")
    print("Aligned target_ligand_{i+1} to target_ligand_1")
except:
    print("Failed to align target_ligand_{i+1}")
"""

    # Load query ligands and align to targets
    for i, (query_id, target_id) in enumerate(query_target_pairs):
        query_sdf = f"ligands/queries/{query_id}.sdf"

        if os.path.exists(query_sdf):
            script_content += f"""
# Load query ligand {i+1}: {query_id}
cmd.load("{query_sdf}", "query_ligand_{i+1}")
cmd.hide("everything", "query_ligand_{i+1}")
cmd.show("sticks", "query_ligand_{i+1}")
cmd.color("blue", "query_ligand_{i+1}")
cmd.set("stick_radius", 0.3, "query_ligand_{i+1}")

# Align query to its target
try:
    cmd.align("query_ligand_{i+1}", "target_ligand_{i+1}", object="query_align_{i+1}")
    print("Aligned query_ligand_{i+1} to target_ligand_{i+1}")
except:
    print("Failed to align query_ligand_{i+1}")
"""

    # Clean up alignment objects and set view
    script_content += """
# Clean up alignment objects
for obj in cmd.get_object_list():
    if obj.startswith(("target_align_", "query_align_")):
        cmd.delete(obj)

# Set up the view
cmd.orient("all")
cmd.zoom("all", 0)
cmd.set("stick_radius", 0.3)

# Add labels for clarity
"""
    for i in range(len(query_target_pairs)):
        script_content += f'''
cmd.label("target_ligand_{i+1} and name CA", "T{i+1}")
cmd.label("query_ligand_{i+1} and name CA", "Q{i+1}")
'''

    script_content += f'''
# Save session
cmd.save("ligand_comparison_session.pse")
print("PyMOL ligand session saved to ligand_comparison_session.pse")
'''

    # Write the script
    script_file = "ligand_pymol_session.py"
    with open(script_file, 'w') as f:
        f.write(script_content)

    print(f"PyMOL script created: {script_file}")

    # Run PyMOL
    os.system(f"pymol -c {script_file}")

    return "ligand_comparison_session.pse"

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

if __name__ == "__main__":
    session_file = create_ligand_pymol_session(num_pairs=10)
    print(f"Ligand-only PyMOL session created: {session_file}")
