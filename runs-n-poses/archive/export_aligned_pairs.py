"""
Export aligned query-target pairs as PDB files for the web viewer.
For each pair, saves a single PDB with:
  - Target protein + ligand (in original crystal frame)
  - Query protein + ligand (aligned to target)
Different chain IDs to distinguish them.
"""
import os
import csv
import json

RPW = "/Users/rafalwiewiora/repos/runs-n-poses_RPW"
GT = "/Users/rafalwiewiora/Downloads/ground_truth"
OUT = f"{RPW}/web_viewer/structures"
EXCLUDE = "resn HOH+WAT+SO4+PO4+CL+NA+MG+CA+ZN+FE+K+GOL+EDO+DMS+ACE+NME+NH2"

# Get the 100 pairs
pairs = []
seen = set()
with open(f"{RPW}/annotations.csv") as f:
    reader = csv.DictReader(f)
    for row in reader:
        qsys = row['query_system']
        tsys = row['target_system']
        lig_ccd = row['ligand_ccd_code']
        if not qsys or not tsys or qsys in seen:
            continue
        seen.add(qsys)
        pairs.append((qsys, tsys, lig_ccd))
        if len(pairs) >= 100:
            break

# Build PyMOL export script
lines = []
lines.append("from pymol import cmd")
lines.append("cmd.reinitialize()")
lines.append("")

metadata = []

for i, (qsys, tsys, lig_ccd) in enumerate(pairs):
    tpdb = tsys.split('__')[0].lower()
    target_pdb = f"{RPW}/target_structures/{tpdb}_chains.pdb"
    if not os.path.exists(target_pdb):
        target_pdb = f"{RPW}/target_structures/{tpdb}.pdb"
    query_cif = f"{GT}/{qsys}/system.cif"

    if not os.path.exists(target_pdb) or not os.path.exists(query_cif):
        continue

    idx = i + 1
    lines.append(f"# Pair {idx}")
    lines.append(f'cmd.load("{target_pdb}", "t")')
    lines.append(f'cmd.load("{query_cif}", "q")')
    lines.append(f'try:')
    lines.append(f'    rmsd = cmd.align("q", "t")[0]')
    lines.append(f'except:')
    lines.append(f'    rmsd = -1')

    # Save target protein
    lines.append(f'cmd.save("{OUT}/pair_{idx}_target_prot.pdb", "t and polymer")')
    # Save target ligand
    lines.append(f'cmd.save("{OUT}/pair_{idx}_target_lig.pdb", "t and hetatm and not ({EXCLUDE})")')
    # Save aligned query protein
    lines.append(f'cmd.save("{OUT}/pair_{idx}_query_prot.pdb", "q and polymer")')
    # Save aligned query ligand
    lines.append(f'cmd.save("{OUT}/pair_{idx}_query_lig.pdb", "q and hetatm and not ({EXCLUDE})")')

    lines.append(f'print(f"Pair {idx}: RMSD={{rmsd:.2f}}")')
    lines.append(f'cmd.delete("all")')
    lines.append("")

    metadata.append({
        "idx": idx,
        "query": qsys,
        "target": tsys,
        "ligand": lig_ccd,
    })

# Save metadata
with open(f"{RPW}/web_viewer/pairs.json", "w") as f:
    json.dump(metadata, f, indent=2)

script_path = f"{RPW}/export_aligned_pairs.pml"
with open(script_path, "w") as f:
    f.write("\n".join(lines))

print(f"Script: {script_path}")
print(f"Metadata: {RPW}/web_viewer/pairs.json ({len(metadata)} pairs)")
print(f"Run: pymol -c {script_path}")
