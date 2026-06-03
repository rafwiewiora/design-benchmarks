"""
Build a PyMOL session with all 100 query-target pairs showing:
- Target protein (gray cartoon)
- Query protein (light blue cartoon, aligned to target)
- Target crystal ligand (orange sticks, from PDB HETATM)
- Query crystal ligand (cyan sticks, from ground truth, aligned with protein)

Ligands are extracted directly in PyMOL from the loaded structures
(no RDKit SMILES generation, no AddHs origin-atom issue).
"""
import os
import csv

RPW = "/Users/rafalwiewiora/repos/runs-n-poses_RPW"
GT = "/Users/rafalwiewiora/Downloads/ground_truth"

# Get the 100 pairs from annotations.csv (same as process_structures.py)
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

print(f"Building session for {len(pairs)} pairs")

# Common ions/solvents to exclude from ligand selection
EXCLUDE = "resn HOH+WAT+SO4+PO4+CL+NA+MG+CA+ZN+FE+K+GOL+EDO+DMS+ACE+NME+NH2"

lines = []
lines.append("import pymol")
lines.append("from pymol import cmd")
lines.append("cmd.reinitialize()")
lines.append('cmd.set("cartoon_transparency", 0.6)')
lines.append('cmd.set("stick_radius", 0.2)')
lines.append("")

for i, (qsys, tsys, lig_ccd) in enumerate(pairs):
    tpdb = tsys.split('__')[0].lower()
    target_pdb = f"{RPW}/target_structures/{tpdb}_chains.pdb"
    if not os.path.exists(target_pdb):
        target_pdb = f"{RPW}/target_structures/{tpdb}.pdb"
    query_cif = f"{GT}/{qsys}/system.cif"

    if not os.path.exists(target_pdb) or not os.path.exists(query_cif):
        print(f"  Skipping pair {i+1}: missing files for {qsys} -> {tsys}")
        continue

    idx = i + 1
    lines.append(f"# === Pair {idx}: {qsys} -> {tsys} ===")

    # Load target
    lines.append(f'cmd.load("{target_pdb}", "target_{idx}")')
    lines.append(f'cmd.hide("everything", "target_{idx}")')
    lines.append(f'cmd.show("cartoon", "target_{idx} and polymer")')
    lines.append(f'cmd.color("gray70", "target_{idx} and polymer")')

    # Load query
    lines.append(f'cmd.load("{query_cif}", "query_{idx}")')
    lines.append(f'cmd.hide("everything", "query_{idx}")')
    lines.append(f'cmd.show("cartoon", "query_{idx} and polymer")')
    lines.append(f'cmd.color("lightblue", "query_{idx} and polymer")')

    # Align query to target
    lines.append(f'try:')
    lines.append(f'    cmd.align("query_{idx}", "target_{idx}")')
    lines.append(f'except: pass')

    # Extract target ligand (crystal pose, exclude common solvents/ions)
    lines.append(f'cmd.create("target_lig_{idx}", "target_{idx} and hetatm and not ({EXCLUDE})")')
    lines.append(f'cmd.hide("everything", "target_lig_{idx}")')
    lines.append(f'cmd.show("sticks", "target_lig_{idx}")')
    lines.append(f'cmd.color("orange", "target_lig_{idx}")')

    # Extract query ligand (crystal pose, moved with protein alignment)
    lines.append(f'cmd.create("query_lig_{idx}", "query_{idx} and hetatm and not ({EXCLUDE})")')
    lines.append(f'cmd.hide("everything", "query_lig_{idx}")')
    lines.append(f'cmd.show("sticks", "query_lig_{idx}")')
    lines.append(f'cmd.color("cyan", "query_lig_{idx}")')

    # Hide the full protein objects to reduce clutter (keep ligands visible)
    lines.append(f'cmd.disable("target_{idx}")')
    lines.append(f'cmd.disable("query_{idx}")')
    lines.append("")

# Group objects for easy toggling
lines.append('# Group objects')
lines.append('cmd.group("target_proteins", "target_*", "add")')
lines.append('cmd.group("query_proteins", "query_*", "add")')
lines.append('cmd.group("target_ligands", "target_lig_*", "add")')
lines.append('cmd.group("query_ligands", "query_lig_*", "add")')

lines.append("")
lines.append('cmd.orient()')
lines.append('cmd.bg_color("white")')
lines.append("")
lines.append(f'cmd.save("{RPW}/xtal_ligand_session.pse")')
lines.append(f'print("Session saved to {RPW}/xtal_ligand_session.pse")')
lines.append('print("Orange = target crystal ligand, Cyan = query crystal ligand (protein-aligned)")')

script_path = f"{RPW}/build_xtal_session.pml"
with open(script_path, "w") as f:
    f.write("\n".join(lines))

print(f"PyMOL script written to {script_path}")
print(f"Run: pymol -c {script_path}")
