"""
Create a PyMOL session showing three versions of the target ligand:
1. Crystal target ligand (from PDB HETATM records) - ORANGE
2. RDKit SMILES-derived target ligand (what calculate_ligand_shape_overlaps used) - RED
3. Query/prediction crystal ligand (from ground truth) - CYAN

Plus the proteins for context.
"""
import pymol
from pymol import cmd

cmd.reinitialize()

# === Paths ===
query_system = "7qaa__1__1.B__1.D"
target_system = "1dkf__1__1.B__1.D"

rpw = "/Users/rafalwiewiora/repos/runs-n-poses_RPW"
gt = "/Users/rafalwiewiora/Downloads/ground_truth"

target_pdb = f"{rpw}/target_structures/1dkf_chains.pdb"
target_xtal_sdf = f"{rpw}/target_structures/1dkf_ligand.sdf"
target_smiles_sdf = f"{rpw}/ligands/targets/1dkf_BMS.sdf"
query_cif = f"{gt}/{query_system}/system.cif"
query_lig_sdf = f"{gt}/{query_system}/ligand_files/1.D.sdf"

# === Load target protein + crystal ligand ===
cmd.load(target_pdb, "target_protein")
cmd.hide("everything", "target_protein")
cmd.show("cartoon", "target_protein and polymer")
cmd.color("gray70", "target_protein and polymer")
cmd.set("cartoon_transparency", 0.5, "target_protein")

# === Load query protein ===
cmd.load(query_cif, "query_protein")
cmd.hide("everything", "query_protein")
cmd.show("cartoon", "query_protein and polymer")
cmd.color("lightblue", "query_protein and polymer")
cmd.set("cartoon_transparency", 0.5, "query_protein")

# === Align query protein to target protein ===
alignment = cmd.align("query_protein", "target_protein")
print(f"Protein alignment RMSD: {alignment[0]:.2f} A over {alignment[1]} atoms")

# === Load the three ligand versions ===

# 1. Crystal target ligand (actual experimental pose from PDB)
cmd.load(target_xtal_sdf, "target_xtal_ligand")
cmd.hide("everything", "target_xtal_ligand")
cmd.show("sticks", "target_xtal_ligand")
cmd.color("orange", "target_xtal_ligand")
cmd.set("stick_radius", 0.25, "target_xtal_ligand")

# 2. SMILES-derived target ligand (RDKit generated conformer)
cmd.load(target_smiles_sdf, "target_smiles_ligand")
cmd.hide("everything", "target_smiles_ligand")
cmd.show("sticks", "target_smiles_ligand")
cmd.color("red", "target_smiles_ligand")
cmd.set("stick_radius", 0.25, "target_smiles_ligand")

# 3. Query crystal ligand (the prediction input / ground truth)
cmd.load(query_lig_sdf, "query_ligand")
cmd.hide("everything", "query_ligand")
cmd.show("sticks", "query_ligand")
cmd.color("cyan", "query_ligand")
cmd.set("stick_radius", 0.25, "query_ligand")

# === Zoom to ligand area ===
cmd.zoom("target_xtal_ligand", 8)
cmd.bg_color("white")

# === Labels ===
cmd.set("label_size", 20)

# === Save session ===
session_file = f"{rpw}/debug_ligand_sources.pse"
cmd.save(session_file)
print(f"\nSession saved to: {session_file}")
print("\nColor key:")
print("  ORANGE sticks = crystal target ligand (from PDB)")
print("  RED sticks    = SMILES-derived target (RDKit conformer)")
print("  CYAN sticks   = query ligand (ground truth crystal)")
print("  Gray cartoon  = target protein")
print("  Blue cartoon  = query protein (aligned to target)")
