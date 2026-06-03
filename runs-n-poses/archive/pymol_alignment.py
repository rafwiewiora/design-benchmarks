
import pymol
from pymol import cmd

# Initialize PyMOL
cmd.reinitialize()

# Load and align structures

# Load target system 1: 4er1__1__1.A__1.B
cmd.load("target_structures/4er1_chains.pdb", "target_1")
cmd.hide("everything", "target_1")
cmd.show("cartoon", "target_1 and polymer")
cmd.show("sticks", "target_1 and not polymer")
cmd.color("red", "target_1 and polymer")
cmd.color("orange", "target_1 and not polymer")


# Load query system 1: 8c70__1__1.A__1.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8c70__1__1.A__1.B/system.cif", "query_1")
cmd.hide("everything", "query_1")
cmd.show("cartoon", "query_1 and polymer")
cmd.show("sticks", "query_1 and not polymer")
cmd.color("blue", "query_1 and polymer")
cmd.color("cyan", "query_1 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_1", "target_1", object="query_alignment_1")
    cmd.delete("query_alignment_1")
    print("Query 1 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_1 to target_1")

# Extract ligands from aligned full systems for pair 1 (excluding waters/ions)
cmd.create("target_ligand_1", "target_1 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_1")
cmd.show("sticks", "target_ligand_1")
cmd.color("orange", "target_ligand_1")
cmd.set("stick_radius", 0.3, "target_ligand_1")

cmd.create("query_ligand_1", "query_1 and not polymer")
cmd.hide("everything", "query_ligand_1")
cmd.show("sticks", "query_ligand_1")
cmd.color("cyan", "query_ligand_1")
cmd.set("stick_radius", 0.3, "query_ligand_1")

# Load target system 2: 2zjm__1__1.A__1.B
cmd.load("target_structures/2zjm_chains.pdb", "target_2")
cmd.hide("everything", "target_2")
cmd.show("cartoon", "target_2 and polymer")
cmd.show("sticks", "target_2 and not polymer")
cmd.color("red", "target_2 and polymer")
cmd.color("orange", "target_2 and not polymer")


# Align target_2 to target_1 as reference
try:
    alignment_result = cmd.align("target_2", "target_1", object="target_alignment_2")
    cmd.delete("target_alignment_2")
    print("Target 2 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_2 to target_1")

# Load query system 2: 8c74__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8c74__1__1.A__1.C/system.cif", "query_2")
cmd.hide("everything", "query_2")
cmd.show("cartoon", "query_2 and polymer")
cmd.show("sticks", "query_2 and not polymer")
cmd.color("blue", "query_2 and polymer")
cmd.color("cyan", "query_2 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_2", "target_2", object="query_alignment_2")
    cmd.delete("query_alignment_2")
    print("Query 2 aligned to target_2 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_2 to target_2")

# Extract ligands from aligned full systems for pair 2 (excluding waters/ions)
cmd.create("target_ligand_2", "target_2 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_2")
cmd.show("sticks", "target_ligand_2")
cmd.color("orange", "target_ligand_2")
cmd.set("stick_radius", 0.3, "target_ligand_2")

cmd.create("query_ligand_2", "query_2 and not polymer")
cmd.hide("everything", "query_ligand_2")
cmd.show("sticks", "query_ligand_2")
cmd.color("cyan", "query_ligand_2")
cmd.set("stick_radius", 0.3, "query_ligand_2")

# Load target system 3: 5m0e__1__1.A__1.D_1.T_1.U_1.V
cmd.load("target_structures/5m0e_chains.pdb", "target_3")
cmd.hide("everything", "target_3")
cmd.show("cartoon", "target_3 and polymer")
cmd.show("sticks", "target_3 and not polymer")
cmd.color("red", "target_3 and polymer")
cmd.color("orange", "target_3 and not polymer")


# Align target_3 to target_1 as reference
try:
    alignment_result = cmd.align("target_3", "target_1", object="target_alignment_3")
    cmd.delete("target_alignment_3")
    print("Target 3 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_3 to target_1")

# Load query system 3: 8c7r__1__1.A__1.C_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8c7r__1__1.A__1.C_1.D/system.cif", "query_3")
cmd.hide("everything", "query_3")
cmd.show("cartoon", "query_3 and polymer")
cmd.show("sticks", "query_3 and not polymer")
cmd.color("blue", "query_3 and polymer")
cmd.color("cyan", "query_3 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_3", "target_3", object="query_alignment_3")
    cmd.delete("query_alignment_3")
    print("Query 3 aligned to target_3 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_3 to target_3")

# Extract ligands from aligned full systems for pair 3 (excluding waters/ions)
cmd.create("target_ligand_3", "target_3 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_3")
cmd.show("sticks", "target_ligand_3")
cmd.color("orange", "target_ligand_3")
cmd.set("stick_radius", 0.3, "target_ligand_3")

cmd.create("query_ligand_3", "query_3 and not polymer")
cmd.hide("everything", "query_ligand_3")
cmd.show("sticks", "query_ligand_3")
cmd.color("cyan", "query_ligand_3")
cmd.set("stick_radius", 0.3, "query_ligand_3")

# Load target system 4: 3t6i__1__1.A__1.B_1.C_1.D
cmd.load("target_structures/3t6i_chains.pdb", "target_4")
cmd.hide("everything", "target_4")
cmd.show("cartoon", "target_4 and polymer")
cmd.show("sticks", "target_4 and not polymer")
cmd.color("red", "target_4 and polymer")
cmd.color("orange", "target_4 and not polymer")


# Align target_4 to target_1 as reference
try:
    alignment_result = cmd.align("target_4", "target_1", object="target_alignment_4")
    cmd.delete("target_alignment_4")
    print("Target 4 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_4 to target_1")

# Load query system 4: 8c71__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8c71__1__1.A__1.C/system.cif", "query_4")
cmd.hide("everything", "query_4")
cmd.show("cartoon", "query_4 and polymer")
cmd.show("sticks", "query_4 and not polymer")
cmd.color("blue", "query_4 and polymer")
cmd.color("cyan", "query_4 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_4", "target_4", object="query_alignment_4")
    cmd.delete("query_alignment_4")
    print("Query 4 aligned to target_4 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_4 to target_4")

# Extract ligands from aligned full systems for pair 4 (excluding waters/ions)
cmd.create("target_ligand_4", "target_4 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_4")
cmd.show("sticks", "target_ligand_4")
cmd.color("orange", "target_ligand_4")
cmd.set("stick_radius", 0.3, "target_ligand_4")

cmd.create("query_ligand_4", "query_4 and not polymer")
cmd.hide("everything", "query_ligand_4")
cmd.show("sticks", "query_ligand_4")
cmd.color("cyan", "query_ligand_4")
cmd.set("stick_radius", 0.3, "query_ligand_4")

# Load target system 5: 5ue4__3__2.B__2.O
cmd.load("target_structures/5ue4_chains.pdb", "target_5")
cmd.hide("everything", "target_5")
cmd.show("cartoon", "target_5 and polymer")
cmd.show("sticks", "target_5 and not polymer")
cmd.color("red", "target_5 and polymer")
cmd.color("orange", "target_5 and not polymer")


# Align target_5 to target_1 as reference
try:
    alignment_result = cmd.align("target_5", "target_1", object="target_alignment_5")
    cmd.delete("target_alignment_5")
    print("Target 5 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_5 to target_1")

# Load query system 5: 8k5y__1__1.A__1.H
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8k5y__1__1.A__1.H/system.cif", "query_5")
cmd.hide("everything", "query_5")
cmd.show("cartoon", "query_5 and polymer")
cmd.show("sticks", "query_5 and not polymer")
cmd.color("blue", "query_5 and polymer")
cmd.color("cyan", "query_5 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_5", "target_5", object="query_alignment_5")
    cmd.delete("query_alignment_5")
    print("Query 5 aligned to target_5 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_5 to target_5")

# Extract ligands from aligned full systems for pair 5 (excluding waters/ions)
cmd.create("target_ligand_5", "target_5 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_5")
cmd.show("sticks", "target_ligand_5")
cmd.color("orange", "target_ligand_5")
cmd.set("stick_radius", 0.3, "target_ligand_5")

cmd.create("query_ligand_5", "query_5 and not polymer")
cmd.hide("everything", "query_ligand_5")
cmd.show("sticks", "query_ligand_5")
cmd.color("cyan", "query_ligand_5")
cmd.set("stick_radius", 0.3, "query_ligand_5")

# Load target system 6: 5qar__3__1.C__1.H
cmd.load("target_structures/5qar_chains.pdb", "target_6")
cmd.hide("everything", "target_6")
cmd.show("cartoon", "target_6 and polymer")
cmd.show("sticks", "target_6 and not polymer")
cmd.color("red", "target_6 and polymer")
cmd.color("orange", "target_6 and not polymer")


# Align target_6 to target_1 as reference
try:
    alignment_result = cmd.align("target_6", "target_1", object="target_alignment_6")
    cmd.delete("target_alignment_6")
    print("Target 6 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_6 to target_1")

# Load query system 6: 7k5v__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7k5v__1__1.A__1.C/system.cif", "query_6")
cmd.hide("everything", "query_6")
cmd.show("cartoon", "query_6 and polymer")
cmd.show("sticks", "query_6 and not polymer")
cmd.color("blue", "query_6 and polymer")
cmd.color("cyan", "query_6 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_6", "target_6", object="query_alignment_6")
    cmd.delete("query_alignment_6")
    print("Query 6 aligned to target_6 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_6 to target_6")

# Extract ligands from aligned full systems for pair 6 (excluding waters/ions)
cmd.create("target_ligand_6", "target_6 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_6")
cmd.show("sticks", "target_ligand_6")
cmd.color("orange", "target_ligand_6")
cmd.set("stick_radius", 0.3, "target_ligand_6")

cmd.create("query_ligand_6", "query_6 and not polymer")
cmd.hide("everything", "query_ligand_6")
cmd.show("sticks", "query_ligand_6")
cmd.color("cyan", "query_ligand_6")
cmd.set("stick_radius", 0.3, "query_ligand_6")

# Load target system 7: 1d0c__1__1.A_1.B__1.I_1.Q
cmd.load("target_structures/1d0c_chains.pdb", "target_7")
cmd.hide("everything", "target_7")
cmd.show("cartoon", "target_7 and polymer")
cmd.show("sticks", "target_7 and not polymer")
cmd.color("red", "target_7 and polymer")
cmd.color("orange", "target_7 and not polymer")


# Align target_7 to target_1 as reference
try:
    alignment_result = cmd.align("target_7", "target_1", object="target_alignment_7")
    cmd.delete("target_alignment_7")
    print("Target 7 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_7 to target_1")

# Load query system 7: 7s3y__1__1.A_1.B__1.C_1.D_1.E_1.F_1.G
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7s3y__1__1.A_1.B__1.C_1.D_1.E_1.F_1.G/system.cif", "query_7")
cmd.hide("everything", "query_7")
cmd.show("cartoon", "query_7 and polymer")
cmd.show("sticks", "query_7 and not polymer")
cmd.color("blue", "query_7 and polymer")
cmd.color("cyan", "query_7 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_7", "target_7", object="query_alignment_7")
    cmd.delete("query_alignment_7")
    print("Query 7 aligned to target_7 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_7 to target_7")

# Extract ligands from aligned full systems for pair 7 (excluding waters/ions)
cmd.create("target_ligand_7", "target_7 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_7")
cmd.show("sticks", "target_ligand_7")
cmd.color("orange", "target_ligand_7")
cmd.set("stick_radius", 0.3, "target_ligand_7")

cmd.create("query_ligand_7", "query_7 and not polymer")
cmd.hide("everything", "query_ligand_7")
cmd.show("sticks", "query_ligand_7")
cmd.color("cyan", "query_ligand_7")
cmd.set("stick_radius", 0.3, "query_ligand_7")

# Load target system 8: 1d0c__1__1.A_1.B__1.I_1.Q
cmd.load("target_structures/1d0c_chains.pdb", "target_8")
cmd.hide("everything", "target_8")
cmd.show("cartoon", "target_8 and polymer")
cmd.show("sticks", "target_8 and not polymer")
cmd.color("red", "target_8 and polymer")
cmd.color("orange", "target_8 and not polymer")


# Align target_8 to target_1 as reference
try:
    alignment_result = cmd.align("target_8", "target_1", object="target_alignment_8")
    cmd.delete("target_alignment_8")
    print("Target 8 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_8 to target_1")

# Load query system 8: 7s3z__1__1.A_1.B__1.H_1.I_1.J
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7s3z__1__1.A_1.B__1.H_1.I_1.J/system.cif", "query_8")
cmd.hide("everything", "query_8")
cmd.show("cartoon", "query_8 and polymer")
cmd.show("sticks", "query_8 and not polymer")
cmd.color("blue", "query_8 and polymer")
cmd.color("cyan", "query_8 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_8", "target_8", object="query_alignment_8")
    cmd.delete("query_alignment_8")
    print("Query 8 aligned to target_8 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_8 to target_8")

# Extract ligands from aligned full systems for pair 8 (excluding waters/ions)
cmd.create("target_ligand_8", "target_8 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_8")
cmd.show("sticks", "target_ligand_8")
cmd.color("orange", "target_ligand_8")
cmd.set("stick_radius", 0.3, "target_ligand_8")

cmd.create("query_ligand_8", "query_8 and not polymer")
cmd.hide("everything", "query_ligand_8")
cmd.show("sticks", "query_ligand_8")
cmd.color("cyan", "query_ligand_8")
cmd.set("stick_radius", 0.3, "query_ligand_8")

# Load target system 9: 1d0c__1__1.A_1.B__1.I_1.Q
cmd.load("target_structures/1d0c_chains.pdb", "target_9")
cmd.hide("everything", "target_9")
cmd.show("cartoon", "target_9 and polymer")
cmd.show("sticks", "target_9 and not polymer")
cmd.color("red", "target_9 and polymer")
cmd.color("orange", "target_9 and not polymer")


# Align target_9 to target_1 as reference
try:
    alignment_result = cmd.align("target_9", "target_1", object="target_alignment_9")
    cmd.delete("target_alignment_9")
    print("Target 9 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_9 to target_1")

# Load query system 9: 7s3x__1__1.A_1.B__1.C_1.D_1.E_1.F
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7s3x__1__1.A_1.B__1.C_1.D_1.E_1.F/system.cif", "query_9")
cmd.hide("everything", "query_9")
cmd.show("cartoon", "query_9 and polymer")
cmd.show("sticks", "query_9 and not polymer")
cmd.color("blue", "query_9 and polymer")
cmd.color("cyan", "query_9 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_9", "target_9", object="query_alignment_9")
    cmd.delete("query_alignment_9")
    print("Query 9 aligned to target_9 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_9 to target_9")

# Extract ligands from aligned full systems for pair 9 (excluding waters/ions)
cmd.create("target_ligand_9", "target_9 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_9")
cmd.show("sticks", "target_ligand_9")
cmd.color("orange", "target_ligand_9")
cmd.set("stick_radius", 0.3, "target_ligand_9")

cmd.create("query_ligand_9", "query_9 and not polymer")
cmd.hide("everything", "query_ligand_9")
cmd.show("sticks", "query_ligand_9")
cmd.color("cyan", "query_ligand_9")
cmd.set("stick_radius", 0.3, "query_ligand_9")

# Load target system 10: 1dkf__1__1.B__1.D
cmd.load("target_structures/1dkf_chains.pdb", "target_10")
cmd.hide("everything", "target_10")
cmd.show("cartoon", "target_10 and polymer")
cmd.show("sticks", "target_10 and not polymer")
cmd.color("red", "target_10 and polymer")
cmd.color("orange", "target_10 and not polymer")


# Align target_10 to target_1 as reference
try:
    alignment_result = cmd.align("target_10", "target_1", object="target_alignment_10")
    cmd.delete("target_alignment_10")
    print("Target 10 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_10 to target_1")

# Load query system 10: 7qaa__1__1.B__1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7qaa__1__1.B__1.D/system.cif", "query_10")
cmd.hide("everything", "query_10")
cmd.show("cartoon", "query_10 and polymer")
cmd.show("sticks", "query_10 and not polymer")
cmd.color("blue", "query_10 and polymer")
cmd.color("cyan", "query_10 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_10", "target_10", object="query_alignment_10")
    cmd.delete("query_alignment_10")
    print("Query 10 aligned to target_10 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_10 to target_10")

# Extract ligands from aligned full systems for pair 10 (excluding waters/ions)
cmd.create("target_ligand_10", "target_10 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_10")
cmd.show("sticks", "target_ligand_10")
cmd.color("orange", "target_ligand_10")
cmd.set("stick_radius", 0.3, "target_ligand_10")

cmd.create("query_ligand_10", "query_10 and not polymer")
cmd.hide("everything", "query_ligand_10")
cmd.show("sticks", "query_ligand_10")
cmd.color("cyan", "query_ligand_10")
cmd.set("stick_radius", 0.3, "query_ligand_10")

# Load target system 11: 1akd__1__1.A__1.C_1.D
cmd.load("target_structures/1akd_chains.pdb", "target_11")
cmd.hide("everything", "target_11")
cmd.show("cartoon", "target_11 and polymer")
cmd.show("sticks", "target_11 and not polymer")
cmd.color("red", "target_11 and polymer")
cmd.color("orange", "target_11 and not polymer")


# Align target_11 to target_1 as reference
try:
    alignment_result = cmd.align("target_11", "target_1", object="target_alignment_11")
    cmd.delete("target_alignment_11")
    print("Target 11 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_11 to target_1")

# Load query system 11: 7qan__1__1.A__1.C_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7qan__1__1.A__1.C_1.D/system.cif", "query_11")
cmd.hide("everything", "query_11")
cmd.show("cartoon", "query_11 and polymer")
cmd.show("sticks", "query_11 and not polymer")
cmd.color("blue", "query_11 and polymer")
cmd.color("cyan", "query_11 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_11", "target_11", object="query_alignment_11")
    cmd.delete("query_alignment_11")
    print("Query 11 aligned to target_11 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_11 to target_11")

# Extract ligands from aligned full systems for pair 11 (excluding waters/ions)
cmd.create("target_ligand_11", "target_11 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_11")
cmd.show("sticks", "target_ligand_11")
cmd.color("orange", "target_ligand_11")
cmd.set("stick_radius", 0.3, "target_ligand_11")

cmd.create("query_ligand_11", "query_11 and not polymer")
cmd.hide("everything", "query_ligand_11")
cmd.show("sticks", "query_ligand_11")
cmd.color("cyan", "query_ligand_11")
cmd.set("stick_radius", 0.3, "query_ligand_11")

# Load target system 12: 6yiz__1__1.A_1.B__1.D
cmd.load("target_structures/6yiz_chains.pdb", "target_12")
cmd.hide("everything", "target_12")
cmd.show("cartoon", "target_12 and polymer")
cmd.show("sticks", "target_12 and not polymer")
cmd.color("red", "target_12 and polymer")
cmd.color("orange", "target_12 and not polymer")


# Align target_12 to target_1 as reference
try:
    alignment_result = cmd.align("target_12", "target_1", object="target_alignment_12")
    cmd.delete("target_alignment_12")
    print("Target 12 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_12 to target_1")

# Load query system 12: 7qa3__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7qa3__1__1.A__1.C/system.cif", "query_12")
cmd.hide("everything", "query_12")
cmd.show("cartoon", "query_12 and polymer")
cmd.show("sticks", "query_12 and not polymer")
cmd.color("blue", "query_12 and polymer")
cmd.color("cyan", "query_12 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_12", "target_12", object="query_alignment_12")
    cmd.delete("query_alignment_12")
    print("Query 12 aligned to target_12 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_12 to target_12")

# Extract ligands from aligned full systems for pair 12 (excluding waters/ions)
cmd.create("target_ligand_12", "target_12 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_12")
cmd.show("sticks", "target_ligand_12")
cmd.color("orange", "target_ligand_12")
cmd.set("stick_radius", 0.3, "target_ligand_12")

cmd.create("query_ligand_12", "query_12 and not polymer")
cmd.hide("everything", "query_ligand_12")
cmd.show("sticks", "query_ligand_12")
cmd.color("cyan", "query_ligand_12")
cmd.set("stick_radius", 0.3, "query_ligand_12")

# Load target system 13: 5vz6__1__1.A__1.C
cmd.load("target_structures/5vz6_chains.pdb", "target_13")
cmd.hide("everything", "target_13")
cmd.show("cartoon", "target_13 and polymer")
cmd.show("sticks", "target_13 and not polymer")
cmd.color("red", "target_13 and polymer")
cmd.color("orange", "target_13 and not polymer")


# Align target_13 to target_1 as reference
try:
    alignment_result = cmd.align("target_13", "target_1", object="target_alignment_13")
    cmd.delete("target_alignment_13")
    print("Target 13 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_13 to target_1")

# Load query system 13: 7lpw__1__1.A_1.B__1.G
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7lpw__1__1.A_1.B__1.G/system.cif", "query_13")
cmd.hide("everything", "query_13")
cmd.show("cartoon", "query_13 and polymer")
cmd.show("sticks", "query_13 and not polymer")
cmd.color("blue", "query_13 and polymer")
cmd.color("cyan", "query_13 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_13", "target_13", object="query_alignment_13")
    cmd.delete("query_alignment_13")
    print("Query 13 aligned to target_13 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_13 to target_13")

# Extract ligands from aligned full systems for pair 13 (excluding waters/ions)
cmd.create("target_ligand_13", "target_13 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_13")
cmd.show("sticks", "target_ligand_13")
cmd.color("orange", "target_ligand_13")
cmd.set("stick_radius", 0.3, "target_ligand_13")

cmd.create("query_ligand_13", "query_13 and not polymer")
cmd.hide("everything", "query_ligand_13")
cmd.show("sticks", "query_ligand_13")
cmd.color("cyan", "query_ligand_13")
cmd.set("stick_radius", 0.3, "query_ligand_13")

# Load target system 14: 7k6r__1__1.A__1.B
cmd.load("target_structures/7k6r_chains.pdb", "target_14")
cmd.hide("everything", "target_14")
cmd.show("cartoon", "target_14 and polymer")
cmd.show("sticks", "target_14 and not polymer")
cmd.color("red", "target_14 and polymer")
cmd.color("orange", "target_14 and not polymer")


# Align target_14 to target_1 as reference
try:
    alignment_result = cmd.align("target_14", "target_1", object="target_alignment_14")
    cmd.delete("target_alignment_14")
    print("Target 14 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_14 to target_1")

# Load query system 14: 7lp0__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7lp0__1__1.A__1.C/system.cif", "query_14")
cmd.hide("everything", "query_14")
cmd.show("cartoon", "query_14 and polymer")
cmd.show("sticks", "query_14 and not polymer")
cmd.color("blue", "query_14 and polymer")
cmd.color("cyan", "query_14 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_14", "target_14", object="query_alignment_14")
    cmd.delete("query_alignment_14")
    print("Query 14 aligned to target_14 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_14 to target_14")

# Extract ligands from aligned full systems for pair 14 (excluding waters/ions)
cmd.create("target_ligand_14", "target_14 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_14")
cmd.show("sticks", "target_ligand_14")
cmd.color("orange", "target_ligand_14")
cmd.set("stick_radius", 0.3, "target_ligand_14")

cmd.create("query_ligand_14", "query_14 and not polymer")
cmd.hide("everything", "query_ligand_14")
cmd.show("sticks", "query_ligand_14")
cmd.color("cyan", "query_ligand_14")
cmd.set("stick_radius", 0.3, "query_ligand_14")

# Load target system 15: 7k6r__1__1.A__1.B
cmd.load("target_structures/7k6r_chains.pdb", "target_15")
cmd.hide("everything", "target_15")
cmd.show("cartoon", "target_15 and polymer")
cmd.show("sticks", "target_15 and not polymer")
cmd.color("red", "target_15 and polymer")
cmd.color("orange", "target_15 and not polymer")


# Align target_15 to target_1 as reference
try:
    alignment_result = cmd.align("target_15", "target_1", object="target_alignment_15")
    cmd.delete("target_alignment_15")
    print("Target 15 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_15 to target_1")

# Load query system 15: 7lpk__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7lpk__1__1.A__1.C/system.cif", "query_15")
cmd.hide("everything", "query_15")
cmd.show("cartoon", "query_15 and polymer")
cmd.show("sticks", "query_15 and not polymer")
cmd.color("blue", "query_15 and polymer")
cmd.color("cyan", "query_15 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_15", "target_15", object="query_alignment_15")
    cmd.delete("query_alignment_15")
    print("Query 15 aligned to target_15 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_15 to target_15")

# Extract ligands from aligned full systems for pair 15 (excluding waters/ions)
cmd.create("target_ligand_15", "target_15 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_15")
cmd.show("sticks", "target_ligand_15")
cmd.color("orange", "target_ligand_15")
cmd.set("stick_radius", 0.3, "target_ligand_15")

cmd.create("query_ligand_15", "query_15 and not polymer")
cmd.hide("everything", "query_ligand_15")
cmd.show("sticks", "query_ligand_15")
cmd.color("cyan", "query_ligand_15")
cmd.set("stick_radius", 0.3, "query_ligand_15")

# Load target system 16: 1akd__1__1.A__1.C_1.D
cmd.load("target_structures/1akd_chains.pdb", "target_16")
cmd.hide("everything", "target_16")
cmd.show("cartoon", "target_16 and polymer")
cmd.show("sticks", "target_16 and not polymer")
cmd.color("red", "target_16 and polymer")
cmd.color("orange", "target_16 and not polymer")


# Align target_16 to target_1 as reference
try:
    alignment_result = cmd.align("target_16", "target_1", object="target_alignment_16")
    cmd.delete("target_alignment_16")
    print("Target 16 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_16 to target_1")

# Load query system 16: 7tnd__1__1.A__1.B_1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7tnd__1__1.A__1.B_1.C/system.cif", "query_16")
cmd.hide("everything", "query_16")
cmd.show("cartoon", "query_16 and polymer")
cmd.show("sticks", "query_16 and not polymer")
cmd.color("blue", "query_16 and polymer")
cmd.color("cyan", "query_16 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_16", "target_16", object="query_alignment_16")
    cmd.delete("query_alignment_16")
    print("Query 16 aligned to target_16 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_16 to target_16")

# Extract ligands from aligned full systems for pair 16 (excluding waters/ions)
cmd.create("target_ligand_16", "target_16 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_16")
cmd.show("sticks", "target_ligand_16")
cmd.color("orange", "target_ligand_16")
cmd.set("stick_radius", 0.3, "target_ligand_16")

cmd.create("query_ligand_16", "query_16 and not polymer")
cmd.hide("everything", "query_ligand_16")
cmd.show("sticks", "query_ligand_16")
cmd.color("cyan", "query_ligand_16")
cmd.set("stick_radius", 0.3, "query_ligand_16")

# Load target system 17: 1gq2__3__1.I__1.OB_1.PB_1.QB
cmd.load("target_structures/1gq2_chains.pdb", "target_17")
cmd.hide("everything", "target_17")
cmd.show("cartoon", "target_17 and polymer")
cmd.show("sticks", "target_17 and not polymer")
cmd.color("red", "target_17 and polymer")
cmd.color("orange", "target_17 and not polymer")


# Align target_17 to target_1 as reference
try:
    alignment_result = cmd.align("target_17", "target_1", object="target_alignment_17")
    cmd.delete("target_alignment_17")
    print("Target 17 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_17 to target_1")

# Load query system 17: 7x11__1__1.D__1.P
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7x11__1__1.D__1.P/system.cif", "query_17")
cmd.hide("everything", "query_17")
cmd.show("cartoon", "query_17 and polymer")
cmd.show("sticks", "query_17 and not polymer")
cmd.color("blue", "query_17 and polymer")
cmd.color("cyan", "query_17 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_17", "target_17", object="query_alignment_17")
    cmd.delete("query_alignment_17")
    print("Query 17 aligned to target_17 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_17 to target_17")

# Extract ligands from aligned full systems for pair 17 (excluding waters/ions)
cmd.create("target_ligand_17", "target_17 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_17")
cmd.show("sticks", "target_ligand_17")
cmd.color("orange", "target_ligand_17")
cmd.set("stick_radius", 0.3, "target_ligand_17")

cmd.create("query_ligand_17", "query_17 and not polymer")
cmd.hide("everything", "query_ligand_17")
cmd.show("sticks", "query_ligand_17")
cmd.color("cyan", "query_ligand_17")
cmd.set("stick_radius", 0.3, "query_ligand_17")

# Load target system 18: 6uyh__1__1.A__1.C_1.D_1.E
cmd.load("target_structures/6uyh_chains.pdb", "target_18")
cmd.hide("everything", "target_18")
cmd.show("cartoon", "target_18 and polymer")
cmd.show("sticks", "target_18 and not polymer")
cmd.color("red", "target_18 and polymer")
cmd.color("orange", "target_18 and not polymer")


# Align target_18 to target_1 as reference
try:
    alignment_result = cmd.align("target_18", "target_1", object="target_alignment_18")
    cmd.delete("target_alignment_18")
    print("Target 18 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_18 to target_1")

# Load query system 18: 7x1o__1__1.A__1.C_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7x1o__1__1.A__1.C_1.D/system.cif", "query_18")
cmd.hide("everything", "query_18")
cmd.show("cartoon", "query_18 and polymer")
cmd.show("sticks", "query_18 and not polymer")
cmd.color("blue", "query_18 and polymer")
cmd.color("cyan", "query_18 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_18", "target_18", object="query_alignment_18")
    cmd.delete("query_alignment_18")
    print("Query 18 aligned to target_18 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_18 to target_18")

# Extract ligands from aligned full systems for pair 18 (excluding waters/ions)
cmd.create("target_ligand_18", "target_18 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_18")
cmd.show("sticks", "target_ligand_18")
cmd.color("orange", "target_ligand_18")
cmd.set("stick_radius", 0.3, "target_ligand_18")

cmd.create("query_ligand_18", "query_18 and not polymer")
cmd.hide("everything", "query_ligand_18")
cmd.show("sticks", "query_ligand_18")
cmd.color("cyan", "query_ligand_18")
cmd.set("stick_radius", 0.3, "query_ligand_18")

# Load target system 19: 4r73__2__1.B__1.I_1.J
cmd.load("target_structures/4r73_chains.pdb", "target_19")
cmd.hide("everything", "target_19")
cmd.show("cartoon", "target_19 and polymer")
cmd.show("sticks", "target_19 and not polymer")
cmd.color("red", "target_19 and polymer")
cmd.color("orange", "target_19 and not polymer")


# Align target_19 to target_1 as reference
try:
    alignment_result = cmd.align("target_19", "target_1", object="target_alignment_19")
    cmd.delete("target_alignment_19")
    print("Target 19 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_19 to target_1")

# Load query system 19: 8x1a__1__1.A__1.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8x1a__1__1.A__1.B/system.cif", "query_19")
cmd.hide("everything", "query_19")
cmd.show("cartoon", "query_19 and polymer")
cmd.show("sticks", "query_19 and not polymer")
cmd.color("blue", "query_19 and polymer")
cmd.color("cyan", "query_19 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_19", "target_19", object="query_alignment_19")
    cmd.delete("query_alignment_19")
    print("Query 19 aligned to target_19 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_19 to target_19")

# Extract ligands from aligned full systems for pair 19 (excluding waters/ions)
cmd.create("target_ligand_19", "target_19 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_19")
cmd.show("sticks", "target_ligand_19")
cmd.color("orange", "target_ligand_19")
cmd.set("stick_radius", 0.3, "target_ligand_19")

cmd.create("query_ligand_19", "query_19 and not polymer")
cmd.hide("everything", "query_ligand_19")
cmd.show("sticks", "query_ligand_19")
cmd.color("cyan", "query_ligand_19")
cmd.set("stick_radius", 0.3, "query_ligand_19")

# Load target system 20: 7d1v__1__1.A__1.B_1.C
cmd.load("target_structures/7d1v_chains.pdb", "target_20")
cmd.hide("everything", "target_20")
cmd.show("cartoon", "target_20 and polymer")
cmd.show("sticks", "target_20 and not polymer")
cmd.color("red", "target_20 and polymer")
cmd.color("orange", "target_20 and not polymer")


# Align target_20 to target_1 as reference
try:
    alignment_result = cmd.align("target_20", "target_1", object="target_alignment_20")
    cmd.delete("target_alignment_20")
    print("Target 20 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_20 to target_1")

# Load query system 20: 7dmc__1__1.A__1.B_1.E_1.F
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7dmc__1__1.A__1.B_1.E_1.F/system.cif", "query_20")
cmd.hide("everything", "query_20")
cmd.show("cartoon", "query_20 and polymer")
cmd.show("sticks", "query_20 and not polymer")
cmd.color("blue", "query_20 and polymer")
cmd.color("cyan", "query_20 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_20", "target_20", object="query_alignment_20")
    cmd.delete("query_alignment_20")
    print("Query 20 aligned to target_20 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_20 to target_20")

# Extract ligands from aligned full systems for pair 20 (excluding waters/ions)
cmd.create("target_ligand_20", "target_20 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_20")
cmd.show("sticks", "target_ligand_20")
cmd.color("orange", "target_ligand_20")
cmd.set("stick_radius", 0.3, "target_ligand_20")

cmd.create("query_ligand_20", "query_20 and not polymer")
cmd.hide("everything", "query_ligand_20")
cmd.show("sticks", "query_ligand_20")
cmd.color("cyan", "query_ligand_20")
cmd.set("stick_radius", 0.3, "query_ligand_20")

# Load target system 21: 6zrh__2__1.B__1.G
cmd.load("target_structures/6zrh_chains.pdb", "target_21")
cmd.hide("everything", "target_21")
cmd.show("cartoon", "target_21 and polymer")
cmd.show("sticks", "target_21 and not polymer")
cmd.color("red", "target_21 and polymer")
cmd.color("orange", "target_21 and not polymer")


# Align target_21 to target_1 as reference
try:
    alignment_result = cmd.align("target_21", "target_1", object="target_alignment_21")
    cmd.delete("target_alignment_21")
    print("Target 21 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_21 to target_1")

# Load query system 21: 7dml__1__1.A__1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7dml__1__1.A__1.E/system.cif", "query_21")
cmd.hide("everything", "query_21")
cmd.show("cartoon", "query_21 and polymer")
cmd.show("sticks", "query_21 and not polymer")
cmd.color("blue", "query_21 and polymer")
cmd.color("cyan", "query_21 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_21", "target_21", object="query_alignment_21")
    cmd.delete("query_alignment_21")
    print("Query 21 aligned to target_21 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_21 to target_21")

# Extract ligands from aligned full systems for pair 21 (excluding waters/ions)
cmd.create("target_ligand_21", "target_21 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_21")
cmd.show("sticks", "target_ligand_21")
cmd.color("orange", "target_ligand_21")
cmd.set("stick_radius", 0.3, "target_ligand_21")

cmd.create("query_ligand_21", "query_21 and not polymer")
cmd.hide("everything", "query_ligand_21")
cmd.show("sticks", "query_ligand_21")
cmd.color("cyan", "query_ligand_21")
cmd.set("stick_radius", 0.3, "query_ligand_21")

# Load target system 22: 5kew__3__1.F__1.R
cmd.load("target_structures/5kew_chains.pdb", "target_22")
cmd.hide("everything", "target_22")
cmd.show("cartoon", "target_22 and polymer")
cmd.show("sticks", "target_22 and not polymer")
cmd.color("red", "target_22 and polymer")
cmd.color("orange", "target_22 and not polymer")


# Align target_22 to target_1 as reference
try:
    alignment_result = cmd.align("target_22", "target_1", object="target_alignment_22")
    cmd.delete("target_alignment_22")
    print("Target 22 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_22 to target_1")

# Load query system 22: 8dml__1__1.B__1.J
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8dml__1__1.B__1.J/system.cif", "query_22")
cmd.hide("everything", "query_22")
cmd.show("cartoon", "query_22 and polymer")
cmd.show("sticks", "query_22 and not polymer")
cmd.color("blue", "query_22 and polymer")
cmd.color("cyan", "query_22 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_22", "target_22", object="query_alignment_22")
    cmd.delete("query_alignment_22")
    print("Query 22 aligned to target_22 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_22 to target_22")

# Extract ligands from aligned full systems for pair 22 (excluding waters/ions)
cmd.create("target_ligand_22", "target_22 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_22")
cmd.show("sticks", "target_ligand_22")
cmd.color("orange", "target_ligand_22")
cmd.set("stick_radius", 0.3, "target_ligand_22")

cmd.create("query_ligand_22", "query_22 and not polymer")
cmd.hide("everything", "query_ligand_22")
cmd.show("sticks", "query_ligand_22")
cmd.color("cyan", "query_ligand_22")
cmd.set("stick_radius", 0.3, "query_ligand_22")

# Load target system 23: 7dca__1__1.A_1.B__1.C_1.D
cmd.load("target_structures/7dca_chains.pdb", "target_23")
cmd.hide("everything", "target_23")
cmd.show("cartoon", "target_23 and polymer")
cmd.show("sticks", "target_23 and not polymer")
cmd.color("red", "target_23 and polymer")
cmd.color("orange", "target_23 and not polymer")


# Align target_23 to target_1 as reference
try:
    alignment_result = cmd.align("target_23", "target_1", object="target_alignment_23")
    cmd.delete("target_alignment_23")
    print("Target 23 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_23 to target_1")

# Load query system 23: 7dm6__1__1.A_1.B__1.C_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7dm6__1__1.A_1.B__1.C_1.D/system.cif", "query_23")
cmd.hide("everything", "query_23")
cmd.show("cartoon", "query_23 and polymer")
cmd.show("sticks", "query_23 and not polymer")
cmd.color("blue", "query_23 and polymer")
cmd.color("cyan", "query_23 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_23", "target_23", object="query_alignment_23")
    cmd.delete("query_alignment_23")
    print("Query 23 aligned to target_23 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_23 to target_23")

# Extract ligands from aligned full systems for pair 23 (excluding waters/ions)
cmd.create("target_ligand_23", "target_23 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_23")
cmd.show("sticks", "target_ligand_23")
cmd.color("orange", "target_ligand_23")
cmd.set("stick_radius", 0.3, "target_ligand_23")

cmd.create("query_ligand_23", "query_23 and not polymer")
cmd.hide("everything", "query_ligand_23")
cmd.show("sticks", "query_ligand_23")
cmd.color("cyan", "query_ligand_23")
cmd.set("stick_radius", 0.3, "query_ligand_23")

# Load target system 24: 7jx9__1__1.A_2.A__1.D
cmd.load("target_structures/7jx9_chains.pdb", "target_24")
cmd.hide("everything", "target_24")
cmd.show("cartoon", "target_24 and polymer")
cmd.show("sticks", "target_24 and not polymer")
cmd.color("red", "target_24 and polymer")
cmd.color("orange", "target_24 and not polymer")


# Align target_24 to target_1 as reference
try:
    alignment_result = cmd.align("target_24", "target_1", object="target_alignment_24")
    cmd.delete("target_alignment_24")
    print("Target 24 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_24 to target_1")

# Load query system 24: 7lk0__1__1.A_2.A__1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7lk0__1__1.A_2.A__1.D/system.cif", "query_24")
cmd.hide("everything", "query_24")
cmd.show("cartoon", "query_24 and polymer")
cmd.show("sticks", "query_24 and not polymer")
cmd.color("blue", "query_24 and polymer")
cmd.color("cyan", "query_24 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_24", "target_24", object="query_alignment_24")
    cmd.delete("query_alignment_24")
    print("Query 24 aligned to target_24 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_24 to target_24")

# Extract ligands from aligned full systems for pair 24 (excluding waters/ions)
cmd.create("target_ligand_24", "target_24 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_24")
cmd.show("sticks", "target_ligand_24")
cmd.color("orange", "target_ligand_24")
cmd.set("stick_radius", 0.3, "target_ligand_24")

cmd.create("query_ligand_24", "query_24 and not polymer")
cmd.hide("everything", "query_ligand_24")
cmd.show("sticks", "query_ligand_24")
cmd.color("cyan", "query_ligand_24")
cmd.set("stick_radius", 0.3, "query_ligand_24")

# Load target system 25: 3vfe__1__1.A__1.B
cmd.load("target_structures/3vfe_chains.pdb", "target_25")
cmd.hide("everything", "target_25")
cmd.show("cartoon", "target_25 and polymer")
cmd.show("sticks", "target_25 and not polymer")
cmd.color("red", "target_25 and polymer")
cmd.color("orange", "target_25 and not polymer")


# Align target_25 to target_1 as reference
try:
    alignment_result = cmd.align("target_25", "target_1", object="target_alignment_25")
    cmd.delete("target_alignment_25")
    print("Target 25 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_25 to target_1")

# Load query system 25: 7qi0__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7qi0__1__1.A__1.C/system.cif", "query_25")
cmd.hide("everything", "query_25")
cmd.show("cartoon", "query_25 and polymer")
cmd.show("sticks", "query_25 and not polymer")
cmd.color("blue", "query_25 and polymer")
cmd.color("cyan", "query_25 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_25", "target_25", object="query_alignment_25")
    cmd.delete("query_alignment_25")
    print("Query 25 aligned to target_25 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_25 to target_25")

# Extract ligands from aligned full systems for pair 25 (excluding waters/ions)
cmd.create("target_ligand_25", "target_25 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_25")
cmd.show("sticks", "target_ligand_25")
cmd.color("orange", "target_ligand_25")
cmd.set("stick_radius", 0.3, "target_ligand_25")

cmd.create("query_ligand_25", "query_25 and not polymer")
cmd.hide("everything", "query_ligand_25")
cmd.show("sticks", "query_ligand_25")
cmd.color("cyan", "query_ligand_25")
cmd.set("stick_radius", 0.3, "query_ligand_25")

# Load target system 26: 3uh0__1__1.A__1.B_1.C
cmd.load("target_structures/3uh0_chains.pdb", "target_26")
cmd.hide("everything", "target_26")
cmd.show("cartoon", "target_26 and polymer")
cmd.show("sticks", "target_26 and not polymer")
cmd.color("red", "target_26 and polymer")
cmd.color("orange", "target_26 and not polymer")


# Align target_26 to target_1 as reference
try:
    alignment_result = cmd.align("target_26", "target_1", object="target_alignment_26")
    cmd.delete("target_alignment_26")
    print("Target 26 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_26 to target_1")

# Load query system 26: 8qic__1__1.B__1.F_1.J
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8qic__1__1.B__1.F_1.J/system.cif", "query_26")
cmd.hide("everything", "query_26")
cmd.show("cartoon", "query_26 and polymer")
cmd.show("sticks", "query_26 and not polymer")
cmd.color("blue", "query_26 and polymer")
cmd.color("cyan", "query_26 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_26", "target_26", object="query_alignment_26")
    cmd.delete("query_alignment_26")
    print("Query 26 aligned to target_26 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_26 to target_26")

# Extract ligands from aligned full systems for pair 26 (excluding waters/ions)
cmd.create("target_ligand_26", "target_26 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_26")
cmd.show("sticks", "target_ligand_26")
cmd.color("orange", "target_ligand_26")
cmd.set("stick_radius", 0.3, "target_ligand_26")

cmd.create("query_ligand_26", "query_26 and not polymer")
cmd.hide("everything", "query_ligand_26")
cmd.show("sticks", "query_ligand_26")
cmd.color("cyan", "query_ligand_26")
cmd.set("stick_radius", 0.3, "query_ligand_26")

# Load target system 27: 3zfc__1__1.A__1.B_1.C
cmd.load("target_structures/3zfc_chains.pdb", "target_27")
cmd.hide("everything", "target_27")
cmd.show("cartoon", "target_27 and polymer")
cmd.show("sticks", "target_27 and not polymer")
cmd.color("red", "target_27 and polymer")
cmd.color("orange", "target_27 and not polymer")


# Align target_27 to target_1 as reference
try:
    alignment_result = cmd.align("target_27", "target_1", object="target_alignment_27")
    cmd.delete("target_alignment_27")
    print("Target 27 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_27 to target_1")

# Load query system 27: 7lxr__1__1.A__1.E_1.F
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7lxr__1__1.A__1.E_1.F/system.cif", "query_27")
cmd.hide("everything", "query_27")
cmd.show("cartoon", "query_27 and polymer")
cmd.show("sticks", "query_27 and not polymer")
cmd.color("blue", "query_27 and polymer")
cmd.color("cyan", "query_27 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_27", "target_27", object="query_alignment_27")
    cmd.delete("query_alignment_27")
    print("Query 27 aligned to target_27 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_27 to target_27")

# Extract ligands from aligned full systems for pair 27 (excluding waters/ions)
cmd.create("target_ligand_27", "target_27 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_27")
cmd.show("sticks", "target_ligand_27")
cmd.color("orange", "target_ligand_27")
cmd.set("stick_radius", 0.3, "target_ligand_27")

cmd.create("query_ligand_27", "query_27 and not polymer")
cmd.hide("everything", "query_ligand_27")
cmd.show("sticks", "query_ligand_27")
cmd.color("cyan", "query_ligand_27")
cmd.set("stick_radius", 0.3, "query_ligand_27")

# Load target system 28: 3a6u__1__1.A__1.B_1.D
cmd.load("target_structures/3a6u_chains.pdb", "target_28")
cmd.hide("everything", "target_28")
cmd.show("cartoon", "target_28 and polymer")
cmd.show("sticks", "target_28 and not polymer")
cmd.color("red", "target_28 and polymer")
cmd.color("orange", "target_28 and not polymer")


# Align target_28 to target_1 as reference
try:
    alignment_result = cmd.align("target_28", "target_1", object="target_alignment_28")
    cmd.delete("target_alignment_28")
    print("Target 28 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_28 to target_1")

# Load query system 28: 7x9l__1__1.A__1.C_1.E_1.F
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7x9l__1__1.A__1.C_1.E_1.F/system.cif", "query_28")
cmd.hide("everything", "query_28")
cmd.show("cartoon", "query_28 and polymer")
cmd.show("sticks", "query_28 and not polymer")
cmd.color("blue", "query_28 and polymer")
cmd.color("cyan", "query_28 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_28", "target_28", object="query_alignment_28")
    cmd.delete("query_alignment_28")
    print("Query 28 aligned to target_28 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_28 to target_28")

# Extract ligands from aligned full systems for pair 28 (excluding waters/ions)
cmd.create("target_ligand_28", "target_28 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_28")
cmd.show("sticks", "target_ligand_28")
cmd.color("orange", "target_ligand_28")
cmd.set("stick_radius", 0.3, "target_ligand_28")

cmd.create("query_ligand_28", "query_28 and not polymer")
cmd.hide("everything", "query_ligand_28")
cmd.show("sticks", "query_ligand_28")
cmd.color("cyan", "query_ligand_28")
cmd.set("stick_radius", 0.3, "query_ligand_28")

# Load target system 29: 4u7p__1__1.A__1.F
cmd.load("target_structures/4u7p_chains.pdb", "target_29")
cmd.hide("everything", "target_29")
cmd.show("cartoon", "target_29 and polymer")
cmd.show("sticks", "target_29 and not polymer")
cmd.color("red", "target_29 and polymer")
cmd.color("orange", "target_29 and not polymer")


# Align target_29 to target_1 as reference
try:
    alignment_result = cmd.align("target_29", "target_1", object="target_alignment_29")
    cmd.delete("target_alignment_29")
    print("Target 29 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_29 to target_1")

# Load query system 29: 7x9d__1__1.A__1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7x9d__1__1.A__1.E/system.cif", "query_29")
cmd.hide("everything", "query_29")
cmd.show("cartoon", "query_29 and polymer")
cmd.show("sticks", "query_29 and not polymer")
cmd.color("blue", "query_29 and polymer")
cmd.color("cyan", "query_29 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_29", "target_29", object="query_alignment_29")
    cmd.delete("query_alignment_29")
    print("Query 29 aligned to target_29 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_29 to target_29")

# Extract ligands from aligned full systems for pair 29 (excluding waters/ions)
cmd.create("target_ligand_29", "target_29 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_29")
cmd.show("sticks", "target_ligand_29")
cmd.color("orange", "target_ligand_29")
cmd.set("stick_radius", 0.3, "target_ligand_29")

cmd.create("query_ligand_29", "query_29 and not polymer")
cmd.hide("everything", "query_ligand_29")
cmd.show("sticks", "query_ligand_29")
cmd.color("cyan", "query_ligand_29")
cmd.set("stick_radius", 0.3, "query_ligand_29")

# Load target system 30: 2vwb__1__1.A__1.C
cmd.load("target_structures/2vwb_chains.pdb", "target_30")
cmd.hide("everything", "target_30")
cmd.show("cartoon", "target_30 and polymer")
cmd.show("sticks", "target_30 and not polymer")
cmd.color("red", "target_30 and polymer")
cmd.color("orange", "target_30 and not polymer")


# Align target_30 to target_1 as reference
try:
    alignment_result = cmd.align("target_30", "target_1", object="target_alignment_30")
    cmd.delete("target_alignment_30")
    print("Target 30 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_30 to target_1")

# Load query system 30: 8ifx__1__1.A__1.C_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8ifx__1__1.A__1.C_1.D/system.cif", "query_30")
cmd.hide("everything", "query_30")
cmd.show("cartoon", "query_30 and polymer")
cmd.show("sticks", "query_30 and not polymer")
cmd.color("blue", "query_30 and polymer")
cmd.color("cyan", "query_30 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_30", "target_30", object="query_alignment_30")
    cmd.delete("query_alignment_30")
    print("Query 30 aligned to target_30 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_30 to target_30")

# Extract ligands from aligned full systems for pair 30 (excluding waters/ions)
cmd.create("target_ligand_30", "target_30 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_30")
cmd.show("sticks", "target_ligand_30")
cmd.color("orange", "target_ligand_30")
cmd.set("stick_radius", 0.3, "target_ligand_30")

cmd.create("query_ligand_30", "query_30 and not polymer")
cmd.hide("everything", "query_ligand_30")
cmd.show("sticks", "query_ligand_30")
cmd.color("cyan", "query_ligand_30")
cmd.set("stick_radius", 0.3, "query_ligand_30")

# Load target system 31: 6kw1__1__1.A_1.B__1.C_1.D_1.H
cmd.load("target_structures/6kw1_chains.pdb", "target_31")
cmd.hide("everything", "target_31")
cmd.show("cartoon", "target_31 and polymer")
cmd.show("sticks", "target_31 and not polymer")
cmd.color("red", "target_31 and polymer")
cmd.color("orange", "target_31 and not polymer")


# Align target_31 to target_1 as reference
try:
    alignment_result = cmd.align("target_31", "target_1", object="target_alignment_31")
    cmd.delete("target_alignment_31")
    print("Target 31 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_31 to target_1")

# Load query system 31: 7duy__1__1.A__1.B_1.C_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7duy__1__1.A__1.B_1.C_1.D/system.cif", "query_31")
cmd.hide("everything", "query_31")
cmd.show("cartoon", "query_31 and polymer")
cmd.show("sticks", "query_31 and not polymer")
cmd.color("blue", "query_31 and polymer")
cmd.color("cyan", "query_31 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_31", "target_31", object="query_alignment_31")
    cmd.delete("query_alignment_31")
    print("Query 31 aligned to target_31 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_31 to target_31")

# Extract ligands from aligned full systems for pair 31 (excluding waters/ions)
cmd.create("target_ligand_31", "target_31 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_31")
cmd.show("sticks", "target_ligand_31")
cmd.color("orange", "target_ligand_31")
cmd.set("stick_radius", 0.3, "target_ligand_31")

cmd.create("query_ligand_31", "query_31 and not polymer")
cmd.hide("everything", "query_ligand_31")
cmd.show("sticks", "query_ligand_31")
cmd.color("cyan", "query_ligand_31")
cmd.set("stick_radius", 0.3, "query_ligand_31")

# Load target system 32: 7ndo__1__1.A__1.C
cmd.load("target_structures/7ndo_chains.pdb", "target_32")
cmd.hide("everything", "target_32")
cmd.show("cartoon", "target_32 and polymer")
cmd.show("sticks", "target_32 and not polymer")
cmd.color("red", "target_32 and polymer")
cmd.color("orange", "target_32 and not polymer")


# Align target_32 to target_1 as reference
try:
    alignment_result = cmd.align("target_32", "target_1", object="target_alignment_32")
    cmd.delete("target_alignment_32")
    print("Target 32 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_32 to target_1")

# Load query system 32: 8duk__1__1.A__1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8duk__1__1.A__1.E/system.cif", "query_32")
cmd.hide("everything", "query_32")
cmd.show("cartoon", "query_32 and polymer")
cmd.show("sticks", "query_32 and not polymer")
cmd.color("blue", "query_32 and polymer")
cmd.color("cyan", "query_32 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_32", "target_32", object="query_alignment_32")
    cmd.delete("query_alignment_32")
    print("Query 32 aligned to target_32 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_32 to target_32")

# Extract ligands from aligned full systems for pair 32 (excluding waters/ions)
cmd.create("target_ligand_32", "target_32 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_32")
cmd.show("sticks", "target_ligand_32")
cmd.color("orange", "target_ligand_32")
cmd.set("stick_radius", 0.3, "target_ligand_32")

cmd.create("query_ligand_32", "query_32 and not polymer")
cmd.hide("everything", "query_ligand_32")
cmd.show("sticks", "query_ligand_32")
cmd.color("cyan", "query_ligand_32")
cmd.set("stick_radius", 0.3, "query_ligand_32")

# Load target system 33: 5olz__1__1.A__1.B
cmd.load("target_structures/5olz_chains.pdb", "target_33")
cmd.hide("everything", "target_33")
cmd.show("cartoon", "target_33 and polymer")
cmd.show("sticks", "target_33 and not polymer")
cmd.color("red", "target_33 and polymer")
cmd.color("orange", "target_33 and not polymer")


# Align target_33 to target_1 as reference
try:
    alignment_result = cmd.align("target_33", "target_1", object="target_alignment_33")
    cmd.delete("target_alignment_33")
    print("Target 33 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_33 to target_1")

# Load query system 33: 8du3__1__1.A__1.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8du3__1__1.A__1.B/system.cif", "query_33")
cmd.hide("everything", "query_33")
cmd.show("cartoon", "query_33 and polymer")
cmd.show("sticks", "query_33 and not polymer")
cmd.color("blue", "query_33 and polymer")
cmd.color("cyan", "query_33 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_33", "target_33", object="query_alignment_33")
    cmd.delete("query_alignment_33")
    print("Query 33 aligned to target_33 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_33 to target_33")

# Extract ligands from aligned full systems for pair 33 (excluding waters/ions)
cmd.create("target_ligand_33", "target_33 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_33")
cmd.show("sticks", "target_ligand_33")
cmd.color("orange", "target_ligand_33")
cmd.set("stick_radius", 0.3, "target_ligand_33")

cmd.create("query_ligand_33", "query_33 and not polymer")
cmd.hide("everything", "query_ligand_33")
cmd.show("sticks", "query_ligand_33")
cmd.color("cyan", "query_ligand_33")
cmd.set("stick_radius", 0.3, "query_ligand_33")

# Load target system 34: 7ndo__1__1.B__1.J
cmd.load("target_structures/7ndo_chains.pdb", "target_34")
cmd.hide("everything", "target_34")
cmd.show("cartoon", "target_34 and polymer")
cmd.show("sticks", "target_34 and not polymer")
cmd.color("red", "target_34 and polymer")
cmd.color("orange", "target_34 and not polymer")


# Align target_34 to target_1 as reference
try:
    alignment_result = cmd.align("target_34", "target_1", object="target_alignment_34")
    cmd.delete("target_alignment_34")
    print("Target 34 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_34 to target_1")

# Load query system 34: 8du8__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8du8__1__1.A__1.C/system.cif", "query_34")
cmd.hide("everything", "query_34")
cmd.show("cartoon", "query_34 and polymer")
cmd.show("sticks", "query_34 and not polymer")
cmd.color("blue", "query_34 and polymer")
cmd.color("cyan", "query_34 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_34", "target_34", object="query_alignment_34")
    cmd.delete("query_alignment_34")
    print("Query 34 aligned to target_34 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_34 to target_34")

# Extract ligands from aligned full systems for pair 34 (excluding waters/ions)
cmd.create("target_ligand_34", "target_34 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_34")
cmd.show("sticks", "target_ligand_34")
cmd.color("orange", "target_ligand_34")
cmd.set("stick_radius", 0.3, "target_ligand_34")

cmd.create("query_ligand_34", "query_34 and not polymer")
cmd.hide("everything", "query_ligand_34")
cmd.show("sticks", "query_ligand_34")
cmd.color("cyan", "query_ligand_34")
cmd.set("stick_radius", 0.3, "query_ligand_34")

# Load target system 35: 7ndo__1__1.B__1.J
cmd.load("target_structures/7ndo_chains.pdb", "target_35")
cmd.hide("everything", "target_35")
cmd.show("cartoon", "target_35 and polymer")
cmd.show("sticks", "target_35 and not polymer")
cmd.color("red", "target_35 and polymer")
cmd.color("orange", "target_35 and not polymer")


# Align target_35 to target_1 as reference
try:
    alignment_result = cmd.align("target_35", "target_1", object="target_alignment_35")
    cmd.delete("target_alignment_35")
    print("Target 35 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_35 to target_1")

# Load query system 35: 8du9__1__1.B__1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8du9__1__1.B__1.D/system.cif", "query_35")
cmd.hide("everything", "query_35")
cmd.show("cartoon", "query_35 and polymer")
cmd.show("sticks", "query_35 and not polymer")
cmd.color("blue", "query_35 and polymer")
cmd.color("cyan", "query_35 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_35", "target_35", object="query_alignment_35")
    cmd.delete("query_alignment_35")
    print("Query 35 aligned to target_35 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_35 to target_35")

# Extract ligands from aligned full systems for pair 35 (excluding waters/ions)
cmd.create("target_ligand_35", "target_35 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_35")
cmd.show("sticks", "target_ligand_35")
cmd.color("orange", "target_ligand_35")
cmd.set("stick_radius", 0.3, "target_ligand_35")

cmd.create("query_ligand_35", "query_35 and not polymer")
cmd.hide("everything", "query_ligand_35")
cmd.show("sticks", "query_ligand_35")
cmd.color("cyan", "query_ligand_35")
cmd.set("stick_radius", 0.3, "query_ligand_35")

# Load target system 36: 3vs1__2__1.B__1.H
cmd.load("target_structures/3vs1_chains.pdb", "target_36")
cmd.hide("everything", "target_36")
cmd.show("cartoon", "target_36 and polymer")
cmd.show("sticks", "target_36 and not polymer")
cmd.color("red", "target_36 and polymer")
cmd.color("orange", "target_36 and not polymer")


# Align target_36 to target_1 as reference
try:
    alignment_result = cmd.align("target_36", "target_1", object="target_alignment_36")
    cmd.delete("target_alignment_36")
    print("Target 36 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_36 to target_1")

# Load query system 36: 7dua__1__1.B__1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7dua__1__1.B__1.D/system.cif", "query_36")
cmd.hide("everything", "query_36")
cmd.show("cartoon", "query_36 and polymer")
cmd.show("sticks", "query_36 and not polymer")
cmd.color("blue", "query_36 and polymer")
cmd.color("cyan", "query_36 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_36", "target_36", object="query_alignment_36")
    cmd.delete("query_alignment_36")
    print("Query 36 aligned to target_36 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_36 to target_36")

# Extract ligands from aligned full systems for pair 36 (excluding waters/ions)
cmd.create("target_ligand_36", "target_36 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_36")
cmd.show("sticks", "target_ligand_36")
cmd.color("orange", "target_ligand_36")
cmd.set("stick_radius", 0.3, "target_ligand_36")

cmd.create("query_ligand_36", "query_36 and not polymer")
cmd.hide("everything", "query_ligand_36")
cmd.show("sticks", "query_ligand_36")
cmd.color("cyan", "query_ligand_36")
cmd.set("stick_radius", 0.3, "query_ligand_36")

# Load target system 37: 2bej__1__2.A__2.B_2.C
cmd.load("target_structures/2bej_chains.pdb", "target_37")
cmd.hide("everything", "target_37")
cmd.show("cartoon", "target_37 and polymer")
cmd.show("sticks", "target_37 and not polymer")
cmd.color("red", "target_37 and polymer")
cmd.color("orange", "target_37 and not polymer")


# Align target_37 to target_1 as reference
try:
    alignment_result = cmd.align("target_37", "target_1", object="target_alignment_37")
    cmd.delete("target_alignment_37")
    print("Target 37 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_37 to target_1")

# Load query system 37: 7dut__1__2.A__2.B_2.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7dut__1__2.A__2.B_2.C/system.cif", "query_37")
cmd.hide("everything", "query_37")
cmd.show("cartoon", "query_37 and polymer")
cmd.show("sticks", "query_37 and not polymer")
cmd.color("blue", "query_37 and polymer")
cmd.color("cyan", "query_37 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_37", "target_37", object="query_alignment_37")
    cmd.delete("query_alignment_37")
    print("Query 37 aligned to target_37 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_37 to target_37")

# Extract ligands from aligned full systems for pair 37 (excluding waters/ions)
cmd.create("target_ligand_37", "target_37 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_37")
cmd.show("sticks", "target_ligand_37")
cmd.color("orange", "target_ligand_37")
cmd.set("stick_radius", 0.3, "target_ligand_37")

cmd.create("query_ligand_37", "query_37 and not polymer")
cmd.hide("everything", "query_ligand_37")
cmd.show("sticks", "query_ligand_37")
cmd.color("cyan", "query_ligand_37")
cmd.set("stick_radius", 0.3, "query_ligand_37")

# Load target system 38: 7ndo__1__1.B__1.J
cmd.load("target_structures/7ndo_chains.pdb", "target_38")
cmd.hide("everything", "target_38")
cmd.show("cartoon", "target_38 and polymer")
cmd.show("sticks", "target_38 and not polymer")
cmd.color("red", "target_38 and polymer")
cmd.color("orange", "target_38 and not polymer")


# Align target_38 to target_1 as reference
try:
    alignment_result = cmd.align("target_38", "target_1", object="target_alignment_38")
    cmd.delete("target_alignment_38")
    print("Target 38 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_38 to target_1")

# Load query system 38: 8dui__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8dui__1__1.A__1.C/system.cif", "query_38")
cmd.hide("everything", "query_38")
cmd.show("cartoon", "query_38 and polymer")
cmd.show("sticks", "query_38 and not polymer")
cmd.color("blue", "query_38 and polymer")
cmd.color("cyan", "query_38 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_38", "target_38", object="query_alignment_38")
    cmd.delete("query_alignment_38")
    print("Query 38 aligned to target_38 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_38 to target_38")

# Extract ligands from aligned full systems for pair 38 (excluding waters/ions)
cmd.create("target_ligand_38", "target_38 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_38")
cmd.show("sticks", "target_ligand_38")
cmd.color("orange", "target_ligand_38")
cmd.set("stick_radius", 0.3, "target_ligand_38")

cmd.create("query_ligand_38", "query_38 and not polymer")
cmd.hide("everything", "query_ligand_38")
cmd.show("sticks", "query_ligand_38")
cmd.color("cyan", "query_ligand_38")
cmd.set("stick_radius", 0.3, "query_ligand_38")

# Load target system 39: 7ju5__1__1.A__1.C
cmd.load("target_structures/7ju5_chains.pdb", "target_39")
cmd.hide("everything", "target_39")
cmd.show("cartoon", "target_39 and polymer")
cmd.show("sticks", "target_39 and not polymer")
cmd.color("red", "target_39 and polymer")
cmd.color("orange", "target_39 and not polymer")


# Align target_39 to target_1 as reference
try:
    alignment_result = cmd.align("target_39", "target_1", object="target_alignment_39")
    cmd.delete("target_alignment_39")
    print("Target 39 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_39 to target_1")

# Load query system 39: 7du9__1__1.A_1.B__1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7du9__1__1.A_1.B__1.D/system.cif", "query_39")
cmd.hide("everything", "query_39")
cmd.show("cartoon", "query_39 and polymer")
cmd.show("sticks", "query_39 and not polymer")
cmd.color("blue", "query_39 and polymer")
cmd.color("cyan", "query_39 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_39", "target_39", object="query_alignment_39")
    cmd.delete("query_alignment_39")
    print("Query 39 aligned to target_39 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_39 to target_39")

# Extract ligands from aligned full systems for pair 39 (excluding waters/ions)
cmd.create("target_ligand_39", "target_39 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_39")
cmd.show("sticks", "target_ligand_39")
cmd.color("orange", "target_ligand_39")
cmd.set("stick_radius", 0.3, "target_ligand_39")

cmd.create("query_ligand_39", "query_39 and not polymer")
cmd.hide("everything", "query_ligand_39")
cmd.show("sticks", "query_ligand_39")
cmd.color("cyan", "query_ligand_39")
cmd.set("stick_radius", 0.3, "query_ligand_39")

# Load target system 40: 7ndo__1__1.B__1.J
cmd.load("target_structures/7ndo_chains.pdb", "target_40")
cmd.hide("everything", "target_40")
cmd.show("cartoon", "target_40 and polymer")
cmd.show("sticks", "target_40 and not polymer")
cmd.color("red", "target_40 and polymer")
cmd.color("orange", "target_40 and not polymer")


# Align target_40 to target_1 as reference
try:
    alignment_result = cmd.align("target_40", "target_1", object="target_alignment_40")
    cmd.delete("target_alignment_40")
    print("Target 40 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_40 to target_1")

# Load query system 40: 8dub__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8dub__1__1.A__1.C/system.cif", "query_40")
cmd.hide("everything", "query_40")
cmd.show("cartoon", "query_40 and polymer")
cmd.show("sticks", "query_40 and not polymer")
cmd.color("blue", "query_40 and polymer")
cmd.color("cyan", "query_40 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_40", "target_40", object="query_alignment_40")
    cmd.delete("query_alignment_40")
    print("Query 40 aligned to target_40 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_40 to target_40")

# Extract ligands from aligned full systems for pair 40 (excluding waters/ions)
cmd.create("target_ligand_40", "target_40 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_40")
cmd.show("sticks", "target_ligand_40")
cmd.color("orange", "target_ligand_40")
cmd.set("stick_radius", 0.3, "target_ligand_40")

cmd.create("query_ligand_40", "query_40 and not polymer")
cmd.hide("everything", "query_ligand_40")
cmd.show("sticks", "query_ligand_40")
cmd.color("cyan", "query_ligand_40")
cmd.set("stick_radius", 0.3, "query_ligand_40")

# Load target system 41: 7ndo__1__1.B__1.J
cmd.load("target_structures/7ndo_chains.pdb", "target_41")
cmd.hide("everything", "target_41")
cmd.show("cartoon", "target_41 and polymer")
cmd.show("sticks", "target_41 and not polymer")
cmd.color("red", "target_41 and polymer")
cmd.color("orange", "target_41 and not polymer")


# Align target_41 to target_1 as reference
try:
    alignment_result = cmd.align("target_41", "target_1", object="target_alignment_41")
    cmd.delete("target_alignment_41")
    print("Target 41 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_41 to target_1")

# Load query system 41: 8du6__1__1.B__1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8du6__1__1.B__1.D/system.cif", "query_41")
cmd.hide("everything", "query_41")
cmd.show("cartoon", "query_41 and polymer")
cmd.show("sticks", "query_41 and not polymer")
cmd.color("blue", "query_41 and polymer")
cmd.color("cyan", "query_41 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_41", "target_41", object="query_alignment_41")
    cmd.delete("query_alignment_41")
    print("Query 41 aligned to target_41 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_41 to target_41")

# Extract ligands from aligned full systems for pair 41 (excluding waters/ions)
cmd.create("target_ligand_41", "target_41 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_41")
cmd.show("sticks", "target_ligand_41")
cmd.color("orange", "target_ligand_41")
cmd.set("stick_radius", 0.3, "target_ligand_41")

cmd.create("query_ligand_41", "query_41 and not polymer")
cmd.hide("everything", "query_ligand_41")
cmd.show("sticks", "query_ligand_41")
cmd.color("cyan", "query_ligand_41")
cmd.set("stick_radius", 0.3, "query_ligand_41")

# Load target system 42: 7ndo__1__1.B__1.J
cmd.load("target_structures/7ndo_chains.pdb", "target_42")
cmd.hide("everything", "target_42")
cmd.show("cartoon", "target_42 and polymer")
cmd.show("sticks", "target_42 and not polymer")
cmd.color("red", "target_42 and polymer")
cmd.color("orange", "target_42 and not polymer")


# Align target_42 to target_1 as reference
try:
    alignment_result = cmd.align("target_42", "target_1", object="target_alignment_42")
    cmd.delete("target_alignment_42")
    print("Target 42 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_42 to target_1")

# Load query system 42: 8duh__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8duh__1__1.A__1.C/system.cif", "query_42")
cmd.hide("everything", "query_42")
cmd.show("cartoon", "query_42 and polymer")
cmd.show("sticks", "query_42 and not polymer")
cmd.color("blue", "query_42 and polymer")
cmd.color("cyan", "query_42 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_42", "target_42", object="query_alignment_42")
    cmd.delete("query_alignment_42")
    print("Query 42 aligned to target_42 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_42 to target_42")

# Extract ligands from aligned full systems for pair 42 (excluding waters/ions)
cmd.create("target_ligand_42", "target_42 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_42")
cmd.show("sticks", "target_ligand_42")
cmd.color("orange", "target_ligand_42")
cmd.set("stick_radius", 0.3, "target_ligand_42")

cmd.create("query_ligand_42", "query_42 and not polymer")
cmd.hide("everything", "query_ligand_42")
cmd.show("sticks", "query_ligand_42")
cmd.color("cyan", "query_ligand_42")
cmd.set("stick_radius", 0.3, "query_ligand_42")

# Load target system 43: 1y0x__1__1.A__1.H
cmd.load("target_structures/1y0x_chains.pdb", "target_43")
cmd.hide("everything", "target_43")
cmd.show("cartoon", "target_43 and polymer")
cmd.show("sticks", "target_43 and not polymer")
cmd.color("red", "target_43 and polymer")
cmd.color("orange", "target_43 and not polymer")


# Align target_43 to target_1 as reference
try:
    alignment_result = cmd.align("target_43", "target_1", object="target_alignment_43")
    cmd.delete("target_alignment_43")
    print("Target 43 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_43 to target_1")

# Load query system 43: 7qdt__1__1.A__1.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7qdt__1__1.A__1.B/system.cif", "query_43")
cmd.hide("everything", "query_43")
cmd.show("cartoon", "query_43 and polymer")
cmd.show("sticks", "query_43 and not polymer")
cmd.color("blue", "query_43 and polymer")
cmd.color("cyan", "query_43 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_43", "target_43", object="query_alignment_43")
    cmd.delete("query_alignment_43")
    print("Query 43 aligned to target_43 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_43 to target_43")

# Extract ligands from aligned full systems for pair 43 (excluding waters/ions)
cmd.create("target_ligand_43", "target_43 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_43")
cmd.show("sticks", "target_ligand_43")
cmd.color("orange", "target_ligand_43")
cmd.set("stick_radius", 0.3, "target_ligand_43")

cmd.create("query_ligand_43", "query_43 and not polymer")
cmd.hide("everything", "query_ligand_43")
cmd.show("sticks", "query_ligand_43")
cmd.color("cyan", "query_ligand_43")
cmd.set("stick_radius", 0.3, "query_ligand_43")

# Load target system 44: 7bhv__1__1.A_2.A__1.B_2.B
cmd.load("target_structures/7bhv_chains.pdb", "target_44")
cmd.hide("everything", "target_44")
cmd.show("cartoon", "target_44 and polymer")
cmd.show("sticks", "target_44 and not polymer")
cmd.color("red", "target_44 and polymer")
cmd.color("orange", "target_44 and not polymer")


# Align target_44 to target_1 as reference
try:
    alignment_result = cmd.align("target_44", "target_1", object="target_alignment_44")
    cmd.delete("target_alignment_44")
    print("Target 44 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_44 to target_1")

# Load query system 44: 8qdy__1__1.A_2.A__1.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8qdy__1__1.A_2.A__1.B/system.cif", "query_44")
cmd.hide("everything", "query_44")
cmd.show("cartoon", "query_44 and polymer")
cmd.show("sticks", "query_44 and not polymer")
cmd.color("blue", "query_44 and polymer")
cmd.color("cyan", "query_44 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_44", "target_44", object="query_alignment_44")
    cmd.delete("query_alignment_44")
    print("Query 44 aligned to target_44 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_44 to target_44")

# Extract ligands from aligned full systems for pair 44 (excluding waters/ions)
cmd.create("target_ligand_44", "target_44 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_44")
cmd.show("sticks", "target_ligand_44")
cmd.color("orange", "target_ligand_44")
cmd.set("stick_radius", 0.3, "target_ligand_44")

cmd.create("query_ligand_44", "query_44 and not polymer")
cmd.hide("everything", "query_ligand_44")
cmd.show("sticks", "query_ligand_44")
cmd.color("cyan", "query_ligand_44")
cmd.set("stick_radius", 0.3, "query_ligand_44")

# Load target system 45: 7kce__1__1.A_2.A__1.B_2.B
cmd.load("target_structures/7kce_chains.pdb", "target_45")
cmd.hide("everything", "target_45")
cmd.show("cartoon", "target_45 and polymer")
cmd.show("sticks", "target_45 and not polymer")
cmd.color("red", "target_45 and polymer")
cmd.color("orange", "target_45 and not polymer")


# Align target_45 to target_1 as reference
try:
    alignment_result = cmd.align("target_45", "target_1", object="target_alignment_45")
    cmd.delete("target_alignment_45")
    print("Target 45 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_45 to target_1")

# Load query system 45: 8qdz__1__1.A_2.A__2.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8qdz__1__1.A_2.A__2.B/system.cif", "query_45")
cmd.hide("everything", "query_45")
cmd.show("cartoon", "query_45 and polymer")
cmd.show("sticks", "query_45 and not polymer")
cmd.color("blue", "query_45 and polymer")
cmd.color("cyan", "query_45 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_45", "target_45", object="query_alignment_45")
    cmd.delete("query_alignment_45")
    print("Query 45 aligned to target_45 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_45 to target_45")

# Extract ligands from aligned full systems for pair 45 (excluding waters/ions)
cmd.create("target_ligand_45", "target_45 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_45")
cmd.show("sticks", "target_ligand_45")
cmd.color("orange", "target_ligand_45")
cmd.set("stick_radius", 0.3, "target_ligand_45")

cmd.create("query_ligand_45", "query_45 and not polymer")
cmd.hide("everything", "query_ligand_45")
cmd.show("sticks", "query_ligand_45")
cmd.color("cyan", "query_ligand_45")
cmd.set("stick_radius", 0.3, "query_ligand_45")

# Load target system 46: 2rhr__1__2.B__2.D_2.E_2.F
cmd.load("target_structures/2rhr_chains.pdb", "target_46")
cmd.hide("everything", "target_46")
cmd.show("cartoon", "target_46 and polymer")
cmd.show("sticks", "target_46 and not polymer")
cmd.color("red", "target_46 and polymer")
cmd.color("orange", "target_46 and not polymer")


# Align target_46 to target_1 as reference
try:
    alignment_result = cmd.align("target_46", "target_1", object="target_alignment_46")
    cmd.delete("target_alignment_46")
    print("Target 46 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_46 to target_1")

# Load query system 46: 7yb2__1__1.C__1.L_1.M
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7yb2__1__1.C__1.L_1.M/system.cif", "query_46")
cmd.hide("everything", "query_46")
cmd.show("cartoon", "query_46 and polymer")
cmd.show("sticks", "query_46 and not polymer")
cmd.color("blue", "query_46 and polymer")
cmd.color("cyan", "query_46 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_46", "target_46", object="query_alignment_46")
    cmd.delete("query_alignment_46")
    print("Query 46 aligned to target_46 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_46 to target_46")

# Extract ligands from aligned full systems for pair 46 (excluding waters/ions)
cmd.create("target_ligand_46", "target_46 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_46")
cmd.show("sticks", "target_ligand_46")
cmd.color("orange", "target_ligand_46")
cmd.set("stick_radius", 0.3, "target_ligand_46")

cmd.create("query_ligand_46", "query_46 and not polymer")
cmd.hide("everything", "query_ligand_46")
cmd.show("sticks", "query_ligand_46")
cmd.color("cyan", "query_ligand_46")
cmd.set("stick_radius", 0.3, "query_ligand_46")

# Load target system 47: 6b3v__1__1.A_2.A__2.B_2.C_2.D_2.F
cmd.load("target_structures/6b3v_chains.pdb", "target_47")
cmd.hide("everything", "target_47")
cmd.show("cartoon", "target_47 and polymer")
cmd.show("sticks", "target_47 and not polymer")
cmd.color("red", "target_47 and polymer")
cmd.color("orange", "target_47 and not polymer")


# Align target_47 to target_1 as reference
try:
    alignment_result = cmd.align("target_47", "target_1", object="target_alignment_47")
    cmd.delete("target_alignment_47")
    print("Target 47 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_47 to target_1")

# Load query system 47: 6x4j__1__1.A_2.A__2.B_2.C_2.D_2.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/6x4j__1__1.A_2.A__2.B_2.C_2.D_2.E/system.cif", "query_47")
cmd.hide("everything", "query_47")
cmd.show("cartoon", "query_47 and polymer")
cmd.show("sticks", "query_47 and not polymer")
cmd.color("blue", "query_47 and polymer")
cmd.color("cyan", "query_47 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_47", "target_47", object="query_alignment_47")
    cmd.delete("query_alignment_47")
    print("Query 47 aligned to target_47 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_47 to target_47")

# Extract ligands from aligned full systems for pair 47 (excluding waters/ions)
cmd.create("target_ligand_47", "target_47 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_47")
cmd.show("sticks", "target_ligand_47")
cmd.color("orange", "target_ligand_47")
cmd.set("stick_radius", 0.3, "target_ligand_47")

cmd.create("query_ligand_47", "query_47 and not polymer")
cmd.hide("everything", "query_ligand_47")
cmd.show("sticks", "query_ligand_47")
cmd.color("cyan", "query_ligand_47")
cmd.set("stick_radius", 0.3, "query_ligand_47")

# Load target system 48: 6b3v__1__1.A_2.A__2.B_2.C_2.D_2.F
cmd.load("target_structures/6b3v_chains.pdb", "target_48")
cmd.hide("everything", "target_48")
cmd.show("cartoon", "target_48 and polymer")
cmd.show("sticks", "target_48 and not polymer")
cmd.color("red", "target_48 and polymer")
cmd.color("orange", "target_48 and not polymer")


# Align target_48 to target_1 as reference
try:
    alignment_result = cmd.align("target_48", "target_1", object="target_alignment_48")
    cmd.delete("target_alignment_48")
    print("Target 48 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_48 to target_1")

# Load query system 48: 6x4l__1__1.A_2.A__2.B_2.C_2.D_2.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/6x4l__1__1.A_2.A__2.B_2.C_2.D_2.E/system.cif", "query_48")
cmd.hide("everything", "query_48")
cmd.show("cartoon", "query_48 and polymer")
cmd.show("sticks", "query_48 and not polymer")
cmd.color("blue", "query_48 and polymer")
cmd.color("cyan", "query_48 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_48", "target_48", object="query_alignment_48")
    cmd.delete("query_alignment_48")
    print("Query 48 aligned to target_48 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_48 to target_48")

# Extract ligands from aligned full systems for pair 48 (excluding waters/ions)
cmd.create("target_ligand_48", "target_48 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_48")
cmd.show("sticks", "target_ligand_48")
cmd.color("orange", "target_ligand_48")
cmd.set("stick_radius", 0.3, "target_ligand_48")

cmd.create("query_ligand_48", "query_48 and not polymer")
cmd.hide("everything", "query_ligand_48")
cmd.show("sticks", "query_ligand_48")
cmd.color("cyan", "query_ligand_48")
cmd.set("stick_radius", 0.3, "query_ligand_48")

# Load target system 49: 4ogr__3__1.G__1.O
cmd.load("target_structures/4ogr_chains.pdb", "target_49")
cmd.hide("everything", "target_49")
cmd.show("cartoon", "target_49 and polymer")
cmd.show("sticks", "target_49 and not polymer")
cmd.color("red", "target_49 and polymer")
cmd.color("orange", "target_49 and not polymer")


# Align target_49 to target_1 as reference
try:
    alignment_result = cmd.align("target_49", "target_1", object="target_alignment_49")
    cmd.delete("target_alignment_49")
    print("Target 49 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_49 to target_1")

# Load query system 49: 7x4u__1__1.A__1.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7x4u__1__1.A__1.B/system.cif", "query_49")
cmd.hide("everything", "query_49")
cmd.show("cartoon", "query_49 and polymer")
cmd.show("sticks", "query_49 and not polymer")
cmd.color("blue", "query_49 and polymer")
cmd.color("cyan", "query_49 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_49", "target_49", object="query_alignment_49")
    cmd.delete("query_alignment_49")
    print("Query 49 aligned to target_49 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_49 to target_49")

# Extract ligands from aligned full systems for pair 49 (excluding waters/ions)
cmd.create("target_ligand_49", "target_49 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_49")
cmd.show("sticks", "target_ligand_49")
cmd.color("orange", "target_ligand_49")
cmd.set("stick_radius", 0.3, "target_ligand_49")

cmd.create("query_ligand_49", "query_49 and not polymer")
cmd.hide("everything", "query_ligand_49")
cmd.show("sticks", "query_ligand_49")
cmd.color("cyan", "query_ligand_49")
cmd.set("stick_radius", 0.3, "query_ligand_49")

# Load target system 50: 6e0n__1__1.A__1.D
cmd.load("target_structures/6e0n_chains.pdb", "target_50")
cmd.hide("everything", "target_50")
cmd.show("cartoon", "target_50 and polymer")
cmd.show("sticks", "target_50 and not polymer")
cmd.color("red", "target_50 and polymer")
cmd.color("orange", "target_50 and not polymer")


# Align target_50 to target_1 as reference
try:
    alignment_result = cmd.align("target_50", "target_1", object="target_alignment_50")
    cmd.delete("target_alignment_50")
    print("Target 50 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_50 to target_1")

# Load query system 50: 7x4t__1__1.A_1.B__1.C_1.D_1.E_1.F_1.G
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7x4t__1__1.A_1.B__1.C_1.D_1.E_1.F_1.G/system.cif", "query_50")
cmd.hide("everything", "query_50")
cmd.show("cartoon", "query_50 and polymer")
cmd.show("sticks", "query_50 and not polymer")
cmd.color("blue", "query_50 and polymer")
cmd.color("cyan", "query_50 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_50", "target_50", object="query_alignment_50")
    cmd.delete("query_alignment_50")
    print("Query 50 aligned to target_50 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_50 to target_50")

# Extract ligands from aligned full systems for pair 50 (excluding waters/ions)
cmd.create("target_ligand_50", "target_50 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_50")
cmd.show("sticks", "target_ligand_50")
cmd.color("orange", "target_ligand_50")
cmd.set("stick_radius", 0.3, "target_ligand_50")

cmd.create("query_ligand_50", "query_50 and not polymer")
cmd.hide("everything", "query_ligand_50")
cmd.show("sticks", "query_ligand_50")
cmd.color("cyan", "query_ligand_50")
cmd.set("stick_radius", 0.3, "query_ligand_50")

# Load target system 51: 6b3v__1__1.A_2.A__1.B_1.C_1.D_1.F
cmd.load("target_structures/6b3v_chains.pdb", "target_51")
cmd.hide("everything", "target_51")
cmd.show("cartoon", "target_51 and polymer")
cmd.show("sticks", "target_51 and not polymer")
cmd.color("red", "target_51 and polymer")
cmd.color("orange", "target_51 and not polymer")


# Align target_51 to target_1 as reference
try:
    alignment_result = cmd.align("target_51", "target_1", object="target_alignment_51")
    cmd.delete("target_alignment_51")
    print("Target 51 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_51 to target_1")

# Load query system 51: 6x4k__1__1.A_2.A__1.B_1.C_1.D_1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/6x4k__1__1.A_2.A__1.B_1.C_1.D_1.E/system.cif", "query_51")
cmd.hide("everything", "query_51")
cmd.show("cartoon", "query_51 and polymer")
cmd.show("sticks", "query_51 and not polymer")
cmd.color("blue", "query_51 and polymer")
cmd.color("cyan", "query_51 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_51", "target_51", object="query_alignment_51")
    cmd.delete("query_alignment_51")
    print("Query 51 aligned to target_51 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_51 to target_51")

# Extract ligands from aligned full systems for pair 51 (excluding waters/ions)
cmd.create("target_ligand_51", "target_51 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_51")
cmd.show("sticks", "target_ligand_51")
cmd.color("orange", "target_ligand_51")
cmd.set("stick_radius", 0.3, "target_ligand_51")

cmd.create("query_ligand_51", "query_51 and not polymer")
cmd.hide("everything", "query_ligand_51")
cmd.show("sticks", "query_ligand_51")
cmd.color("cyan", "query_ligand_51")
cmd.set("stick_radius", 0.3, "query_ligand_51")

# Load target system 52: 6e0n__1__1.A__1.B_1.C_1.E
cmd.load("target_structures/6e0n_chains.pdb", "target_52")
cmd.hide("everything", "target_52")
cmd.show("cartoon", "target_52 and polymer")
cmd.show("sticks", "target_52 and not polymer")
cmd.color("red", "target_52 and polymer")
cmd.color("orange", "target_52 and not polymer")


# Align target_52 to target_1 as reference
try:
    alignment_result = cmd.align("target_52", "target_1", object="target_alignment_52")
    cmd.delete("target_alignment_52")
    print("Target 52 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_52 to target_1")

# Load query system 52: 7x4g__1__1.A__1.B_1.C_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7x4g__1__1.A__1.B_1.C_1.D/system.cif", "query_52")
cmd.hide("everything", "query_52")
cmd.show("cartoon", "query_52 and polymer")
cmd.show("sticks", "query_52 and not polymer")
cmd.color("blue", "query_52 and polymer")
cmd.color("cyan", "query_52 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_52", "target_52", object="query_alignment_52")
    cmd.delete("query_alignment_52")
    print("Query 52 aligned to target_52 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_52 to target_52")

# Extract ligands from aligned full systems for pair 52 (excluding waters/ions)
cmd.create("target_ligand_52", "target_52 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_52")
cmd.show("sticks", "target_ligand_52")
cmd.color("orange", "target_ligand_52")
cmd.set("stick_radius", 0.3, "target_ligand_52")

cmd.create("query_ligand_52", "query_52 and not polymer")
cmd.hide("everything", "query_ligand_52")
cmd.show("sticks", "query_ligand_52")
cmd.color("cyan", "query_ligand_52")
cmd.set("stick_radius", 0.3, "query_ligand_52")

# Load target system 53: 6tnd__1__1.A__1.B
cmd.load("target_structures/6tnd_chains.pdb", "target_53")
cmd.hide("everything", "target_53")
cmd.show("cartoon", "target_53 and polymer")
cmd.show("sticks", "target_53 and not polymer")
cmd.color("red", "target_53 and polymer")
cmd.color("orange", "target_53 and not polymer")


# Align target_53 to target_1 as reference
try:
    alignment_result = cmd.align("target_53", "target_1", object="target_alignment_53")
    cmd.delete("target_alignment_53")
    print("Target 53 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_53 to target_1")

# Load query system 53: 7vbt__1__1.B__1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7vbt__1__1.B__1.D/system.cif", "query_53")
cmd.hide("everything", "query_53")
cmd.show("cartoon", "query_53 and polymer")
cmd.show("sticks", "query_53 and not polymer")
cmd.color("blue", "query_53 and polymer")
cmd.color("cyan", "query_53 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_53", "target_53", object="query_alignment_53")
    cmd.delete("query_alignment_53")
    print("Query 53 aligned to target_53 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_53 to target_53")

# Extract ligands from aligned full systems for pair 53 (excluding waters/ions)
cmd.create("target_ligand_53", "target_53 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_53")
cmd.show("sticks", "target_ligand_53")
cmd.color("orange", "target_ligand_53")
cmd.set("stick_radius", 0.3, "target_ligand_53")

cmd.create("query_ligand_53", "query_53 and not polymer")
cmd.hide("everything", "query_ligand_53")
cmd.show("sticks", "query_ligand_53")
cmd.color("cyan", "query_ligand_53")
cmd.set("stick_radius", 0.3, "query_ligand_53")

# Load target system 54: 1bto__1__1.A_1.D__1.E_1.G_1.H
cmd.load("target_structures/1bto_chains.pdb", "target_54")
cmd.hide("everything", "target_54")
cmd.show("cartoon", "target_54 and polymer")
cmd.show("sticks", "target_54 and not polymer")
cmd.color("red", "target_54 and polymer")
cmd.color("orange", "target_54 and not polymer")


# Align target_54 to target_1 as reference
try:
    alignment_result = cmd.align("target_54", "target_1", object="target_alignment_54")
    cmd.delete("target_alignment_54")
    print("Target 54 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_54 to target_1")

# Load query system 54: 7vb6__1__1.A_1.B__1.E_1.G_1.I
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7vb6__1__1.A_1.B__1.E_1.G_1.I/system.cif", "query_54")
cmd.hide("everything", "query_54")
cmd.show("cartoon", "query_54 and polymer")
cmd.show("sticks", "query_54 and not polymer")
cmd.color("blue", "query_54 and polymer")
cmd.color("cyan", "query_54 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_54", "target_54", object="query_alignment_54")
    cmd.delete("query_alignment_54")
    print("Query 54 aligned to target_54 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_54 to target_54")

# Extract ligands from aligned full systems for pair 54 (excluding waters/ions)
cmd.create("target_ligand_54", "target_54 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_54")
cmd.show("sticks", "target_ligand_54")
cmd.color("orange", "target_ligand_54")
cmd.set("stick_radius", 0.3, "target_ligand_54")

cmd.create("query_ligand_54", "query_54 and not polymer")
cmd.hide("everything", "query_ligand_54")
cmd.show("sticks", "query_ligand_54")
cmd.color("cyan", "query_ligand_54")
cmd.set("stick_radius", 0.3, "query_ligand_54")

# Load target system 55: 7ebg__1__1.A__1.D
cmd.load("target_structures/7ebg_chains.pdb", "target_55")
cmd.hide("everything", "target_55")
cmd.show("cartoon", "target_55 and polymer")
cmd.show("sticks", "target_55 and not polymer")
cmd.color("red", "target_55 and polymer")
cmd.color("orange", "target_55 and not polymer")


# Align target_55 to target_1 as reference
try:
    alignment_result = cmd.align("target_55", "target_1", object="target_alignment_55")
    cmd.delete("target_alignment_55")
    print("Target 55 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_55 to target_1")

# Load query system 55: 7vbv__1__1.B__1.N
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7vbv__1__1.B__1.N/system.cif", "query_55")
cmd.hide("everything", "query_55")
cmd.show("cartoon", "query_55 and polymer")
cmd.show("sticks", "query_55 and not polymer")
cmd.color("blue", "query_55 and polymer")
cmd.color("cyan", "query_55 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_55", "target_55", object="query_alignment_55")
    cmd.delete("query_alignment_55")
    print("Query 55 aligned to target_55 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_55 to target_55")

# Extract ligands from aligned full systems for pair 55 (excluding waters/ions)
cmd.create("target_ligand_55", "target_55 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_55")
cmd.show("sticks", "target_ligand_55")
cmd.color("orange", "target_ligand_55")
cmd.set("stick_radius", 0.3, "target_ligand_55")

cmd.create("query_ligand_55", "query_55 and not polymer")
cmd.hide("everything", "query_ligand_55")
cmd.show("sticks", "query_ligand_55")
cmd.color("cyan", "query_ligand_55")
cmd.set("stick_radius", 0.3, "query_ligand_55")

# Load target system 56: 2jhg__1__1.A_1.B__1.G_1.I_1.J
cmd.load("target_structures/2jhg_chains.pdb", "target_56")
cmd.hide("everything", "target_56")
cmd.show("cartoon", "target_56 and polymer")
cmd.show("sticks", "target_56 and not polymer")
cmd.color("red", "target_56 and polymer")
cmd.color("orange", "target_56 and not polymer")


# Align target_56 to target_1 as reference
try:
    alignment_result = cmd.align("target_56", "target_1", object="target_alignment_56")
    cmd.delete("target_alignment_56")
    print("Target 56 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_56 to target_1")

# Load query system 56: 7vb3__1__1.A_1.B__1.R_1.T_1.U
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7vb3__1__1.A_1.B__1.R_1.T_1.U/system.cif", "query_56")
cmd.hide("everything", "query_56")
cmd.show("cartoon", "query_56 and polymer")
cmd.show("sticks", "query_56 and not polymer")
cmd.color("blue", "query_56 and polymer")
cmd.color("cyan", "query_56 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_56", "target_56", object="query_alignment_56")
    cmd.delete("query_alignment_56")
    print("Query 56 aligned to target_56 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_56 to target_56")

# Extract ligands from aligned full systems for pair 56 (excluding waters/ions)
cmd.create("target_ligand_56", "target_56 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_56")
cmd.show("sticks", "target_ligand_56")
cmd.color("orange", "target_ligand_56")
cmd.set("stick_radius", 0.3, "target_ligand_56")

cmd.create("query_ligand_56", "query_56 and not polymer")
cmd.hide("everything", "query_ligand_56")
cmd.show("sticks", "query_ligand_56")
cmd.color("cyan", "query_ligand_56")
cmd.set("stick_radius", 0.3, "query_ligand_56")

# Load target system 57: 7auz__1__1.A__1.B_1.I
cmd.load("target_structures/7auz_chains.pdb", "target_57")
cmd.hide("everything", "target_57")
cmd.show("cartoon", "target_57 and polymer")
cmd.show("sticks", "target_57 and not polymer")
cmd.color("red", "target_57 and polymer")
cmd.color("orange", "target_57 and not polymer")


# Align target_57 to target_1 as reference
try:
    alignment_result = cmd.align("target_57", "target_1", object="target_alignment_57")
    cmd.delete("target_alignment_57")
    print("Target 57 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_57 to target_1")

# Load query system 57: 8qq4__1__1.A__1.B_1.I
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8qq4__1__1.A__1.B_1.I/system.cif", "query_57")
cmd.hide("everything", "query_57")
cmd.show("cartoon", "query_57 and polymer")
cmd.show("sticks", "query_57 and not polymer")
cmd.color("blue", "query_57 and polymer")
cmd.color("cyan", "query_57 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_57", "target_57", object="query_alignment_57")
    cmd.delete("query_alignment_57")
    print("Query 57 aligned to target_57 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_57 to target_57")

# Extract ligands from aligned full systems for pair 57 (excluding waters/ions)
cmd.create("target_ligand_57", "target_57 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_57")
cmd.show("sticks", "target_ligand_57")
cmd.color("orange", "target_ligand_57")
cmd.set("stick_radius", 0.3, "target_ligand_57")

cmd.create("query_ligand_57", "query_57 and not polymer")
cmd.hide("everything", "query_ligand_57")
cmd.show("sticks", "query_ligand_57")
cmd.color("cyan", "query_ligand_57")
cmd.set("stick_radius", 0.3, "query_ligand_57")

# Load target system 58: 6mep__1__1.B__1.I_1.J
cmd.load("target_structures/6mep_chains.pdb", "target_58")
cmd.hide("everything", "target_58")
cmd.show("cartoon", "target_58 and polymer")
cmd.show("sticks", "target_58 and not polymer")
cmd.color("red", "target_58 and polymer")
cmd.color("orange", "target_58 and not polymer")


# Align target_58 to target_1 as reference
try:
    alignment_result = cmd.align("target_58", "target_1", object="target_alignment_58")
    cmd.delete("target_alignment_58")
    print("Target 58 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_58 to target_1")

# Load query system 58: 8qqy__1__1.A__1.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8qqy__1__1.A__1.B/system.cif", "query_58")
cmd.hide("everything", "query_58")
cmd.show("cartoon", "query_58 and polymer")
cmd.show("sticks", "query_58 and not polymer")
cmd.color("blue", "query_58 and polymer")
cmd.color("cyan", "query_58 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_58", "target_58", object="query_alignment_58")
    cmd.delete("query_alignment_58")
    print("Query 58 aligned to target_58 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_58 to target_58")

# Extract ligands from aligned full systems for pair 58 (excluding waters/ions)
cmd.create("target_ligand_58", "target_58 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_58")
cmd.show("sticks", "target_ligand_58")
cmd.color("orange", "target_ligand_58")
cmd.set("stick_radius", 0.3, "target_ligand_58")

cmd.create("query_ligand_58", "query_58 and not polymer")
cmd.hide("everything", "query_ligand_58")
cmd.show("sticks", "query_ligand_58")
cmd.color("cyan", "query_ligand_58")
cmd.set("stick_radius", 0.3, "query_ligand_58")

# Load target system 59: 6n4m__1__1.A_2.A__2.B_2.C
cmd.load("target_structures/6n4m_chains.pdb", "target_59")
cmd.hide("everything", "target_59")
cmd.show("cartoon", "target_59 and polymer")
cmd.show("sticks", "target_59 and not polymer")
cmd.color("red", "target_59 and polymer")
cmd.color("orange", "target_59 and not polymer")


# Align target_59 to target_1 as reference
try:
    alignment_result = cmd.align("target_59", "target_1", object="target_alignment_59")
    cmd.delete("target_alignment_59")
    print("Target 59 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_59 to target_1")

# Load query system 59: 7qqa__1__1.A_1.B__1.H_1.I
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7qqa__1__1.A_1.B__1.H_1.I/system.cif", "query_59")
cmd.hide("everything", "query_59")
cmd.show("cartoon", "query_59 and polymer")
cmd.show("sticks", "query_59 and not polymer")
cmd.color("blue", "query_59 and polymer")
cmd.color("cyan", "query_59 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_59", "target_59", object="query_alignment_59")
    cmd.delete("query_alignment_59")
    print("Query 59 aligned to target_59 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_59 to target_59")

# Extract ligands from aligned full systems for pair 59 (excluding waters/ions)
cmd.create("target_ligand_59", "target_59 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_59")
cmd.show("sticks", "target_ligand_59")
cmd.color("orange", "target_ligand_59")
cmd.set("stick_radius", 0.3, "target_ligand_59")

cmd.create("query_ligand_59", "query_59 and not polymer")
cmd.hide("everything", "query_ligand_59")
cmd.show("sticks", "query_ligand_59")
cmd.color("cyan", "query_ligand_59")
cmd.set("stick_radius", 0.3, "query_ligand_59")

# Load target system 60: 6n0p__1__1.A__1.C
cmd.load("target_structures/6n0p_chains.pdb", "target_60")
cmd.hide("everything", "target_60")
cmd.show("cartoon", "target_60 and polymer")
cmd.show("sticks", "target_60 and not polymer")
cmd.color("red", "target_60 and polymer")
cmd.color("orange", "target_60 and not polymer")


# Align target_60 to target_1 as reference
try:
    alignment_result = cmd.align("target_60", "target_1", object="target_alignment_60")
    cmd.delete("target_alignment_60")
    print("Target 60 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_60 to target_1")

# Load query system 60: 8qqg__1__1.A__1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8qqg__1__1.A__1.D/system.cif", "query_60")
cmd.hide("everything", "query_60")
cmd.show("cartoon", "query_60 and polymer")
cmd.show("sticks", "query_60 and not polymer")
cmd.color("blue", "query_60 and polymer")
cmd.color("cyan", "query_60 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_60", "target_60", object="query_alignment_60")
    cmd.delete("query_alignment_60")
    print("Query 60 aligned to target_60 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_60 to target_60")

# Extract ligands from aligned full systems for pair 60 (excluding waters/ions)
cmd.create("target_ligand_60", "target_60 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_60")
cmd.show("sticks", "target_ligand_60")
cmd.color("orange", "target_ligand_60")
cmd.set("stick_radius", 0.3, "target_ligand_60")

cmd.create("query_ligand_60", "query_60 and not polymer")
cmd.hide("everything", "query_ligand_60")
cmd.show("sticks", "query_ligand_60")
cmd.color("cyan", "query_ligand_60")
cmd.set("stick_radius", 0.3, "query_ligand_60")

# Load target system 61: 3obg__1__1.A__1.B
cmd.load("target_structures/3obg_chains.pdb", "target_61")
cmd.hide("everything", "target_61")
cmd.show("cartoon", "target_61 and polymer")
cmd.show("sticks", "target_61 and not polymer")
cmd.color("red", "target_61 and polymer")
cmd.color("orange", "target_61 and not polymer")


# Align target_61 to target_1 as reference
try:
    alignment_result = cmd.align("target_61", "target_1", object="target_alignment_61")
    cmd.delete("target_alignment_61")
    print("Target 61 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_61 to target_1")

# Load query system 61: 8acm__1__1.A__1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8acm__1__1.A__1.E/system.cif", "query_61")
cmd.hide("everything", "query_61")
cmd.show("cartoon", "query_61 and polymer")
cmd.show("sticks", "query_61 and not polymer")
cmd.color("blue", "query_61 and polymer")
cmd.color("cyan", "query_61 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_61", "target_61", object="query_alignment_61")
    cmd.delete("query_alignment_61")
    print("Query 61 aligned to target_61 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_61 to target_61")

# Extract ligands from aligned full systems for pair 61 (excluding waters/ions)
cmd.create("target_ligand_61", "target_61 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_61")
cmd.show("sticks", "target_ligand_61")
cmd.color("orange", "target_ligand_61")
cmd.set("stick_radius", 0.3, "target_ligand_61")

cmd.create("query_ligand_61", "query_61 and not polymer")
cmd.hide("everything", "query_ligand_61")
cmd.show("sticks", "query_ligand_61")
cmd.color("cyan", "query_ligand_61")
cmd.set("stick_radius", 0.3, "query_ligand_61")

# Load target system 62: 5x4k__1__1.A__1.B_1.C_1.E_1.F_1.G
cmd.load("target_structures/5x4k_chains.pdb", "target_62")
cmd.hide("everything", "target_62")
cmd.show("cartoon", "target_62 and polymer")
cmd.show("sticks", "target_62 and not polymer")
cmd.color("red", "target_62 and polymer")
cmd.color("orange", "target_62 and not polymer")


# Align target_62 to target_1 as reference
try:
    alignment_result = cmd.align("target_62", "target_1", object="target_alignment_62")
    cmd.delete("target_alignment_62")
    print("Target 62 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_62 to target_1")

# Load query system 62: 7yoq__1__1.B__1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7yoq__1__1.B__1.D/system.cif", "query_62")
cmd.hide("everything", "query_62")
cmd.show("cartoon", "query_62 and polymer")
cmd.show("sticks", "query_62 and not polymer")
cmd.color("blue", "query_62 and polymer")
cmd.color("cyan", "query_62 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_62", "target_62", object="query_alignment_62")
    cmd.delete("query_alignment_62")
    print("Query 62 aligned to target_62 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_62 to target_62")

# Extract ligands from aligned full systems for pair 62 (excluding waters/ions)
cmd.create("target_ligand_62", "target_62 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_62")
cmd.show("sticks", "target_ligand_62")
cmd.color("orange", "target_ligand_62")
cmd.set("stick_radius", 0.3, "target_ligand_62")

cmd.create("query_ligand_62", "query_62 and not polymer")
cmd.hide("everything", "query_ligand_62")
cmd.show("sticks", "query_ligand_62")
cmd.color("cyan", "query_ligand_62")
cmd.set("stick_radius", 0.3, "query_ligand_62")

# Load target system 63: 5h5h__1__1.A__1.B
cmd.load("target_structures/5h5h_chains.pdb", "target_63")
cmd.hide("everything", "target_63")
cmd.show("cartoon", "target_63 and polymer")
cmd.show("sticks", "target_63 and not polymer")
cmd.color("red", "target_63 and polymer")
cmd.color("orange", "target_63 and not polymer")


# Align target_63 to target_1 as reference
try:
    alignment_result = cmd.align("target_63", "target_1", object="target_alignment_63")
    cmd.delete("target_alignment_63")
    print("Target 63 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_63 to target_1")

# Load query system 63: 7yop__1__1.A_1.B__1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7yop__1__1.A_1.B__1.E/system.cif", "query_63")
cmd.hide("everything", "query_63")
cmd.show("cartoon", "query_63 and polymer")
cmd.show("sticks", "query_63 and not polymer")
cmd.color("blue", "query_63 and polymer")
cmd.color("cyan", "query_63 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_63", "target_63", object="query_alignment_63")
    cmd.delete("query_alignment_63")
    print("Query 63 aligned to target_63 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_63 to target_63")

# Extract ligands from aligned full systems for pair 63 (excluding waters/ions)
cmd.create("target_ligand_63", "target_63 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_63")
cmd.show("sticks", "target_ligand_63")
cmd.color("orange", "target_ligand_63")
cmd.set("stick_radius", 0.3, "target_ligand_63")

cmd.create("query_ligand_63", "query_63 and not polymer")
cmd.hide("everything", "query_ligand_63")
cmd.show("sticks", "query_ligand_63")
cmd.color("cyan", "query_ligand_63")
cmd.set("stick_radius", 0.3, "query_ligand_63")

# Load target system 64: 1cpo__1__1.A__1.B
cmd.load("target_structures/1cpo_chains.pdb", "target_64")
cmd.hide("everything", "target_64")
cmd.show("cartoon", "target_64 and polymer")
cmd.show("sticks", "target_64 and not polymer")
cmd.color("red", "target_64 and polymer")
cmd.color("orange", "target_64 and not polymer")


# Align target_64 to target_1 as reference
try:
    alignment_result = cmd.align("target_64", "target_1", object="target_alignment_64")
    cmd.delete("target_alignment_64")
    print("Target 64 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_64 to target_1")

# Load query system 64: 8iag__1__3.A__3.C_3.D_3.E_3.G
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8iag__1__3.A__3.C_3.D_3.E_3.G/system.cif", "query_64")
cmd.hide("everything", "query_64")
cmd.show("cartoon", "query_64 and polymer")
cmd.show("sticks", "query_64 and not polymer")
cmd.color("blue", "query_64 and polymer")
cmd.color("cyan", "query_64 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_64", "target_64", object="query_alignment_64")
    cmd.delete("query_alignment_64")
    print("Query 64 aligned to target_64 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_64 to target_64")

# Extract ligands from aligned full systems for pair 64 (excluding waters/ions)
cmd.create("target_ligand_64", "target_64 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_64")
cmd.show("sticks", "target_ligand_64")
cmd.color("orange", "target_ligand_64")
cmd.set("stick_radius", 0.3, "target_ligand_64")

cmd.create("query_ligand_64", "query_64 and not polymer")
cmd.hide("everything", "query_ligand_64")
cmd.show("sticks", "query_ligand_64")
cmd.color("cyan", "query_ligand_64")
cmd.set("stick_radius", 0.3, "query_ligand_64")

# Load target system 65: 7ot1__1__1.B__1.H_1.I
cmd.load("target_structures/7ot1_chains.pdb", "target_65")
cmd.hide("everything", "target_65")
cmd.show("cartoon", "target_65 and polymer")
cmd.show("sticks", "target_65 and not polymer")
cmd.color("red", "target_65 and polymer")
cmd.color("orange", "target_65 and not polymer")


# Align target_65 to target_1 as reference
try:
    alignment_result = cmd.align("target_65", "target_1", object="target_alignment_65")
    cmd.delete("target_alignment_65")
    print("Target 65 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_65 to target_1")

# Load query system 65: 7fak__1__1.A__1.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7fak__1__1.A__1.B/system.cif", "query_65")
cmd.hide("everything", "query_65")
cmd.show("cartoon", "query_65 and polymer")
cmd.show("sticks", "query_65 and not polymer")
cmd.color("blue", "query_65 and polymer")
cmd.color("cyan", "query_65 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_65", "target_65", object="query_alignment_65")
    cmd.delete("query_alignment_65")
    print("Query 65 aligned to target_65 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_65 to target_65")

# Extract ligands from aligned full systems for pair 65 (excluding waters/ions)
cmd.create("target_ligand_65", "target_65 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_65")
cmd.show("sticks", "target_ligand_65")
cmd.color("orange", "target_ligand_65")
cmd.set("stick_radius", 0.3, "target_ligand_65")

cmd.create("query_ligand_65", "query_65 and not polymer")
cmd.hide("everything", "query_ligand_65")
cmd.show("sticks", "query_ligand_65")
cmd.color("cyan", "query_ligand_65")
cmd.set("stick_radius", 0.3, "query_ligand_65")

# Load target system 66: 7ot1__1__1.B__1.H_1.I
cmd.load("target_structures/7ot1_chains.pdb", "target_66")
cmd.hide("everything", "target_66")
cmd.show("cartoon", "target_66 and polymer")
cmd.show("sticks", "target_66 and not polymer")
cmd.color("red", "target_66 and polymer")
cmd.color("orange", "target_66 and not polymer")


# Align target_66 to target_1 as reference
try:
    alignment_result = cmd.align("target_66", "target_1", object="target_alignment_66")
    cmd.delete("target_alignment_66")
    print("Target 66 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_66 to target_1")

# Load query system 66: 7fan__1__1.A__1.B_1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7fan__1__1.A__1.B_1.C/system.cif", "query_66")
cmd.hide("everything", "query_66")
cmd.show("cartoon", "query_66 and polymer")
cmd.show("sticks", "query_66 and not polymer")
cmd.color("blue", "query_66 and polymer")
cmd.color("cyan", "query_66 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_66", "target_66", object="query_alignment_66")
    cmd.delete("query_alignment_66")
    print("Query 66 aligned to target_66 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_66 to target_66")

# Extract ligands from aligned full systems for pair 66 (excluding waters/ions)
cmd.create("target_ligand_66", "target_66 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_66")
cmd.show("sticks", "target_ligand_66")
cmd.color("orange", "target_ligand_66")
cmd.set("stick_radius", 0.3, "target_ligand_66")

cmd.create("query_ligand_66", "query_66 and not polymer")
cmd.hide("everything", "query_ligand_66")
cmd.show("sticks", "query_ligand_66")
cmd.color("cyan", "query_ligand_66")
cmd.set("stick_radius", 0.3, "query_ligand_66")

# Load target system 67: 6arj__1__1.A_1.B__1.E_1.F_1.H_1.I
cmd.load("target_structures/6arj_chains.pdb", "target_67")
cmd.hide("everything", "target_67")
cmd.show("cartoon", "target_67 and polymer")
cmd.show("sticks", "target_67 and not polymer")
cmd.color("red", "target_67 and polymer")
cmd.color("orange", "target_67 and not polymer")


# Align target_67 to target_1 as reference
try:
    alignment_result = cmd.align("target_67", "target_1", object="target_alignment_67")
    cmd.delete("target_alignment_67")
    print("Target 67 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_67 to target_1")

# Load query system 67: 7fai__1__1.A__1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7fai__1__1.A__1.E/system.cif", "query_67")
cmd.hide("everything", "query_67")
cmd.show("cartoon", "query_67 and polymer")
cmd.show("sticks", "query_67 and not polymer")
cmd.color("blue", "query_67 and polymer")
cmd.color("cyan", "query_67 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_67", "target_67", object="query_alignment_67")
    cmd.delete("query_alignment_67")
    print("Query 67 aligned to target_67 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_67 to target_67")

# Extract ligands from aligned full systems for pair 67 (excluding waters/ions)
cmd.create("target_ligand_67", "target_67 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_67")
cmd.show("sticks", "target_ligand_67")
cmd.color("orange", "target_ligand_67")
cmd.set("stick_radius", 0.3, "target_ligand_67")

cmd.create("query_ligand_67", "query_67 and not polymer")
cmd.hide("everything", "query_ligand_67")
cmd.show("sticks", "query_ligand_67")
cmd.color("cyan", "query_ligand_67")
cmd.set("stick_radius", 0.3, "query_ligand_67")

# Load target system 68: 6arj__1__1.A_1.B__1.E_1.F_1.H_1.I
cmd.load("target_structures/6arj_chains.pdb", "target_68")
cmd.hide("everything", "target_68")
cmd.show("cartoon", "target_68 and polymer")
cmd.show("sticks", "target_68 and not polymer")
cmd.color("red", "target_68 and polymer")
cmd.color("orange", "target_68 and not polymer")


# Align target_68 to target_1 as reference
try:
    alignment_result = cmd.align("target_68", "target_1", object="target_alignment_68")
    cmd.delete("target_alignment_68")
    print("Target 68 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_68 to target_1")

# Load query system 68: 7faj__1__1.A__1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7faj__1__1.A__1.E/system.cif", "query_68")
cmd.hide("everything", "query_68")
cmd.show("cartoon", "query_68 and polymer")
cmd.show("sticks", "query_68 and not polymer")
cmd.color("blue", "query_68 and polymer")
cmd.color("cyan", "query_68 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_68", "target_68", object="query_alignment_68")
    cmd.delete("query_alignment_68")
    print("Query 68 aligned to target_68 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_68 to target_68")

# Extract ligands from aligned full systems for pair 68 (excluding waters/ions)
cmd.create("target_ligand_68", "target_68 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_68")
cmd.show("sticks", "target_ligand_68")
cmd.color("orange", "target_ligand_68")
cmd.set("stick_radius", 0.3, "target_ligand_68")

cmd.create("query_ligand_68", "query_68 and not polymer")
cmd.hide("everything", "query_ligand_68")
cmd.show("sticks", "query_ligand_68")
cmd.color("cyan", "query_ligand_68")
cmd.set("stick_radius", 0.3, "query_ligand_68")

# Load target system 69: 5zz2__1__1.A__1.B_1.C_1.D_1.E
cmd.load("target_structures/5zz2_chains.pdb", "target_69")
cmd.hide("everything", "target_69")
cmd.show("cartoon", "target_69 and polymer")
cmd.show("sticks", "target_69 and not polymer")
cmd.color("red", "target_69 and polymer")
cmd.color("orange", "target_69 and not polymer")


# Align target_69 to target_1 as reference
try:
    alignment_result = cmd.align("target_69", "target_1", object="target_alignment_69")
    cmd.delete("target_alignment_69")
    print("Target 69 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_69 to target_1")

# Load query system 69: 7faq__1__1.A__1.B_1.C_1.D_1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7faq__1__1.A__1.B_1.C_1.D_1.E/system.cif", "query_69")
cmd.hide("everything", "query_69")
cmd.show("cartoon", "query_69 and polymer")
cmd.show("sticks", "query_69 and not polymer")
cmd.color("blue", "query_69 and polymer")
cmd.color("cyan", "query_69 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_69", "target_69", object="query_alignment_69")
    cmd.delete("query_alignment_69")
    print("Query 69 aligned to target_69 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_69 to target_69")

# Extract ligands from aligned full systems for pair 69 (excluding waters/ions)
cmd.create("target_ligand_69", "target_69 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_69")
cmd.show("sticks", "target_ligand_69")
cmd.color("orange", "target_ligand_69")
cmd.set("stick_radius", 0.3, "target_ligand_69")

cmd.create("query_ligand_69", "query_69 and not polymer")
cmd.hide("everything", "query_ligand_69")
cmd.show("sticks", "query_ligand_69")
cmd.color("cyan", "query_ligand_69")
cmd.set("stick_radius", 0.3, "query_ligand_69")

# Load target system 70: 6f8w__1__1.B__1.H_1.I_1.K
cmd.load("target_structures/6f8w_chains.pdb", "target_70")
cmd.hide("everything", "target_70")
cmd.show("cartoon", "target_70 and polymer")
cmd.show("sticks", "target_70 and not polymer")
cmd.color("red", "target_70 and polymer")
cmd.color("orange", "target_70 and not polymer")


# Align target_70 to target_1 as reference
try:
    alignment_result = cmd.align("target_70", "target_1", object="target_alignment_70")
    cmd.delete("target_alignment_70")
    print("Target 70 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_70 to target_1")

# Load query system 70: 7far__1__1.A__1.B_1.C_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7far__1__1.A__1.B_1.C_1.D/system.cif", "query_70")
cmd.hide("everything", "query_70")
cmd.show("cartoon", "query_70 and polymer")
cmd.show("sticks", "query_70 and not polymer")
cmd.color("blue", "query_70 and polymer")
cmd.color("cyan", "query_70 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_70", "target_70", object="query_alignment_70")
    cmd.delete("query_alignment_70")
    print("Query 70 aligned to target_70 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_70 to target_70")

# Extract ligands from aligned full systems for pair 70 (excluding waters/ions)
cmd.create("target_ligand_70", "target_70 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_70")
cmd.show("sticks", "target_ligand_70")
cmd.color("orange", "target_ligand_70")
cmd.set("stick_radius", 0.3, "target_ligand_70")

cmd.create("query_ligand_70", "query_70 and not polymer")
cmd.hide("everything", "query_ligand_70")
cmd.show("sticks", "query_ligand_70")
cmd.color("cyan", "query_ligand_70")
cmd.set("stick_radius", 0.3, "query_ligand_70")

# Load target system 71: 2xzk__2__1.B__1.J
cmd.load("target_structures/2xzk_chains.pdb", "target_71")
cmd.hide("everything", "target_71")
cmd.show("cartoon", "target_71 and polymer")
cmd.show("sticks", "target_71 and not polymer")
cmd.color("red", "target_71 and polymer")
cmd.color("orange", "target_71 and not polymer")


# Align target_71 to target_1 as reference
try:
    alignment_result = cmd.align("target_71", "target_1", object="target_alignment_71")
    cmd.delete("target_alignment_71")
    print("Target 71 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_71 to target_1")

# Load query system 71: 7p1s__1__1.A__1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7p1s__1__1.A__1.E/system.cif", "query_71")
cmd.hide("everything", "query_71")
cmd.show("cartoon", "query_71 and polymer")
cmd.show("sticks", "query_71 and not polymer")
cmd.color("blue", "query_71 and polymer")
cmd.color("cyan", "query_71 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_71", "target_71", object="query_alignment_71")
    cmd.delete("query_alignment_71")
    print("Query 71 aligned to target_71 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_71 to target_71")

# Extract ligands from aligned full systems for pair 71 (excluding waters/ions)
cmd.create("target_ligand_71", "target_71 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_71")
cmd.show("sticks", "target_ligand_71")
cmd.color("orange", "target_ligand_71")
cmd.set("stick_radius", 0.3, "target_ligand_71")

cmd.create("query_ligand_71", "query_71 and not polymer")
cmd.hide("everything", "query_ligand_71")
cmd.show("sticks", "query_ligand_71")
cmd.color("cyan", "query_ligand_71")
cmd.set("stick_radius", 0.3, "query_ligand_71")

# Load target system 72: 1vcu__1__1.A__1.C_1.E
cmd.load("target_structures/1vcu_chains.pdb", "target_72")
cmd.hide("everything", "target_72")
cmd.show("cartoon", "target_72 and polymer")
cmd.show("sticks", "target_72 and not polymer")
cmd.color("red", "target_72 and polymer")
cmd.color("orange", "target_72 and not polymer")


# Align target_72 to target_1 as reference
try:
    alignment_result = cmd.align("target_72", "target_1", object="target_alignment_72")
    cmd.delete("target_alignment_72")
    print("Target 72 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_72 to target_1")

# Load query system 72: 7p1e__1__1.A__1.C_1.G
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7p1e__1__1.A__1.C_1.G/system.cif", "query_72")
cmd.hide("everything", "query_72")
cmd.show("cartoon", "query_72 and polymer")
cmd.show("sticks", "query_72 and not polymer")
cmd.color("blue", "query_72 and polymer")
cmd.color("cyan", "query_72 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_72", "target_72", object="query_alignment_72")
    cmd.delete("query_alignment_72")
    print("Query 72 aligned to target_72 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_72 to target_72")

# Extract ligands from aligned full systems for pair 72 (excluding waters/ions)
cmd.create("target_ligand_72", "target_72 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_72")
cmd.show("sticks", "target_ligand_72")
cmd.color("orange", "target_ligand_72")
cmd.set("stick_radius", 0.3, "target_ligand_72")

cmd.create("query_ligand_72", "query_72 and not polymer")
cmd.hide("everything", "query_ligand_72")
cmd.show("sticks", "query_ligand_72")
cmd.color("cyan", "query_ligand_72")
cmd.set("stick_radius", 0.3, "query_ligand_72")

# Load target system 73: 4bfq__1__1.C_1.D__1.K_1.L_1.M
cmd.load("target_structures/4bfq_chains.pdb", "target_73")
cmd.hide("everything", "target_73")
cmd.show("cartoon", "target_73 and polymer")
cmd.show("sticks", "target_73 and not polymer")
cmd.color("red", "target_73 and polymer")
cmd.color("orange", "target_73 and not polymer")


# Align target_73 to target_1 as reference
try:
    alignment_result = cmd.align("target_73", "target_1", object="target_alignment_73")
    cmd.delete("target_alignment_73")
    print("Target 73 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_73 to target_1")

# Load query system 73: 8p1e__1__1.D_1.E__1.P
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8p1e__1__1.D_1.E__1.P/system.cif", "query_73")
cmd.hide("everything", "query_73")
cmd.show("cartoon", "query_73 and polymer")
cmd.show("sticks", "query_73 and not polymer")
cmd.color("blue", "query_73 and polymer")
cmd.color("cyan", "query_73 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_73", "target_73", object="query_alignment_73")
    cmd.delete("query_alignment_73")
    print("Query 73 aligned to target_73 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_73 to target_73")

# Extract ligands from aligned full systems for pair 73 (excluding waters/ions)
cmd.create("target_ligand_73", "target_73 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_73")
cmd.show("sticks", "target_ligand_73")
cmd.color("orange", "target_ligand_73")
cmd.set("stick_radius", 0.3, "target_ligand_73")

cmd.create("query_ligand_73", "query_73 and not polymer")
cmd.hide("everything", "query_ligand_73")
cmd.show("sticks", "query_ligand_73")
cmd.color("cyan", "query_ligand_73")
cmd.set("stick_radius", 0.3, "query_ligand_73")

# Load target system 74: 5uqv__1__1.A__1.C
cmd.load("target_structures/5uqv_chains.pdb", "target_74")
cmd.hide("everything", "target_74")
cmd.show("cartoon", "target_74 and polymer")
cmd.show("sticks", "target_74 and not polymer")
cmd.color("red", "target_74 and polymer")
cmd.color("orange", "target_74 and not polymer")


# Align target_74 to target_1 as reference
try:
    alignment_result = cmd.align("target_74", "target_1", object="target_alignment_74")
    cmd.delete("target_alignment_74")
    print("Target 74 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_74 to target_1")

# Load query system 74: 8p1p__1__1.A__1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8p1p__1__1.A__1.E/system.cif", "query_74")
cmd.hide("everything", "query_74")
cmd.show("cartoon", "query_74 and polymer")
cmd.show("sticks", "query_74 and not polymer")
cmd.color("blue", "query_74 and polymer")
cmd.color("cyan", "query_74 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_74", "target_74", object="query_alignment_74")
    cmd.delete("query_alignment_74")
    print("Query 74 aligned to target_74 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_74 to target_74")

# Extract ligands from aligned full systems for pair 74 (excluding waters/ions)
cmd.create("target_ligand_74", "target_74 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_74")
cmd.show("sticks", "target_ligand_74")
cmd.color("orange", "target_ligand_74")
cmd.set("stick_radius", 0.3, "target_ligand_74")

cmd.create("query_ligand_74", "query_74 and not polymer")
cmd.hide("everything", "query_ligand_74")
cmd.show("sticks", "query_ligand_74")
cmd.color("cyan", "query_ligand_74")
cmd.set("stick_radius", 0.3, "query_ligand_74")

# Load target system 75: 1n1t__1__1.A__1.D
cmd.load("target_structures/1n1t_chains.pdb", "target_75")
cmd.hide("everything", "target_75")
cmd.show("cartoon", "target_75 and polymer")
cmd.show("sticks", "target_75 and not polymer")
cmd.color("red", "target_75 and polymer")
cmd.color("orange", "target_75 and not polymer")


# Align target_75 to target_1 as reference
try:
    alignment_result = cmd.align("target_75", "target_1", object="target_alignment_75")
    cmd.delete("target_alignment_75")
    print("Target 75 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_75 to target_1")

# Load query system 75: 7p1o__1__1.A__1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7p1o__1__1.A__1.D/system.cif", "query_75")
cmd.hide("everything", "query_75")
cmd.show("cartoon", "query_75 and polymer")
cmd.show("sticks", "query_75 and not polymer")
cmd.color("blue", "query_75 and polymer")
cmd.color("cyan", "query_75 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_75", "target_75", object="query_alignment_75")
    cmd.delete("query_alignment_75")
    print("Query 75 aligned to target_75 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_75 to target_75")

# Extract ligands from aligned full systems for pair 75 (excluding waters/ions)
cmd.create("target_ligand_75", "target_75 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_75")
cmd.show("sticks", "target_ligand_75")
cmd.color("orange", "target_ligand_75")
cmd.set("stick_radius", 0.3, "target_ligand_75")

cmd.create("query_ligand_75", "query_75 and not polymer")
cmd.hide("everything", "query_ligand_75")
cmd.show("sticks", "query_ligand_75")
cmd.color("cyan", "query_ligand_75")
cmd.set("stick_radius", 0.3, "query_ligand_75")

# Load target system 76: 1ms8__2__1.B__1.D
cmd.load("target_structures/1ms8_chains.pdb", "target_76")
cmd.hide("everything", "target_76")
cmd.show("cartoon", "target_76 and polymer")
cmd.show("sticks", "target_76 and not polymer")
cmd.color("red", "target_76 and polymer")
cmd.color("orange", "target_76 and not polymer")


# Align target_76 to target_1 as reference
try:
    alignment_result = cmd.align("target_76", "target_1", object="target_alignment_76")
    cmd.delete("target_alignment_76")
    print("Target 76 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_76 to target_1")

# Load query system 76: 7p1f__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7p1f__1__1.A__1.C/system.cif", "query_76")
cmd.hide("everything", "query_76")
cmd.show("cartoon", "query_76 and polymer")
cmd.show("sticks", "query_76 and not polymer")
cmd.color("blue", "query_76 and polymer")
cmd.color("cyan", "query_76 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_76", "target_76", object="query_alignment_76")
    cmd.delete("query_alignment_76")
    print("Query 76 aligned to target_76 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_76 to target_76")

# Extract ligands from aligned full systems for pair 76 (excluding waters/ions)
cmd.create("target_ligand_76", "target_76 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_76")
cmd.show("sticks", "target_ligand_76")
cmd.color("orange", "target_ligand_76")
cmd.set("stick_radius", 0.3, "target_ligand_76")

cmd.create("query_ligand_76", "query_76 and not polymer")
cmd.hide("everything", "query_ligand_76")
cmd.show("sticks", "query_ligand_76")
cmd.color("cyan", "query_ligand_76")
cmd.set("stick_radius", 0.3, "query_ligand_76")

# Load target system 77: 2xzi__2__1.B__1.I_1.N
cmd.load("target_structures/2xzi_chains.pdb", "target_77")
cmd.hide("everything", "target_77")
cmd.show("cartoon", "target_77 and polymer")
cmd.show("sticks", "target_77 and not polymer")
cmd.color("red", "target_77 and polymer")
cmd.color("orange", "target_77 and not polymer")


# Align target_77 to target_1 as reference
try:
    alignment_result = cmd.align("target_77", "target_1", object="target_alignment_77")
    cmd.delete("target_alignment_77")
    print("Target 77 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_77 to target_1")

# Load query system 77: 7p1u__1__1.A__1.C_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7p1u__1__1.A__1.C_1.D/system.cif", "query_77")
cmd.hide("everything", "query_77")
cmd.show("cartoon", "query_77 and polymer")
cmd.show("sticks", "query_77 and not polymer")
cmd.color("blue", "query_77 and polymer")
cmd.color("cyan", "query_77 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_77", "target_77", object="query_alignment_77")
    cmd.delete("query_alignment_77")
    print("Query 77 aligned to target_77 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_77 to target_77")

# Extract ligands from aligned full systems for pair 77 (excluding waters/ions)
cmd.create("target_ligand_77", "target_77 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_77")
cmd.show("sticks", "target_ligand_77")
cmd.color("orange", "target_ligand_77")
cmd.set("stick_radius", 0.3, "target_ligand_77")

cmd.create("query_ligand_77", "query_77 and not polymer")
cmd.hide("everything", "query_ligand_77")
cmd.show("sticks", "query_ligand_77")
cmd.color("cyan", "query_ligand_77")
cmd.set("stick_radius", 0.3, "query_ligand_77")

# Load target system 78: 6rg3__1__1.A__1.B_1.C_1.D
cmd.load("target_structures/6rg3_chains.pdb", "target_78")
cmd.hide("everything", "target_78")
cmd.show("cartoon", "target_78 and polymer")
cmd.show("sticks", "target_78 and not polymer")
cmd.color("red", "target_78 and polymer")
cmd.color("orange", "target_78 and not polymer")


# Align target_78 to target_1 as reference
try:
    alignment_result = cmd.align("target_78", "target_1", object="target_alignment_78")
    cmd.delete("target_alignment_78")
    print("Target 78 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_78 to target_1")

# Load query system 78: 7p1a__1__1.A__1.B_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7p1a__1__1.A__1.B_1.D/system.cif", "query_78")
cmd.hide("everything", "query_78")
cmd.show("cartoon", "query_78 and polymer")
cmd.show("sticks", "query_78 and not polymer")
cmd.color("blue", "query_78 and polymer")
cmd.color("cyan", "query_78 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_78", "target_78", object="query_alignment_78")
    cmd.delete("query_alignment_78")
    print("Query 78 aligned to target_78 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_78 to target_78")

# Extract ligands from aligned full systems for pair 78 (excluding waters/ions)
cmd.create("target_ligand_78", "target_78 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_78")
cmd.show("sticks", "target_ligand_78")
cmd.color("orange", "target_ligand_78")
cmd.set("stick_radius", 0.3, "target_ligand_78")

cmd.create("query_ligand_78", "query_78 and not polymer")
cmd.hide("everything", "query_ligand_78")
cmd.show("sticks", "query_ligand_78")
cmd.color("cyan", "query_ligand_78")
cmd.set("stick_radius", 0.3, "query_ligand_78")

# Load target system 79: 4yq5__1__1.A_2.A__1.B
cmd.load("target_structures/4yq5_chains.pdb", "target_79")
cmd.hide("everything", "target_79")
cmd.show("cartoon", "target_79 and polymer")
cmd.show("sticks", "target_79 and not polymer")
cmd.color("red", "target_79 and polymer")
cmd.color("orange", "target_79 and not polymer")


# Align target_79 to target_1 as reference
try:
    alignment_result = cmd.align("target_79", "target_1", object="target_alignment_79")
    cmd.delete("target_alignment_79")
    print("Target 79 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_79 to target_1")

# Load query system 79: 8apt__1__1.A_2.A__1.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8apt__1__1.A_2.A__1.B/system.cif", "query_79")
cmd.hide("everything", "query_79")
cmd.show("cartoon", "query_79 and polymer")
cmd.show("sticks", "query_79 and not polymer")
cmd.color("blue", "query_79 and polymer")
cmd.color("cyan", "query_79 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_79", "target_79", object="query_alignment_79")
    cmd.delete("query_alignment_79")
    print("Query 79 aligned to target_79 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_79 to target_79")

# Extract ligands from aligned full systems for pair 79 (excluding waters/ions)
cmd.create("target_ligand_79", "target_79 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_79")
cmd.show("sticks", "target_ligand_79")
cmd.color("orange", "target_ligand_79")
cmd.set("stick_radius", 0.3, "target_ligand_79")

cmd.create("query_ligand_79", "query_79 and not polymer")
cmd.hide("everything", "query_ligand_79")
cmd.show("sticks", "query_ligand_79")
cmd.color("cyan", "query_ligand_79")
cmd.set("stick_radius", 0.3, "query_ligand_79")

# Load target system 80: 5zhm__1__1.A_1.B__1.C
cmd.load("target_structures/5zhm_chains.pdb", "target_80")
cmd.hide("everything", "target_80")
cmd.show("cartoon", "target_80 and polymer")
cmd.show("sticks", "target_80 and not polymer")
cmd.color("red", "target_80 and polymer")
cmd.color("orange", "target_80 and not polymer")


# Align target_80 to target_1 as reference
try:
    alignment_result = cmd.align("target_80", "target_1", object="target_alignment_80")
    cmd.delete("target_alignment_80")
    print("Target 80 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_80 to target_1")

# Load query system 80: 8apw__1__1.A_2.A__2.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8apw__1__1.A_2.A__2.C/system.cif", "query_80")
cmd.hide("everything", "query_80")
cmd.show("cartoon", "query_80 and polymer")
cmd.show("sticks", "query_80 and not polymer")
cmd.color("blue", "query_80 and polymer")
cmd.color("cyan", "query_80 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_80", "target_80", object="query_alignment_80")
    cmd.delete("query_alignment_80")
    print("Query 80 aligned to target_80 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_80 to target_80")

# Extract ligands from aligned full systems for pair 80 (excluding waters/ions)
cmd.create("target_ligand_80", "target_80 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_80")
cmd.show("sticks", "target_ligand_80")
cmd.color("orange", "target_ligand_80")
cmd.set("stick_radius", 0.3, "target_ligand_80")

cmd.create("query_ligand_80", "query_80 and not polymer")
cmd.hide("everything", "query_ligand_80")
cmd.show("sticks", "query_ligand_80")
cmd.color("cyan", "query_ligand_80")
cmd.set("stick_radius", 0.3, "query_ligand_80")

# Load target system 81: 4yq5__1__1.A_2.A__1.B
cmd.load("target_structures/4yq5_chains.pdb", "target_81")
cmd.hide("everything", "target_81")
cmd.show("cartoon", "target_81 and polymer")
cmd.show("sticks", "target_81 and not polymer")
cmd.color("red", "target_81 and polymer")
cmd.color("orange", "target_81 and not polymer")


# Align target_81 to target_1 as reference
try:
    alignment_result = cmd.align("target_81", "target_1", object="target_alignment_81")
    cmd.delete("target_alignment_81")
    print("Target 81 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_81 to target_1")

# Load query system 81: 8apu__1__1.A_2.A__1.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8apu__1__1.A_2.A__1.B/system.cif", "query_81")
cmd.hide("everything", "query_81")
cmd.show("cartoon", "query_81 and polymer")
cmd.show("sticks", "query_81 and not polymer")
cmd.color("blue", "query_81 and polymer")
cmd.color("cyan", "query_81 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_81", "target_81", object="query_alignment_81")
    cmd.delete("query_alignment_81")
    print("Query 81 aligned to target_81 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_81 to target_81")

# Extract ligands from aligned full systems for pair 81 (excluding waters/ions)
cmd.create("target_ligand_81", "target_81 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_81")
cmd.show("sticks", "target_ligand_81")
cmd.color("orange", "target_ligand_81")
cmd.set("stick_radius", 0.3, "target_ligand_81")

cmd.create("query_ligand_81", "query_81 and not polymer")
cmd.hide("everything", "query_ligand_81")
cmd.show("sticks", "query_ligand_81")
cmd.color("cyan", "query_ligand_81")
cmd.set("stick_radius", 0.3, "query_ligand_81")

# Load target system 82: 6o88__2__1.A__1.B_1.C
cmd.load("target_structures/6o88_chains.pdb", "target_82")
cmd.hide("everything", "target_82")
cmd.show("cartoon", "target_82 and polymer")
cmd.show("sticks", "target_82 and not polymer")
cmd.color("red", "target_82 and polymer")
cmd.color("orange", "target_82 and not polymer")


# Align target_82 to target_1 as reference
try:
    alignment_result = cmd.align("target_82", "target_1", object="target_alignment_82")
    cmd.delete("target_alignment_82")
    print("Target 82 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_82 to target_1")

# Load query system 82: 8inv__1__1.A__1.B_1.C_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8inv__1__1.A__1.B_1.C_1.D/system.cif", "query_82")
cmd.hide("everything", "query_82")
cmd.show("cartoon", "query_82 and polymer")
cmd.show("sticks", "query_82 and not polymer")
cmd.color("blue", "query_82 and polymer")
cmd.color("cyan", "query_82 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_82", "target_82", object="query_alignment_82")
    cmd.delete("query_alignment_82")
    print("Query 82 aligned to target_82 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_82 to target_82")

# Extract ligands from aligned full systems for pair 82 (excluding waters/ions)
cmd.create("target_ligand_82", "target_82 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_82")
cmd.show("sticks", "target_ligand_82")
cmd.color("orange", "target_ligand_82")
cmd.set("stick_radius", 0.3, "target_ligand_82")

cmd.create("query_ligand_82", "query_82 and not polymer")
cmd.hide("everything", "query_ligand_82")
cmd.show("sticks", "query_ligand_82")
cmd.color("cyan", "query_ligand_82")
cmd.set("stick_radius", 0.3, "query_ligand_82")

# Load target system 83: 6o88__2__2.A__2.B_2.C
cmd.load("target_structures/6o88_chains.pdb", "target_83")
cmd.hide("everything", "target_83")
cmd.show("cartoon", "target_83 and polymer")
cmd.show("sticks", "target_83 and not polymer")
cmd.color("red", "target_83 and polymer")
cmd.color("orange", "target_83 and not polymer")


# Align target_83 to target_1 as reference
try:
    alignment_result = cmd.align("target_83", "target_1", object="target_alignment_83")
    cmd.delete("target_alignment_83")
    print("Target 83 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_83 to target_1")

# Load query system 83: 8ino__1__1.A__1.B_1.C_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8ino__1__1.A__1.B_1.C_1.D/system.cif", "query_83")
cmd.hide("everything", "query_83")
cmd.show("cartoon", "query_83 and polymer")
cmd.show("sticks", "query_83 and not polymer")
cmd.color("blue", "query_83 and polymer")
cmd.color("cyan", "query_83 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_83", "target_83", object="query_alignment_83")
    cmd.delete("query_alignment_83")
    print("Query 83 aligned to target_83 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_83 to target_83")

# Extract ligands from aligned full systems for pair 83 (excluding waters/ions)
cmd.create("target_ligand_83", "target_83 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_83")
cmd.show("sticks", "target_ligand_83")
cmd.color("orange", "target_ligand_83")
cmd.set("stick_radius", 0.3, "target_ligand_83")

cmd.create("query_ligand_83", "query_83 and not polymer")
cmd.hide("everything", "query_ligand_83")
cmd.show("sticks", "query_ligand_83")
cmd.color("cyan", "query_ligand_83")
cmd.set("stick_radius", 0.3, "query_ligand_83")

# Load target system 84: 6o88__2__1.A__1.B_1.C
cmd.load("target_structures/6o88_chains.pdb", "target_84")
cmd.hide("everything", "target_84")
cmd.show("cartoon", "target_84 and polymer")
cmd.show("sticks", "target_84 and not polymer")
cmd.color("red", "target_84 and polymer")
cmd.color("orange", "target_84 and not polymer")


# Align target_84 to target_1 as reference
try:
    alignment_result = cmd.align("target_84", "target_1", object="target_alignment_84")
    cmd.delete("target_alignment_84")
    print("Target 84 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_84 to target_1")

# Load query system 84: 8ind__1__1.A__1.B_1.C_1.D
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8ind__1__1.A__1.B_1.C_1.D/system.cif", "query_84")
cmd.hide("everything", "query_84")
cmd.show("cartoon", "query_84 and polymer")
cmd.show("sticks", "query_84 and not polymer")
cmd.color("blue", "query_84 and polymer")
cmd.color("cyan", "query_84 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_84", "target_84", object="query_alignment_84")
    cmd.delete("query_alignment_84")
    print("Query 84 aligned to target_84 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_84 to target_84")

# Extract ligands from aligned full systems for pair 84 (excluding waters/ions)
cmd.create("target_ligand_84", "target_84 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_84")
cmd.show("sticks", "target_ligand_84")
cmd.color("orange", "target_ligand_84")
cmd.set("stick_radius", 0.3, "target_ligand_84")

cmd.create("query_ligand_84", "query_84 and not polymer")
cmd.hide("everything", "query_ligand_84")
cmd.show("sticks", "query_ligand_84")
cmd.color("cyan", "query_ligand_84")
cmd.set("stick_radius", 0.3, "query_ligand_84")

# Load target system 85: 6o88__2__2.A__2.B_2.C
cmd.load("target_structures/6o88_chains.pdb", "target_85")
cmd.hide("everything", "target_85")
cmd.show("cartoon", "target_85 and polymer")
cmd.show("sticks", "target_85 and not polymer")
cmd.color("red", "target_85 and polymer")
cmd.color("orange", "target_85 and not polymer")


# Align target_85 to target_1 as reference
try:
    alignment_result = cmd.align("target_85", "target_1", object="target_alignment_85")
    cmd.delete("target_alignment_85")
    print("Target 85 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_85 to target_1")

# Load query system 85: 8in7__1__1.A__1.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8in7__1__1.A__1.B/system.cif", "query_85")
cmd.hide("everything", "query_85")
cmd.show("cartoon", "query_85 and polymer")
cmd.show("sticks", "query_85 and not polymer")
cmd.color("blue", "query_85 and polymer")
cmd.color("cyan", "query_85 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_85", "target_85", object="query_alignment_85")
    cmd.delete("query_alignment_85")
    print("Query 85 aligned to target_85 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_85 to target_85")

# Extract ligands from aligned full systems for pair 85 (excluding waters/ions)
cmd.create("target_ligand_85", "target_85 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_85")
cmd.show("sticks", "target_ligand_85")
cmd.color("orange", "target_ligand_85")
cmd.set("stick_radius", 0.3, "target_ligand_85")

cmd.create("query_ligand_85", "query_85 and not polymer")
cmd.hide("everything", "query_ligand_85")
cmd.show("sticks", "query_ligand_85")
cmd.color("cyan", "query_ligand_85")
cmd.set("stick_radius", 0.3, "query_ligand_85")

# Load target system 86: 6o88__2__1.A__1.B_1.C
cmd.load("target_structures/6o88_chains.pdb", "target_86")
cmd.hide("everything", "target_86")
cmd.show("cartoon", "target_86 and polymer")
cmd.show("sticks", "target_86 and not polymer")
cmd.color("red", "target_86 and polymer")
cmd.color("orange", "target_86 and not polymer")


# Align target_86 to target_1 as reference
try:
    alignment_result = cmd.align("target_86", "target_1", object="target_alignment_86")
    cmd.delete("target_alignment_86")
    print("Target 86 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_86 to target_1")

# Load query system 86: 8ina__1__1.A__1.B_1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8ina__1__1.A__1.B_1.C/system.cif", "query_86")
cmd.hide("everything", "query_86")
cmd.show("cartoon", "query_86 and polymer")
cmd.show("sticks", "query_86 and not polymer")
cmd.color("blue", "query_86 and polymer")
cmd.color("cyan", "query_86 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_86", "target_86", object="query_alignment_86")
    cmd.delete("query_alignment_86")
    print("Query 86 aligned to target_86 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_86 to target_86")

# Extract ligands from aligned full systems for pair 86 (excluding waters/ions)
cmd.create("target_ligand_86", "target_86 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_86")
cmd.show("sticks", "target_ligand_86")
cmd.color("orange", "target_ligand_86")
cmd.set("stick_radius", 0.3, "target_ligand_86")

cmd.create("query_ligand_86", "query_86 and not polymer")
cmd.hide("everything", "query_ligand_86")
cmd.show("sticks", "query_ligand_86")
cmd.color("cyan", "query_ligand_86")
cmd.set("stick_radius", 0.3, "query_ligand_86")

# Load target system 87: 6c76__1__1.A__1.C_1.D
cmd.load("target_structures/6c76_chains.pdb", "target_87")
cmd.hide("everything", "target_87")
cmd.show("cartoon", "target_87 and polymer")
cmd.show("sticks", "target_87 and not polymer")
cmd.color("red", "target_87 and polymer")
cmd.color("orange", "target_87 and not polymer")


# Align target_87 to target_1 as reference
try:
    alignment_result = cmd.align("target_87", "target_1", object="target_alignment_87")
    cmd.delete("target_alignment_87")
    print("Target 87 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_87 to target_1")

# Load query system 87: 7qls__1__1.A__1.C_1.D_1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7qls__1__1.A__1.C_1.D_1.E/system.cif", "query_87")
cmd.hide("everything", "query_87")
cmd.show("cartoon", "query_87 and polymer")
cmd.show("sticks", "query_87 and not polymer")
cmd.color("blue", "query_87 and polymer")
cmd.color("cyan", "query_87 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_87", "target_87", object="query_alignment_87")
    cmd.delete("query_alignment_87")
    print("Query 87 aligned to target_87 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_87 to target_87")

# Extract ligands from aligned full systems for pair 87 (excluding waters/ions)
cmd.create("target_ligand_87", "target_87 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_87")
cmd.show("sticks", "target_ligand_87")
cmd.color("orange", "target_ligand_87")
cmd.set("stick_radius", 0.3, "target_ligand_87")

cmd.create("query_ligand_87", "query_87 and not polymer")
cmd.hide("everything", "query_ligand_87")
cmd.show("sticks", "query_ligand_87")
cmd.color("cyan", "query_ligand_87")
cmd.set("stick_radius", 0.3, "query_ligand_87")

# Load target system 88: 7b30__1__1.A__1.B
cmd.load("target_structures/7b30_chains.pdb", "target_88")
cmd.hide("everything", "target_88")
cmd.show("cartoon", "target_88 and polymer")
cmd.show("sticks", "target_88 and not polymer")
cmd.color("red", "target_88 and polymer")
cmd.color("orange", "target_88 and not polymer")


# Align target_88 to target_1 as reference
try:
    alignment_result = cmd.align("target_88", "target_1", object="target_alignment_88")
    cmd.delete("target_alignment_88")
    print("Target 88 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_88 to target_1")

# Load query system 88: 8qlr__1__1.B__1.F
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8qlr__1__1.B__1.F/system.cif", "query_88")
cmd.hide("everything", "query_88")
cmd.show("cartoon", "query_88 and polymer")
cmd.show("sticks", "query_88 and not polymer")
cmd.color("blue", "query_88 and polymer")
cmd.color("cyan", "query_88 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_88", "target_88", object="query_alignment_88")
    cmd.delete("query_alignment_88")
    print("Query 88 aligned to target_88 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_88 to target_88")

# Extract ligands from aligned full systems for pair 88 (excluding waters/ions)
cmd.create("target_ligand_88", "target_88 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_88")
cmd.show("sticks", "target_ligand_88")
cmd.color("orange", "target_ligand_88")
cmd.set("stick_radius", 0.3, "target_ligand_88")

cmd.create("query_ligand_88", "query_88 and not polymer")
cmd.hide("everything", "query_ligand_88")
cmd.show("sticks", "query_ligand_88")
cmd.color("cyan", "query_ligand_88")
cmd.set("stick_radius", 0.3, "query_ligand_88")

# Load target system 89: 1cgk__1__1.A_2.A__1.B
cmd.load("target_structures/1cgk_chains.pdb", "target_89")
cmd.hide("everything", "target_89")
cmd.show("cartoon", "target_89 and polymer")
cmd.show("sticks", "target_89 and not polymer")
cmd.color("red", "target_89 and polymer")
cmd.color("orange", "target_89 and not polymer")


# Align target_89 to target_1 as reference
try:
    alignment_result = cmd.align("target_89", "target_1", object="target_alignment_89")
    cmd.delete("target_alignment_89")
    print("Target 89 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_89 to target_1")

# Load query system 89: 7yja__1__1.A_1.B__1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7yja__1__1.A_1.B__1.E/system.cif", "query_89")
cmd.hide("everything", "query_89")
cmd.show("cartoon", "query_89 and polymer")
cmd.show("sticks", "query_89 and not polymer")
cmd.color("blue", "query_89 and polymer")
cmd.color("cyan", "query_89 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_89", "target_89", object="query_alignment_89")
    cmd.delete("query_alignment_89")
    print("Query 89 aligned to target_89 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_89 to target_89")

# Extract ligands from aligned full systems for pair 89 (excluding waters/ions)
cmd.create("target_ligand_89", "target_89 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_89")
cmd.show("sticks", "target_ligand_89")
cmd.color("orange", "target_ligand_89")
cmd.set("stick_radius", 0.3, "target_ligand_89")

cmd.create("query_ligand_89", "query_89 and not polymer")
cmd.hide("everything", "query_ligand_89")
cmd.show("sticks", "query_ligand_89")
cmd.color("cyan", "query_ligand_89")
cmd.set("stick_radius", 0.3, "query_ligand_89")

# Load target system 90: 1cgk__1__1.A_2.A__2.B
cmd.load("target_structures/1cgk_chains.pdb", "target_90")
cmd.hide("everything", "target_90")
cmd.show("cartoon", "target_90 and polymer")
cmd.show("sticks", "target_90 and not polymer")
cmd.color("red", "target_90 and polymer")
cmd.color("orange", "target_90 and not polymer")


# Align target_90 to target_1 as reference
try:
    alignment_result = cmd.align("target_90", "target_1", object="target_alignment_90")
    cmd.delete("target_alignment_90")
    print("Target 90 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_90 to target_1")

# Load query system 90: 7yj9__1__1.A_2.A__2.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7yj9__1__1.A_2.A__2.B/system.cif", "query_90")
cmd.hide("everything", "query_90")
cmd.show("cartoon", "query_90 and polymer")
cmd.show("sticks", "query_90 and not polymer")
cmd.color("blue", "query_90 and polymer")
cmd.color("cyan", "query_90 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_90", "target_90", object="query_alignment_90")
    cmd.delete("query_alignment_90")
    print("Query 90 aligned to target_90 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_90 to target_90")

# Extract ligands from aligned full systems for pair 90 (excluding waters/ions)
cmd.create("target_ligand_90", "target_90 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_90")
cmd.show("sticks", "target_ligand_90")
cmd.color("orange", "target_ligand_90")
cmd.set("stick_radius", 0.3, "target_ligand_90")

cmd.create("query_ligand_90", "query_90 and not polymer")
cmd.hide("everything", "query_ligand_90")
cmd.show("sticks", "query_ligand_90")
cmd.color("cyan", "query_ligand_90")
cmd.set("stick_radius", 0.3, "query_ligand_90")

# Load target system 91: 1cgk__1__1.A_2.A__2.B
cmd.load("target_structures/1cgk_chains.pdb", "target_91")
cmd.hide("everything", "target_91")
cmd.show("cartoon", "target_91 and polymer")
cmd.show("sticks", "target_91 and not polymer")
cmd.color("red", "target_91 and polymer")
cmd.color("orange", "target_91 and not polymer")


# Align target_91 to target_1 as reference
try:
    alignment_result = cmd.align("target_91", "target_1", object="target_alignment_91")
    cmd.delete("target_alignment_91")
    print("Target 91 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_91 to target_1")

# Load query system 91: 7yjb__1__1.A_2.A__2.B
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7yjb__1__1.A_2.A__2.B/system.cif", "query_91")
cmd.hide("everything", "query_91")
cmd.show("cartoon", "query_91 and polymer")
cmd.show("sticks", "query_91 and not polymer")
cmd.color("blue", "query_91 and polymer")
cmd.color("cyan", "query_91 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_91", "target_91", object="query_alignment_91")
    cmd.delete("query_alignment_91")
    print("Query 91 aligned to target_91 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_91 to target_91")

# Extract ligands from aligned full systems for pair 91 (excluding waters/ions)
cmd.create("target_ligand_91", "target_91 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_91")
cmd.show("sticks", "target_ligand_91")
cmd.color("orange", "target_ligand_91")
cmd.set("stick_radius", 0.3, "target_ligand_91")

cmd.create("query_ligand_91", "query_91 and not polymer")
cmd.hide("everything", "query_ligand_91")
cmd.show("sticks", "query_ligand_91")
cmd.color("cyan", "query_ligand_91")
cmd.set("stick_radius", 0.3, "query_ligand_91")

# Load target system 92: 5v41__1__1.A__1.C
cmd.load("target_structures/5v41_chains.pdb", "target_92")
cmd.hide("everything", "target_92")
cmd.show("cartoon", "target_92 and polymer")
cmd.show("sticks", "target_92 and not polymer")
cmd.color("red", "target_92 and polymer")
cmd.color("orange", "target_92 and not polymer")


# Align target_92 to target_1 as reference
try:
    alignment_result = cmd.align("target_92", "target_1", object="target_alignment_92")
    cmd.delete("target_alignment_92")
    print("Target 92 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_92 to target_1")

# Load query system 92: 7vjt__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7vjt__1__1.A__1.C/system.cif", "query_92")
cmd.hide("everything", "query_92")
cmd.show("cartoon", "query_92 and polymer")
cmd.show("sticks", "query_92 and not polymer")
cmd.color("blue", "query_92 and polymer")
cmd.color("cyan", "query_92 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_92", "target_92", object="query_alignment_92")
    cmd.delete("query_alignment_92")
    print("Query 92 aligned to target_92 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_92 to target_92")

# Extract ligands from aligned full systems for pair 92 (excluding waters/ions)
cmd.create("target_ligand_92", "target_92 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_92")
cmd.show("sticks", "target_ligand_92")
cmd.color("orange", "target_ligand_92")
cmd.set("stick_radius", 0.3, "target_ligand_92")

cmd.create("query_ligand_92", "query_92 and not polymer")
cmd.hide("everything", "query_ligand_92")
cmd.show("sticks", "query_ligand_92")
cmd.color("cyan", "query_ligand_92")
cmd.set("stick_radius", 0.3, "query_ligand_92")

# Load target system 93: 6mrv__1__1.B__1.D
cmd.load("target_structures/6mrv_chains.pdb", "target_93")
cmd.hide("everything", "target_93")
cmd.show("cartoon", "target_93 and polymer")
cmd.show("sticks", "target_93 and not polymer")
cmd.color("red", "target_93 and polymer")
cmd.color("orange", "target_93 and not polymer")


# Align target_93 to target_1 as reference
try:
    alignment_result = cmd.align("target_93", "target_1", object="target_alignment_93")
    cmd.delete("target_alignment_93")
    print("Target 93 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_93 to target_1")

# Load query system 93: 7qy9__1__1.A__1.C
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7qy9__1__1.A__1.C/system.cif", "query_93")
cmd.hide("everything", "query_93")
cmd.show("cartoon", "query_93 and polymer")
cmd.show("sticks", "query_93 and not polymer")
cmd.color("blue", "query_93 and polymer")
cmd.color("cyan", "query_93 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_93", "target_93", object="query_alignment_93")
    cmd.delete("query_alignment_93")
    print("Query 93 aligned to target_93 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_93 to target_93")

# Extract ligands from aligned full systems for pair 93 (excluding waters/ions)
cmd.create("target_ligand_93", "target_93 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_93")
cmd.show("sticks", "target_ligand_93")
cmd.color("orange", "target_ligand_93")
cmd.set("stick_radius", 0.3, "target_ligand_93")

cmd.create("query_ligand_93", "query_93 and not polymer")
cmd.hide("everything", "query_ligand_93")
cmd.show("sticks", "query_ligand_93")
cmd.color("cyan", "query_ligand_93")
cmd.set("stick_radius", 0.3, "query_ligand_93")

# Load target system 94: 5j8d__1__1.A_1.B__1.G_1.H
cmd.load("target_structures/5j8d_chains.pdb", "target_94")
cmd.hide("everything", "target_94")
cmd.show("cartoon", "target_94 and polymer")
cmd.show("sticks", "target_94 and not polymer")
cmd.color("red", "target_94 and polymer")
cmd.color("orange", "target_94 and not polymer")


# Align target_94 to target_1 as reference
try:
    alignment_result = cmd.align("target_94", "target_1", object="target_alignment_94")
    cmd.delete("target_alignment_94")
    print("Target 94 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_94 to target_1")

# Load query system 94: 8qyg__1__1.A_1.B__1.C_1.L
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8qyg__1__1.A_1.B__1.C_1.L/system.cif", "query_94")
cmd.hide("everything", "query_94")
cmd.show("cartoon", "query_94 and polymer")
cmd.show("sticks", "query_94 and not polymer")
cmd.color("blue", "query_94 and polymer")
cmd.color("cyan", "query_94 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_94", "target_94", object="query_alignment_94")
    cmd.delete("query_alignment_94")
    print("Query 94 aligned to target_94 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_94 to target_94")

# Extract ligands from aligned full systems for pair 94 (excluding waters/ions)
cmd.create("target_ligand_94", "target_94 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_94")
cmd.show("sticks", "target_ligand_94")
cmd.color("orange", "target_ligand_94")
cmd.set("stick_radius", 0.3, "target_ligand_94")

cmd.create("query_ligand_94", "query_94 and not polymer")
cmd.hide("everything", "query_ligand_94")
cmd.show("sticks", "query_ligand_94")
cmd.color("cyan", "query_ligand_94")
cmd.set("stick_radius", 0.3, "query_ligand_94")

# Load target system 95: 5n69__1__1.A__1.E_1.F_1.G
cmd.load("target_structures/5n69_chains.pdb", "target_95")
cmd.hide("everything", "target_95")
cmd.show("cartoon", "target_95 and polymer")
cmd.show("sticks", "target_95 and not polymer")
cmd.color("red", "target_95 and polymer")
cmd.color("orange", "target_95 and not polymer")


# Align target_95 to target_1 as reference
try:
    alignment_result = cmd.align("target_95", "target_1", object="target_alignment_95")
    cmd.delete("target_alignment_95")
    print("Target 95 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_95 to target_1")

# Load query system 95: 8qyr__1__1.A__1.G_1.H_1.I
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8qyr__1__1.A__1.G_1.H_1.I/system.cif", "query_95")
cmd.hide("everything", "query_95")
cmd.show("cartoon", "query_95 and polymer")
cmd.show("sticks", "query_95 and not polymer")
cmd.color("blue", "query_95 and polymer")
cmd.color("cyan", "query_95 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_95", "target_95", object="query_alignment_95")
    cmd.delete("query_alignment_95")
    print("Query 95 aligned to target_95 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_95 to target_95")

# Extract ligands from aligned full systems for pair 95 (excluding waters/ions)
cmd.create("target_ligand_95", "target_95 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_95")
cmd.show("sticks", "target_ligand_95")
cmd.color("orange", "target_ligand_95")
cmd.set("stick_radius", 0.3, "target_ligand_95")

cmd.create("query_ligand_95", "query_95 and not polymer")
cmd.hide("everything", "query_ligand_95")
cmd.show("sticks", "query_ligand_95")
cmd.color("cyan", "query_ligand_95")
cmd.set("stick_radius", 0.3, "query_ligand_95")

# Load target system 96: 5n69__1__1.B__1.Y
cmd.load("target_structures/5n69_chains.pdb", "target_96")
cmd.hide("everything", "target_96")
cmd.show("cartoon", "target_96 and polymer")
cmd.show("sticks", "target_96 and not polymer")
cmd.color("red", "target_96 and polymer")
cmd.color("orange", "target_96 and not polymer")


# Align target_96 to target_1 as reference
try:
    alignment_result = cmd.align("target_96", "target_1", object="target_alignment_96")
    cmd.delete("target_alignment_96")
    print("Target 96 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_96 to target_1")

# Load query system 96: 8qyu__1__1.A__1.K_1.L
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8qyu__1__1.A__1.K_1.L/system.cif", "query_96")
cmd.hide("everything", "query_96")
cmd.show("cartoon", "query_96 and polymer")
cmd.show("sticks", "query_96 and not polymer")
cmd.color("blue", "query_96 and polymer")
cmd.color("cyan", "query_96 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_96", "target_96", object="query_alignment_96")
    cmd.delete("query_alignment_96")
    print("Query 96 aligned to target_96 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_96 to target_96")

# Extract ligands from aligned full systems for pair 96 (excluding waters/ions)
cmd.create("target_ligand_96", "target_96 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_96")
cmd.show("sticks", "target_ligand_96")
cmd.color("orange", "target_ligand_96")
cmd.set("stick_radius", 0.3, "target_ligand_96")

cmd.create("query_ligand_96", "query_96 and not polymer")
cmd.hide("everything", "query_ligand_96")
cmd.show("sticks", "query_ligand_96")
cmd.color("cyan", "query_ligand_96")
cmd.set("stick_radius", 0.3, "query_ligand_96")

# Load target system 97: 2xuk__2__1.B__1.D
cmd.load("target_structures/2xuk_chains.pdb", "target_97")
cmd.hide("everything", "target_97")
cmd.show("cartoon", "target_97 and polymer")
cmd.show("sticks", "target_97 and not polymer")
cmd.color("red", "target_97 and polymer")
cmd.color("orange", "target_97 and not polymer")


# Align target_97 to target_1 as reference
try:
    alignment_result = cmd.align("target_97", "target_1", object="target_alignment_97")
    cmd.delete("target_alignment_97")
    print("Target 97 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_97 to target_1")

# Load query system 97: 7qyn__1__1.B__1.O
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/7qyn__1__1.B__1.O/system.cif", "query_97")
cmd.hide("everything", "query_97")
cmd.show("cartoon", "query_97 and polymer")
cmd.show("sticks", "query_97 and not polymer")
cmd.color("blue", "query_97 and polymer")
cmd.color("cyan", "query_97 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_97", "target_97", object="query_alignment_97")
    cmd.delete("query_alignment_97")
    print("Query 97 aligned to target_97 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_97 to target_97")

# Extract ligands from aligned full systems for pair 97 (excluding waters/ions)
cmd.create("target_ligand_97", "target_97 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_97")
cmd.show("sticks", "target_ligand_97")
cmd.color("orange", "target_ligand_97")
cmd.set("stick_radius", 0.3, "target_ligand_97")

cmd.create("query_ligand_97", "query_97 and not polymer")
cmd.hide("everything", "query_ligand_97")
cmd.show("sticks", "query_ligand_97")
cmd.color("cyan", "query_ligand_97")
cmd.set("stick_radius", 0.3, "query_ligand_97")

# Load target system 98: 5n69__1__1.B__1.Y
cmd.load("target_structures/5n69_chains.pdb", "target_98")
cmd.hide("everything", "target_98")
cmd.show("cartoon", "target_98 and polymer")
cmd.show("sticks", "target_98 and not polymer")
cmd.color("red", "target_98 and polymer")
cmd.color("orange", "target_98 and not polymer")


# Align target_98 to target_1 as reference
try:
    alignment_result = cmd.align("target_98", "target_1", object="target_alignment_98")
    cmd.delete("target_alignment_98")
    print("Target 98 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_98 to target_1")

# Load query system 98: 8qyq__1__1.A__1.H
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8qyq__1__1.A__1.H/system.cif", "query_98")
cmd.hide("everything", "query_98")
cmd.show("cartoon", "query_98 and polymer")
cmd.show("sticks", "query_98 and not polymer")
cmd.color("blue", "query_98 and polymer")
cmd.color("cyan", "query_98 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_98", "target_98", object="query_alignment_98")
    cmd.delete("query_alignment_98")
    print("Query 98 aligned to target_98 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_98 to target_98")

# Extract ligands from aligned full systems for pair 98 (excluding waters/ions)
cmd.create("target_ligand_98", "target_98 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_98")
cmd.show("sticks", "target_ligand_98")
cmd.color("orange", "target_ligand_98")
cmd.set("stick_radius", 0.3, "target_ligand_98")

cmd.create("query_ligand_98", "query_98 and not polymer")
cmd.hide("everything", "query_ligand_98")
cmd.show("sticks", "query_ligand_98")
cmd.color("cyan", "query_ligand_98")
cmd.set("stick_radius", 0.3, "query_ligand_98")

# Load target system 99: 1nrg__1__1.A_2.A__1.C_1.D
cmd.load("target_structures/1nrg_chains.pdb", "target_99")
cmd.hide("everything", "target_99")
cmd.show("cartoon", "target_99 and polymer")
cmd.show("sticks", "target_99 and not polymer")
cmd.color("red", "target_99 and polymer")
cmd.color("orange", "target_99 and not polymer")


# Align target_99 to target_1 as reference
try:
    alignment_result = cmd.align("target_99", "target_1", object="target_alignment_99")
    cmd.delete("target_alignment_99")
    print("Target 99 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_99 to target_1")

# Load query system 99: 8qyw__1__1.A_2.A__1.C_1.E
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8qyw__1__1.A_2.A__1.C_1.E/system.cif", "query_99")
cmd.hide("everything", "query_99")
cmd.show("cartoon", "query_99 and polymer")
cmd.show("sticks", "query_99 and not polymer")
cmd.color("blue", "query_99 and polymer")
cmd.color("cyan", "query_99 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_99", "target_99", object="query_alignment_99")
    cmd.delete("query_alignment_99")
    print("Query 99 aligned to target_99 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_99 to target_99")

# Extract ligands from aligned full systems for pair 99 (excluding waters/ions)
cmd.create("target_ligand_99", "target_99 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_99")
cmd.show("sticks", "target_ligand_99")
cmd.color("orange", "target_ligand_99")
cmd.set("stick_radius", 0.3, "target_ligand_99")

cmd.create("query_ligand_99", "query_99 and not polymer")
cmd.hide("everything", "query_ligand_99")
cmd.show("sticks", "query_ligand_99")
cmd.color("cyan", "query_ligand_99")
cmd.set("stick_radius", 0.3, "query_ligand_99")

# Load target system 100: 6xvg__2__1.B__1.L_1.O
cmd.load("target_structures/6xvg_chains.pdb", "target_100")
cmd.hide("everything", "target_100")
cmd.show("cartoon", "target_100 and polymer")
cmd.show("sticks", "target_100 and not polymer")
cmd.color("red", "target_100 and polymer")
cmd.color("orange", "target_100 and not polymer")


# Align target_100 to target_1 as reference
try:
    alignment_result = cmd.align("target_100", "target_1", object="target_alignment_100")
    cmd.delete("target_alignment_100")
    print("Target 100 aligned to target_1 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align target_100 to target_1")

# Load query system 100: 8akg__1__1.A__1.F_1.O
cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8akg__1__1.A__1.F_1.O/system.cif", "query_100")
cmd.hide("everything", "query_100")
cmd.show("cartoon", "query_100 and polymer")
cmd.show("sticks", "query_100 and not polymer")
cmd.color("blue", "query_100 and polymer")
cmd.color("cyan", "query_100 and not polymer")

# Align query to its corresponding target
try:
    alignment_result = cmd.align("query_100", "target_100", object="query_alignment_100")
    cmd.delete("query_alignment_100")
    print("Query 100 aligned to target_100 (RMSD: " + str(round(alignment_result[0], 2)) + ")")
except:
    print("Failed to align query_100 to target_100")

# Extract ligands from aligned full systems for pair 100 (excluding waters/ions)
cmd.create("target_ligand_100", "target_100 and not polymer and not resn HOH and not resn WAT and not resn SO4 and not resn PO4 and not resn CL and not resn NA and not resn MG and not resn CA and not resn ZN and not resn FE and not resn K")
cmd.hide("everything", "target_ligand_100")
cmd.show("sticks", "target_ligand_100")
cmd.color("orange", "target_ligand_100")
cmd.set("stick_radius", 0.3, "target_ligand_100")

cmd.create("query_ligand_100", "query_100 and not polymer")
cmd.hide("everything", "query_ligand_100")
cmd.show("sticks", "query_ligand_100")
cmd.color("cyan", "query_ligand_100")
cmd.set("stick_radius", 0.3, "query_ligand_100")

# Final view setup
cmd.orient()
cmd.zoom("all", 0)
cmd.bg_color("white")

# Save session
cmd.save("alignment_session.pse")
print("PyMOL session saved to alignment_session.pse")
