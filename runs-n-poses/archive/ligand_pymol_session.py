
import pymol
from pymol import cmd

# Initialize PyMOL
cmd.reinitialize()
cmd.bg_color("white")

# Load target ligands first (for alignment reference)

# Load target ligand 1: 4er1__1__1.A__1.B
cmd.load("ligands/targets/4er1_0ZP.sdf", "target_ligand_1")
cmd.hide("everything", "target_ligand_1")
cmd.show("sticks", "target_ligand_1")
cmd.color("red", "target_ligand_1")
cmd.set("stick_radius", 0.3, "target_ligand_1")


# Load target ligand 2: 2zjm__1__1.A__1.B
cmd.load("ligands/targets/2zjm_F1M.sdf", "target_ligand_2")
cmd.hide("everything", "target_ligand_2")
cmd.show("sticks", "target_ligand_2")
cmd.color("red", "target_ligand_2")
cmd.set("stick_radius", 0.3, "target_ligand_2")


# Load target ligand 3: 5m0e__1__1.A__1.D_1.T_1.U_1.V
cmd.load("ligands/targets/5m0e_SCN.sdf", "target_ligand_3")
cmd.hide("everything", "target_ligand_3")
cmd.show("sticks", "target_ligand_3")
cmd.color("red", "target_ligand_3")
cmd.set("stick_radius", 0.3, "target_ligand_3")


# Load target ligand 4: 3t6i__1__1.A__1.B_1.C_1.D
cmd.load("ligands/targets/3t6i_Z82.sdf", "target_ligand_4")
cmd.hide("everything", "target_ligand_4")
cmd.show("sticks", "target_ligand_4")
cmd.color("red", "target_ligand_4")
cmd.set("stick_radius", 0.3, "target_ligand_4")


# Load target ligand 5: 5ue4__3__2.B__2.O
cmd.load("ligands/targets/5ue4_5XQ.sdf", "target_ligand_5")
cmd.hide("everything", "target_ligand_5")
cmd.show("sticks", "target_ligand_5")
cmd.color("red", "target_ligand_5")
cmd.set("stick_radius", 0.3, "target_ligand_5")


# Load target ligand 6: 5qar__3__1.C__1.H
cmd.load("ligands/targets/5qar_KCX.sdf", "target_ligand_6")
cmd.hide("everything", "target_ligand_6")
cmd.show("sticks", "target_ligand_6")
cmd.color("red", "target_ligand_6")
cmd.set("stick_radius", 0.3, "target_ligand_6")


# Load target ligand 7: 1d0c__1__1.A_1.B__1.I_1.Q
cmd.load("ligands/targets/1d0c_CAD.sdf", "target_ligand_7")
cmd.hide("everything", "target_ligand_7")
cmd.show("sticks", "target_ligand_7")
cmd.color("red", "target_ligand_7")
cmd.set("stick_radius", 0.3, "target_ligand_7")


# Load target ligand 8: 1d0c__1__1.A_1.B__1.I_1.Q
cmd.load("ligands/targets/1d0c_CAD.sdf", "target_ligand_8")
cmd.hide("everything", "target_ligand_8")
cmd.show("sticks", "target_ligand_8")
cmd.color("red", "target_ligand_8")
cmd.set("stick_radius", 0.3, "target_ligand_8")


# Load target ligand 9: 1d0c__1__1.A_1.B__1.I_1.Q
cmd.load("ligands/targets/1d0c_CAD.sdf", "target_ligand_9")
cmd.hide("everything", "target_ligand_9")
cmd.show("sticks", "target_ligand_9")
cmd.color("red", "target_ligand_9")
cmd.set("stick_radius", 0.3, "target_ligand_9")


# Load target ligand 10: 1dkf__1__1.B__1.D
cmd.load("ligands/targets/1dkf_BMS.sdf", "target_ligand_10")
cmd.hide("everything", "target_ligand_10")
cmd.show("sticks", "target_ligand_10")
cmd.color("red", "target_ligand_10")
cmd.set("stick_radius", 0.3, "target_ligand_10")


# Align all target ligands to target_ligand_1 as reference

try:
    cmd.align("target_ligand_2", "target_ligand_1", object="target_align_2")
    print("Aligned target_ligand_2 to target_ligand_1")
except:
    print("Failed to align target_ligand_2")

try:
    cmd.align("target_ligand_3", "target_ligand_1", object="target_align_3")
    print("Aligned target_ligand_3 to target_ligand_1")
except:
    print("Failed to align target_ligand_3")

try:
    cmd.align("target_ligand_4", "target_ligand_1", object="target_align_4")
    print("Aligned target_ligand_4 to target_ligand_1")
except:
    print("Failed to align target_ligand_4")

try:
    cmd.align("target_ligand_5", "target_ligand_1", object="target_align_5")
    print("Aligned target_ligand_5 to target_ligand_1")
except:
    print("Failed to align target_ligand_5")

try:
    cmd.align("target_ligand_6", "target_ligand_1", object="target_align_6")
    print("Aligned target_ligand_6 to target_ligand_1")
except:
    print("Failed to align target_ligand_6")

try:
    cmd.align("target_ligand_7", "target_ligand_1", object="target_align_7")
    print("Aligned target_ligand_7 to target_ligand_1")
except:
    print("Failed to align target_ligand_7")

try:
    cmd.align("target_ligand_8", "target_ligand_1", object="target_align_8")
    print("Aligned target_ligand_8 to target_ligand_1")
except:
    print("Failed to align target_ligand_8")

try:
    cmd.align("target_ligand_9", "target_ligand_1", object="target_align_9")
    print("Aligned target_ligand_9 to target_ligand_1")
except:
    print("Failed to align target_ligand_9")

try:
    cmd.align("target_ligand_10", "target_ligand_1", object="target_align_10")
    print("Aligned target_ligand_10 to target_ligand_1")
except:
    print("Failed to align target_ligand_10")

# Load query ligand 1: 8c70__1__1.A__1.B
cmd.load("ligands/queries/8c70__1__1.A__1.B.sdf", "query_ligand_1")
cmd.hide("everything", "query_ligand_1")
cmd.show("sticks", "query_ligand_1")
cmd.color("blue", "query_ligand_1")
cmd.set("stick_radius", 0.3, "query_ligand_1")

# Align query to its target
try:
    cmd.align("query_ligand_1", "target_ligand_1", object="query_align_1")
    print("Aligned query_ligand_1 to target_ligand_1")
except:
    print("Failed to align query_ligand_1")

# Load query ligand 2: 8c74__1__1.A__1.C
cmd.load("ligands/queries/8c74__1__1.A__1.C.sdf", "query_ligand_2")
cmd.hide("everything", "query_ligand_2")
cmd.show("sticks", "query_ligand_2")
cmd.color("blue", "query_ligand_2")
cmd.set("stick_radius", 0.3, "query_ligand_2")

# Align query to its target
try:
    cmd.align("query_ligand_2", "target_ligand_2", object="query_align_2")
    print("Aligned query_ligand_2 to target_ligand_2")
except:
    print("Failed to align query_ligand_2")

# Load query ligand 3: 8c7r__1__1.A__1.C_1.D
cmd.load("ligands/queries/8c7r__1__1.A__1.C_1.D.sdf", "query_ligand_3")
cmd.hide("everything", "query_ligand_3")
cmd.show("sticks", "query_ligand_3")
cmd.color("blue", "query_ligand_3")
cmd.set("stick_radius", 0.3, "query_ligand_3")

# Align query to its target
try:
    cmd.align("query_ligand_3", "target_ligand_3", object="query_align_3")
    print("Aligned query_ligand_3 to target_ligand_3")
except:
    print("Failed to align query_ligand_3")

# Load query ligand 4: 8c71__1__1.A__1.C
cmd.load("ligands/queries/8c71__1__1.A__1.C.sdf", "query_ligand_4")
cmd.hide("everything", "query_ligand_4")
cmd.show("sticks", "query_ligand_4")
cmd.color("blue", "query_ligand_4")
cmd.set("stick_radius", 0.3, "query_ligand_4")

# Align query to its target
try:
    cmd.align("query_ligand_4", "target_ligand_4", object="query_align_4")
    print("Aligned query_ligand_4 to target_ligand_4")
except:
    print("Failed to align query_ligand_4")

# Load query ligand 5: 8k5y__1__1.A__1.H
cmd.load("ligands/queries/8k5y__1__1.A__1.H.sdf", "query_ligand_5")
cmd.hide("everything", "query_ligand_5")
cmd.show("sticks", "query_ligand_5")
cmd.color("blue", "query_ligand_5")
cmd.set("stick_radius", 0.3, "query_ligand_5")

# Align query to its target
try:
    cmd.align("query_ligand_5", "target_ligand_5", object="query_align_5")
    print("Aligned query_ligand_5 to target_ligand_5")
except:
    print("Failed to align query_ligand_5")

# Load query ligand 6: 7k5v__1__1.A__1.C
cmd.load("ligands/queries/7k5v__1__1.A__1.C.sdf", "query_ligand_6")
cmd.hide("everything", "query_ligand_6")
cmd.show("sticks", "query_ligand_6")
cmd.color("blue", "query_ligand_6")
cmd.set("stick_radius", 0.3, "query_ligand_6")

# Align query to its target
try:
    cmd.align("query_ligand_6", "target_ligand_6", object="query_align_6")
    print("Aligned query_ligand_6 to target_ligand_6")
except:
    print("Failed to align query_ligand_6")

# Load query ligand 7: 7s3y__1__1.A_1.B__1.C_1.D_1.E_1.F_1.G
cmd.load("ligands/queries/7s3y__1__1.A_1.B__1.C_1.D_1.E_1.F_1.G.sdf", "query_ligand_7")
cmd.hide("everything", "query_ligand_7")
cmd.show("sticks", "query_ligand_7")
cmd.color("blue", "query_ligand_7")
cmd.set("stick_radius", 0.3, "query_ligand_7")

# Align query to its target
try:
    cmd.align("query_ligand_7", "target_ligand_7", object="query_align_7")
    print("Aligned query_ligand_7 to target_ligand_7")
except:
    print("Failed to align query_ligand_7")

# Load query ligand 8: 7s3z__1__1.A_1.B__1.H_1.I_1.J
cmd.load("ligands/queries/7s3z__1__1.A_1.B__1.H_1.I_1.J.sdf", "query_ligand_8")
cmd.hide("everything", "query_ligand_8")
cmd.show("sticks", "query_ligand_8")
cmd.color("blue", "query_ligand_8")
cmd.set("stick_radius", 0.3, "query_ligand_8")

# Align query to its target
try:
    cmd.align("query_ligand_8", "target_ligand_8", object="query_align_8")
    print("Aligned query_ligand_8 to target_ligand_8")
except:
    print("Failed to align query_ligand_8")

# Load query ligand 9: 7s3x__1__1.A_1.B__1.C_1.D_1.E_1.F
cmd.load("ligands/queries/7s3x__1__1.A_1.B__1.C_1.D_1.E_1.F.sdf", "query_ligand_9")
cmd.hide("everything", "query_ligand_9")
cmd.show("sticks", "query_ligand_9")
cmd.color("blue", "query_ligand_9")
cmd.set("stick_radius", 0.3, "query_ligand_9")

# Align query to its target
try:
    cmd.align("query_ligand_9", "target_ligand_9", object="query_align_9")
    print("Aligned query_ligand_9 to target_ligand_9")
except:
    print("Failed to align query_ligand_9")

# Load query ligand 10: 7qaa__1__1.B__1.D
cmd.load("ligands/queries/7qaa__1__1.B__1.D.sdf", "query_ligand_10")
cmd.hide("everything", "query_ligand_10")
cmd.show("sticks", "query_ligand_10")
cmd.color("blue", "query_ligand_10")
cmd.set("stick_radius", 0.3, "query_ligand_10")

# Align query to its target
try:
    cmd.align("query_ligand_10", "target_ligand_10", object="query_align_10")
    print("Aligned query_ligand_10 to target_ligand_10")
except:
    print("Failed to align query_ligand_10")

# Clean up alignment objects
for obj in cmd.get_object_list():
    if obj.startswith(("target_align_", "query_align_")):
        cmd.delete(obj)

# Set up the view
cmd.orient("all")
cmd.zoom("all", 0)
cmd.set("stick_radius", 0.3)

# Add labels for clarity

cmd.label("target_ligand_1 and name CA", "T1")
cmd.label("query_ligand_1 and name CA", "Q1")

cmd.label("target_ligand_2 and name CA", "T2")
cmd.label("query_ligand_2 and name CA", "Q2")

cmd.label("target_ligand_3 and name CA", "T3")
cmd.label("query_ligand_3 and name CA", "Q3")

cmd.label("target_ligand_4 and name CA", "T4")
cmd.label("query_ligand_4 and name CA", "Q4")

cmd.label("target_ligand_5 and name CA", "T5")
cmd.label("query_ligand_5 and name CA", "Q5")

cmd.label("target_ligand_6 and name CA", "T6")
cmd.label("query_ligand_6 and name CA", "Q6")

cmd.label("target_ligand_7 and name CA", "T7")
cmd.label("query_ligand_7 and name CA", "Q7")

cmd.label("target_ligand_8 and name CA", "T8")
cmd.label("query_ligand_8 and name CA", "Q8")

cmd.label("target_ligand_9 and name CA", "T9")
cmd.label("query_ligand_9 and name CA", "Q9")

cmd.label("target_ligand_10 and name CA", "T10")
cmd.label("query_ligand_10 and name CA", "Q10")

# Save session
cmd.save("ligand_comparison_session.pse")
print("PyMOL ligand session saved to ligand_comparison_session.pse")
