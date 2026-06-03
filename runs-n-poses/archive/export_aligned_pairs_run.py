from pymol import cmd
import json, os

RPW = "/Users/rafalwiewiora/repos/runs-n-poses_RPW"
GT = "/Users/rafalwiewiora/Downloads/ground_truth"
OUT = RPW + "/web_viewer/structures"
EXCLUDE = "resn HOH+WAT+SO4+PO4+CL+NA+MG+CA+ZN+FE+K+GOL+EDO+DMS+ACE+NME+NH2"

with open(RPW + "/web_viewer/pairs.json") as f:
    pairs = json.load(f)

cmd.reinitialize()

for p in pairs:
    idx = p["idx"]
    qsys = p["query"]
    tsys = p["target"]
    tpdb = tsys.split("__")[0].lower()

    target_pdb = RPW + "/target_structures/" + tpdb + "_chains.pdb"
    if not os.path.exists(target_pdb):
        target_pdb = RPW + "/target_structures/" + tpdb + ".pdb"
    query_cif = GT + "/" + qsys + "/system.cif"

    if not os.path.exists(target_pdb) or not os.path.exists(query_cif):
        print("SKIP pair " + str(idx) + ": missing files")
        continue

    cmd.load(target_pdb, "tgt")
    cmd.load(query_cif, "qry")
    cmd.align("qry", "tgt")

    cmd.save(OUT + "/pair_" + str(idx) + "_target_prot.pdb", "tgt and polymer")
    cmd.save(OUT + "/pair_" + str(idx) + "_target_lig.pdb", "tgt and hetatm and not (" + EXCLUDE + ")")
    cmd.save(OUT + "/pair_" + str(idx) + "_query_prot.pdb", "qry and polymer")
    cmd.save(OUT + "/pair_" + str(idx) + "_query_lig.pdb", "qry and hetatm and not (" + EXCLUDE + ")")

    print("Pair " + str(idx) + " done")
    cmd.delete("all")

print("ALL DONE")
