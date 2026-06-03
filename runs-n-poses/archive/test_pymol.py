#!/usr/bin/env python3

import pymol
from pymol import cmd

# Initialize PyMOL
cmd.reinitialize()

# Try to load one structure
try:
    cmd.load("/Users/rafalwiewiora/Downloads/ground_truth/8c70__1__1.A__1.B/system.cif", "test_query")
    print("Loaded query successfully")
    cmd.show("cartoon", "test_query")
    cmd.color("blue", "test_query")
except Exception as e:
    print(f"Error loading query: {e}")

# Try to load target
try:
    cmd.load("target_structures/4er1_chains.pdb", "test_target")
    print("Loaded target successfully")
    cmd.show("cartoon", "test_target")
    cmd.color("red", "test_target")
except Exception as e:
    print(f"Error loading target: {e}")

# Try alignment
try:
    cmd.align("test_target and polymer", "test_query and polymer", object="test_alignment")
    print("Alignment successful")
except Exception as e:
    print(f"Error in alignment: {e}")

# Save session
try:
    cmd.save("test_session.pse")
    print("Session saved successfully")
except Exception as e:
    print(f"Error saving session: {e}")
