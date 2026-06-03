#!/usr/bin/env python3
"""
Export protein binding-site PDBs for the pair viewer.
For each pair, saves query + target protein (10Å around ligand) as PDB files.
Runs through PyMOL to reuse the same alignment as the Tversky computation.
"""
import os, sys, json, time, logging
import pandas as pd

logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s',
                    handlers=[logging.StreamHandler(sys.stderr)])
log = logging.getLogger()

RPW_DIR = "/Users/rafalwiewiora/repos/runs-n-poses_RPW"
PDB_CACHE = f"{RPW_DIR}/pdb_cache"
VIEWER_DIR = f"{RPW_DIR}/pair_viewer"
STRUCTS_DIR = f"{VIEWER_DIR}/structures"
PAIRS_JSON = f"{VIEWER_DIR}/pairs.json"

def parse_system_id(sys_id):
    parts = sys_id.split('__')
    pdb_id = parts[0].lower()
    assembly = int(parts[1])
    protein_chains = [x.split('.')[-1] for x in parts[2].split('_')]
    ligand_chains = [x.split('.')[-1] for x in parts[3].split('_')]
    return pdb_id, assembly, protein_chains, ligand_chains


def main():
    with open(PAIRS_JSON) as f:
        pairs = json.load(f)
    log.info(f"Processing {len(pairs)} pairs for protein export")

    import pymol
    pymol.finish_launching(['pymol', '-cq'])
    from pymol import cmd
    cmd.feedback('disable', 'all', 'actions')
    cmd.feedback('disable', 'all', 'results')
    cmd.set('cif_use_auth', 0)

    n_ok, n_fail = 0, 0
    t0 = time.time()

    for i, p in enumerate(pairs):
        if i % 200 == 0 and i > 0:
            elapsed = time.time() - t0
            rate = i / elapsed
            log.info(f"  {i}/{len(pairs)} ({n_ok} ok, {n_fail} fail, {rate:.0f}/s)")

        idx = p['idx']
        q_prot_out = f"{STRUCTS_DIR}/pair_{idx}_query_prot.pdb"
        t_prot_out = f"{STRUCTS_DIR}/pair_{idx}_target_prot.pdb"

        # Skip if already done
        if (os.path.exists(q_prot_out) and os.path.getsize(q_prot_out) > 200 and
            os.path.exists(t_prot_out) and os.path.getsize(t_prot_out) > 200):
            n_ok += 1
            continue

        try:
            q_pdb, q_asm, q_pchains, q_lchains = parse_system_id(p['query'])
            t_pdb, t_asm, t_pchains, t_lchains = parse_system_id(p['target'])

            q_file = f"{PDB_CACHE}/{q_pdb}_assembly{q_asm}.cif"
            t_file = f"{PDB_CACHE}/{t_pdb}_assembly{t_asm}.cif"
            if not os.path.exists(q_file) or not os.path.exists(t_file):
                n_fail += 1
                continue

            cmd.delete('all')
            cmd.load(q_file, 'query')
            cmd.load(t_file, 'target')

            # Build selections
            q_prot = ' or '.join(f'chain {c}' for c in q_pchains)
            t_prot = ' or '.join(f'chain {c}' for c in t_pchains)
            q_lig = ' or '.join(f'chain {c}' for c in q_lchains)
            t_lig = ' or '.join(f'chain {c}' for c in t_lchains)

            # Align target onto query (same as Tversky computation)
            try:
                cmd.align(
                    f'target and ({t_prot}) and name CA',
                    f'query and ({q_prot}) and name CA',
                )
            except Exception:
                try:
                    cmd.cealign(f'query and ({q_prot})', f'target and ({t_prot})')
                except Exception:
                    n_fail += 1
                    continue

            # Select binding site: protein within 10A of ligand
            cmd.select('q_lig_sel', f'query and ({q_lig}) and not resn HOH')
            cmd.select('t_lig_sel', f'target and ({t_lig}) and not resn HOH')

            cmd.select('q_site', f'query and ({q_prot}) and polymer.protein and '
                                 f'byres (query and ({q_prot}) within 10 of q_lig_sel)')
            cmd.select('t_site', f'target and ({t_prot}) and polymer.protein and '
                                 f'byres (target and ({t_prot}) within 10 of t_lig_sel)')

            q_pdb_str = cmd.get_pdbstr('q_site')
            t_pdb_str = cmd.get_pdbstr('t_site')

            if q_pdb_str.strip() and t_pdb_str.strip():
                with open(q_prot_out, 'w') as f:
                    f.write(q_pdb_str)
                with open(t_prot_out, 'w') as f:
                    f.write(t_pdb_str)
                n_ok += 1
            else:
                n_fail += 1

        except Exception as e:
            n_fail += 1
            if n_fail <= 10:
                log.warning(f"  Error pair {idx}: {e}")

    elapsed = time.time() - t0
    log.info(f"Done in {elapsed:.0f}s: {n_ok} ok, {n_fail} fail")


if __name__ == '__main__':
    main()
