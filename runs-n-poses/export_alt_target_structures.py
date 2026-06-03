#!/usr/bin/env python3
"""
Export alternative target structures (protein binding-site + ligand) for pairs
where the best Tversky alternative target is better than the paper's assignment.

For each improved pair, aligns the alt target protein onto the query protein
and extracts the binding-site protein and ligand as PDB files.

Output files: pair_{si}_alt_target_prot.pdb, pair_{si}_alt_target_lig.pdb
"""
import os, sys, json, time, logging
import numpy as np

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


def expand_chains(cmd, obj, chains):
    all_chains = cmd.get_chains(obj)
    expanded = set()
    for c in chains:
        for ac in all_chains:
            if ac == c or ac.startswith(c + '-'):
                expanded.add(ac)
    return list(expanded)


def chain_sel(chains):
    parts = []
    for c in chains:
        if '-' in c or len(c) > 1:
            parts.append(f'chain "{c}"')
        else:
            parts.append(f'chain {c}')
    return ' or '.join(parts) if parts else 'none'


def try_align(cmd, mobile_sel, target_sel):
    try:
        cmd.align(mobile_sel, target_sel)
        return True
    except Exception:
        pass
    try:
        cmd.cealign(target_sel.replace(' and name CA', ''),
                     mobile_sel.replace(' and name CA', ''))
        return True
    except Exception:
        return False


def main():
    with open(PAIRS_JSON) as f:
        pairs = json.load(f)

    improved = [p for p in pairs if p.get('alt_improved') and p.get('best_alt_target')]
    log.info(f"Exporting alt target structures for {len(improved)} improved pairs")

    import pymol
    pymol.finish_launching(['pymol', '-cq'])
    from pymol import cmd
    cmd.feedback('disable', 'all', 'actions')
    cmd.feedback('disable', 'all', 'results')
    cmd.set('cif_use_auth', 0)

    n_ok, n_fail, n_skip = 0, 0, 0
    t0 = time.time()

    for i, p in enumerate(improved):
        if i % 200 == 0 and i > 0:
            elapsed = time.time() - t0
            rate = i / elapsed
            log.info(f"  {i}/{len(improved)} ({n_ok} ok, {n_fail} fail, "
                     f"{n_skip} skip, {rate:.0f}/s)")

        si = p.get('structure_idx', p['idx'])
        prefix = f"{STRUCTS_DIR}/pair_{si}_"

        # Skip if already exported
        files = [prefix + 'alt_target_prot.pdb', prefix + 'alt_target_lig.pdb']
        if all(os.path.exists(f) and os.path.getsize(f) > 50 for f in files):
            n_skip += 1
            continue

        try:
            q_pdb, q_asm, q_pchains, q_lchains = parse_system_id(p['query'])
            t_pdb, t_asm, t_pchains, t_lchains = parse_system_id(p['best_alt_target'])

            q_file = f"{PDB_CACHE}/{q_pdb}_assembly{q_asm}.cif"
            t_file = f"{PDB_CACHE}/{t_pdb}_assembly{t_asm}.cif"
            if not os.path.exists(q_file) or not os.path.exists(t_file):
                n_fail += 1
                continue

            cmd.delete('all')
            cmd.load(q_file, 'query')
            cmd.load(t_file, 'target')

            q_pchains_exp = expand_chains(cmd, 'query', q_pchains)
            t_pchains_exp = expand_chains(cmd, 'target', t_pchains)

            q_prot_sel = chain_sel(q_pchains_exp)
            t_prot_sel = chain_sel(t_pchains_exp)
            q_lig_sel = chain_sel(q_lchains)
            t_lig_sel = chain_sel(t_lchains)

            # Align alt target protein onto query protein
            aligned = try_align(
                cmd,
                f'target and ({t_prot_sel}) and name CA',
                f'query and ({q_prot_sel}) and name CA',
            )
            if not aligned:
                n_fail += 1
                continue

            # Extract alt target ligand
            t_lig_pdb = cmd.get_pdbstr(f'target and ({t_lig_sel}) and not resn HOH')
            if not t_lig_pdb.strip():
                n_fail += 1
                continue

            # Extract alt target binding-site protein (within 10A of query ligand)
            cmd.select('q_lig_atoms', f'query and ({q_lig_sel}) and not resn HOH')
            cmd.select('t_site', f'target and ({t_prot_sel}) and polymer.protein and '
                                 f'byres (target and ({t_prot_sel}) within 10 of q_lig_atoms)')

            t_prot_pdb = cmd.get_pdbstr('t_site')
            if not t_prot_pdb.strip():
                # Fallback: use target's own ligand as reference
                cmd.select('t_lig_atoms', f'target and ({t_lig_sel}) and not resn HOH')
                cmd.select('t_site', f'target and ({t_prot_sel}) and polymer.protein and '
                                     f'byres (target and ({t_prot_sel}) within 10 of t_lig_atoms)')
                t_prot_pdb = cmd.get_pdbstr('t_site')

            if not t_prot_pdb.strip():
                n_fail += 1
                continue

            with open(prefix + 'alt_target_lig.pdb', 'w') as f:
                f.write(t_lig_pdb)
            with open(prefix + 'alt_target_prot.pdb', 'w') as f:
                f.write(t_prot_pdb)
            n_ok += 1

        except Exception as e:
            n_fail += 1
            if n_fail <= 10:
                log.warning(f"  Error pair si={si}: {e}")

    elapsed = time.time() - t0
    log.info(f"Done in {elapsed:.0f}s: {n_ok} ok, {n_fail} fail, {n_skip} skip")


if __name__ == '__main__':
    main()
