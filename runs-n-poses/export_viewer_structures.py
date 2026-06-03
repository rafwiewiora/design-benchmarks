#!/usr/bin/env python3
"""
Export BOTH ligand + protein binding-site PDBs for the pair viewer.
All structures exported from the SAME PyMOL session to guarantee
consistent coordinate frames.

Uses structure_idx from pairs.json for file naming (matches viewer HTML).

Smart alignment: after initial alignment, checks if ligands ended up
close together. If not, tries per-chain alignments and picks the one
that brings ligands closest.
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

MAX_LIG_DIST = 10.0  # re-align if ligand centers > this distance apart


def parse_system_id(sys_id):
    parts = sys_id.split('__')
    pdb_id = parts[0].lower()
    assembly = int(parts[1])
    protein_chains = [x.split('.')[-1] for x in parts[2].split('_')]
    ligand_chains = [x.split('.')[-1] for x in parts[3].split('_')]
    return pdb_id, assembly, protein_chains, ligand_chains


def expand_chains(cmd, obj, chains):
    """Expand chain list to include assembly copies (e.g. A -> A, A-2)."""
    all_chains = cmd.get_chains(obj)
    expanded = set()
    for c in chains:
        for ac in all_chains:
            if ac == c or ac.startswith(c + '-'):
                expanded.add(ac)
    return list(expanded)


def chain_sel(chains):
    """Build PyMOL chain selection string, quoting chains with special chars."""
    parts = []
    for c in chains:
        if '-' in c or len(c) > 1:
            parts.append(f'chain "{c}"')
        else:
            parts.append(f'chain {c}')
    return ' or '.join(parts) if parts else 'none'


def lig_center(cmd, sel):
    """Get center of mass of a selection."""
    atoms = cmd.get_model(sel)
    if not atoms.atom:
        return None
    coords = np.array([[a.coord[0], a.coord[1], a.coord[2]] for a in atoms.atom])
    return coords.mean(axis=0)


def try_align(cmd, mobile_sel, target_sel):
    """Try align, fallback to cealign. Returns True if succeeded."""
    try:
        cmd.align(mobile_sel, target_sel)
        return True
    except Exception:
        pass
    try:
        # cealign uses (target, mobile) ordering
        cmd.cealign(target_sel.replace(' and name CA', ''),
                     mobile_sel.replace(' and name CA', ''))
        return True
    except Exception:
        return False


def main():
    with open(PAIRS_JSON) as f:
        pairs = json.load(f)
    log.info(f"Processing {len(pairs)} pairs")

    import pymol
    pymol.finish_launching(['pymol', '-cq'])
    from pymol import cmd
    cmd.feedback('disable', 'all', 'actions')
    cmd.feedback('disable', 'all', 'results')
    cmd.set('cif_use_auth', 0)

    os.makedirs(STRUCTS_DIR, exist_ok=True)

    n_ok, n_fail, n_skip, n_realign = 0, 0, 0, 0
    t0 = time.time()

    for i, p in enumerate(pairs):
        if i % 200 == 0 and i > 0:
            elapsed = time.time() - t0
            rate = i / elapsed
            log.info(f"  {i}/{len(pairs)} ({n_ok} ok, {n_fail} fail, "
                     f"{n_skip} skip, {n_realign} realigned, {rate:.0f}/s)")

        si = p.get('structure_idx', p['idx'])
        prefix = f"{STRUCTS_DIR}/pair_{si}_"

        # Skip if all 4 files already done
        files = [prefix + s for s in ['query_lig.pdb', 'target_lig.pdb',
                                       'query_prot.pdb', 'target_prot.pdb']]
        if all(os.path.exists(f) and os.path.getsize(f) > 100 for f in files):
            n_skip += 1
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

            # Expand PROTEIN chains to include assembly copies (A-2, etc.)
            # Do NOT expand ligand chains — use exact PLINDER chain IDs
            q_pchains_exp = expand_chains(cmd, 'query', q_pchains)
            t_pchains_exp = expand_chains(cmd, 'target', t_pchains)

            q_prot_sel = chain_sel(q_pchains_exp)
            t_prot_sel = chain_sel(t_pchains_exp)
            q_lig_sel = chain_sel(q_lchains)
            t_lig_sel = chain_sel(t_lchains)

            # Initial alignment: all protein chains
            aligned = try_align(
                cmd,
                f'target and ({t_prot_sel}) and name CA',
                f'query and ({q_prot_sel}) and name CA',
            )
            if not aligned:
                n_fail += 1
                continue

            # Check if ligands are close after alignment
            qc = lig_center(cmd, f'query and ({q_lig_sel}) and not resn HOH')
            tc = lig_center(cmd, f'target and ({t_lig_sel}) and not resn HOH')

            if qc is None or tc is None:
                n_fail += 1
                continue

            lig_dist = np.linalg.norm(qc - tc)

            # If ligands are far, try per-chain alignments
            if lig_dist > MAX_LIG_DIST and (len(q_pchains_exp) > 1 or len(t_pchains_exp) > 1):
                best_dist = lig_dist
                best_qc_sel = q_prot_sel
                best_tc_sel = t_prot_sel

                for qc_chain in q_pchains_exp:
                    for tc_chain in t_pchains_exp:
                        # Reload to reset coordinates
                        cmd.delete('all')
                        cmd.load(q_file, 'query')
                        cmd.load(t_file, 'target')

                        qc_s = chain_sel([qc_chain])
                        tc_s = chain_sel([tc_chain])

                        ok = try_align(
                            cmd,
                            f'target and ({tc_s}) and name CA',
                            f'query and ({qc_s}) and name CA',
                        )
                        if not ok:
                            continue

                        new_qc = lig_center(cmd, f'query and ({q_lig_sel}) and not resn HOH')
                        new_tc = lig_center(cmd, f'target and ({t_lig_sel}) and not resn HOH')
                        if new_qc is None or new_tc is None:
                            continue

                        d = np.linalg.norm(new_qc - new_tc)
                        if d < best_dist:
                            best_dist = d
                            best_qc_sel = qc_s
                            best_tc_sel = tc_s

                # Re-do best alignment
                if best_dist < lig_dist:
                    cmd.delete('all')
                    cmd.load(q_file, 'query')
                    cmd.load(t_file, 'target')
                    try_align(
                        cmd,
                        f'target and ({best_tc_sel}) and name CA',
                        f'query and ({best_qc_sel}) and name CA',
                    )
                    n_realign += 1
                    # Update selections to use all chains for binding site extraction
                    # (alignment only uses the best pair, but we still want all chains)

            # Extract ligands
            q_lig_pdb = cmd.get_pdbstr(f'query and ({q_lig_sel}) and not resn HOH')
            t_lig_pdb = cmd.get_pdbstr(f'target and ({t_lig_sel}) and not resn HOH')

            if not q_lig_pdb.strip() or not t_lig_pdb.strip():
                n_fail += 1
                continue

            # Extract binding-site proteins (within 10A of ligand)
            cmd.select('q_lig_atoms', f'query and ({q_lig_sel}) and not resn HOH')
            cmd.select('t_lig_atoms', f'target and ({t_lig_sel}) and not resn HOH')

            cmd.select('q_site', f'query and ({q_prot_sel}) and polymer.protein and '
                                 f'byres (query and ({q_prot_sel}) within 10 of q_lig_atoms)')
            cmd.select('t_site', f'target and ({t_prot_sel}) and polymer.protein and '
                                 f'byres (target and ({t_prot_sel}) within 10 of t_lig_atoms)')

            q_prot_pdb = cmd.get_pdbstr('q_site')
            t_prot_pdb = cmd.get_pdbstr('t_site')

            if not q_prot_pdb.strip() or not t_prot_pdb.strip():
                n_fail += 1
                continue

            # Write all 4 files
            with open(prefix + 'query_lig.pdb', 'w') as f:
                f.write(q_lig_pdb)
            with open(prefix + 'target_lig.pdb', 'w') as f:
                f.write(t_lig_pdb)
            with open(prefix + 'query_prot.pdb', 'w') as f:
                f.write(q_prot_pdb)
            with open(prefix + 'target_prot.pdb', 'w') as f:
                f.write(t_prot_pdb)
            n_ok += 1

        except Exception as e:
            n_fail += 1
            if n_fail <= 10:
                log.warning(f"  Error pair si={si}: {e}")

    elapsed = time.time() - t0
    log.info(f"Done in {elapsed:.0f}s: {n_ok} ok, {n_fail} fail, "
             f"{n_skip} skip, {n_realign} realigned")


if __name__ == '__main__':
    main()
