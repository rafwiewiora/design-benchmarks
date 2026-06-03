#!/usr/bin/env python3
"""
Export AF3-predicted ligand poses into the pair viewer.
For each pair, loads the best-ranked AF3 prediction CIF, aligns its protein
onto the crystal query protein, and extracts the predicted ligand atoms.

Saves as pair_{si}_af3_lig.pdb alongside existing crystal structure files.
"""
import os, sys, json, time, logging
import pandas as pd
import numpy as np

logging.basicConfig(level=logging.INFO, format='%(asctime)s %(message)s',
                    handlers=[logging.StreamHandler(sys.stderr)])
log = logging.getLogger()

RPW_DIR = "/Users/rafalwiewiora/repos/runs-n-poses_RPW"
PDB_CACHE = f"{RPW_DIR}/pdb_cache"
VIEWER_DIR = f"{RPW_DIR}/pair_viewer"
STRUCTS_DIR = f"{VIEWER_DIR}/structures"
PAIRS_JSON = f"{VIEWER_DIR}/pairs.json"
AF3_DIR = "/Users/rafalwiewiora/Library/CloudStorage/OneDrive-PsivantTherapeutics/Downloads_Backup/Research_Data/tar_files/af3"
AF3_CSV = f"{RPW_DIR}/af3.csv"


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


def get_best_af3(af3_csv_path):
    """Build lookup: system_id -> (seed, sample) for best-ranked AF3 prediction."""
    af3 = pd.read_csv(af3_csv_path, low_memory=False)
    best = (af3.sort_values('ranking_score', ascending=False)
            .drop_duplicates('target', keep='first')
            .set_index('target'))
    log.info(f"AF3 lookup: {len(best)} unique targets from {len(af3)} rows")
    return best


def main():
    with open(PAIRS_JSON) as f:
        pairs = json.load(f)

    log.info("Loading AF3 rankings...")
    best_af3 = get_best_af3(AF3_CSV)
    log.info(f"AF3 index unique: {best_af3.index.is_unique}")
    queries = set(p['query'] for p in pairs)
    matched = queries & set(best_af3.index)
    log.info(f"Processing {len(pairs)} pairs for AF3 ligand export "
             f"({len(matched)}/{len(queries)} unique queries have AF3 data)")

    import pymol
    pymol.finish_launching(['pymol', '-cq'])
    from pymol import cmd
    cmd.feedback('disable', 'all', 'actions')
    cmd.feedback('disable', 'all', 'results')
    cmd.set('cif_use_auth', 0)

    n_ok, n_skip, n_noaf3, n_nocif, n_fail = 0, 0, 0, 0, 0
    t0 = time.time()

    for i, p in enumerate(pairs):
        if i % 200 == 0 and i > 0:
            elapsed = time.time() - t0
            rate = i / elapsed
            log.info(f"  {i}/{len(pairs)} ({n_ok} ok, {n_noaf3} no-af3, "
                     f"{n_nocif} no-cif, {n_fail} fail, {n_skip} skip, {rate:.0f}/s)")

        si = p.get('structure_idx', p['idx'])
        af3_out = f"{STRUCTS_DIR}/pair_{si}_af3_lig.pdb"

        if os.path.exists(af3_out) and os.path.getsize(af3_out) > 50:
            n_skip += 1
            continue

        q_sys = p['query']

        # Find best AF3 prediction
        if q_sys not in best_af3.index:
            n_noaf3 += 1
            continue

        row = best_af3.loc[q_sys]
        seed = int(row['seed'])
        sample = int(row['sample'])
        af3_cif = f"{AF3_DIR}/{q_sys}/seed-{seed}_sample-{sample}.cif"

        if not os.path.exists(af3_cif):
            n_nocif += 1
            if n_nocif <= 5:
                log.warning(f"  CIF missing: {af3_cif}")
            continue

        try:
            q_pdb, q_asm, q_pchains, q_lchains = parse_system_id(q_sys)
            q_file = f"{PDB_CACHE}/{q_pdb}_assembly{q_asm}.cif"
            if not os.path.exists(q_file):
                n_fail += 1
                continue

            cmd.delete('all')
            cmd.load(q_file, 'xtal')
            cmd.load(af3_cif, 'af3')

            # Get crystal protein chains (expanded for assembly copies)
            q_pchains_exp = expand_chains(cmd, 'xtal', q_pchains)
            q_prot_sel = chain_sel(q_pchains_exp)

            # AF3 protein is polymer (standard amino acids)
            # Align AF3 protein onto crystal protein
            try:
                cmd.align(
                    'af3 and polymer.protein and name CA',
                    f'xtal and ({q_prot_sel}) and name CA',
                )
            except Exception:
                try:
                    cmd.cealign(
                        f'xtal and ({q_prot_sel})',
                        'af3 and polymer.protein',
                    )
                except Exception:
                    n_fail += 1
                    continue

            # Extract AF3 ligand: pick the non-polymer chain closest to the
            # crystal query ligand (AF3 predicts full assembly → multiple copies)
            q_lig_sel = chain_sel(q_lchains)
            ref_center = None
            ref_atoms = cmd.get_model(f'xtal and ({q_lig_sel}) and not resn HOH')
            if ref_atoms.atom:
                coords = np.array([[a.coord[0], a.coord[1], a.coord[2]]
                                   for a in ref_atoms.atom])
                ref_center = coords.mean(axis=0)

            af3_lig_chains = [c for c in cmd.get_chains('af3')
                              if cmd.count_atoms(f'af3 and chain "{c}" and not polymer.protein and not resn HOH') > 0
                              and cmd.count_atoms(f'af3 and chain "{c}" and polymer.protein') == 0]

            if not af3_lig_chains:
                n_fail += 1
                continue

            # Pick the chain whose center is closest to the crystal ligand
            best_chain = af3_lig_chains[0]
            best_dist = float('inf')
            for c in af3_lig_chains:
                atoms = cmd.get_model(f'af3 and chain "{c}" and not resn HOH')
                if not atoms.atom:
                    continue
                cc = np.array([[a.coord[0], a.coord[1], a.coord[2]]
                               for a in atoms.atom]).mean(axis=0)
                if ref_center is not None:
                    d = np.linalg.norm(cc - ref_center)
                    if d < best_dist:
                        best_dist = d
                        best_chain = c

            af3_lig_pdb = cmd.get_pdbstr(f'af3 and chain "{best_chain}" and not resn HOH')

            if af3_lig_pdb.strip():
                with open(af3_out, 'w') as f:
                    f.write(af3_lig_pdb)
                n_ok += 1
            else:
                n_fail += 1

        except Exception as e:
            n_fail += 1
            if n_fail <= 10:
                log.warning(f"  Error pair si={si}: {e}")

    elapsed = time.time() - t0
    log.info(f"Done in {elapsed:.0f}s: {n_ok} ok, {n_noaf3} no-af3-lookup, "
             f"{n_nocif} no-cif-file, {n_fail} fail, {n_skip} skip")


if __name__ == '__main__':
    main()
