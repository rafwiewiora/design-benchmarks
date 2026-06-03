#!/usr/bin/env python3
"""
Compute ShapeTverskyIndex for all ~2,970 query-target pairs.

Pipeline:
1. Read parquet → identify closest training system per query
2. Download biological assembly CIF files from RCSB (parallel)
3. For each pair: align proteins in PyMOL, compute Tversky on aligned ligands
4. Save results + export aligned ligand PDBs for web viewer

Usage:
    python compute_all_tversky.py [--resume]
"""
import os, sys, time, gzip, logging, argparse
import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    handlers=[
        logging.StreamHandler(sys.stderr),
        logging.FileHandler('/Users/rafalwiewiora/repos/runs-n-poses_RPW/compute_tversky.log'),
    ],
)
log = logging.getLogger()

# ── Paths ─────────────────────────────────────────────────────────────────
DATA_DIR = "/Users/rafalwiewiora/Downloads/runs-n-poses/data/paper_data"
RPW_DIR  = "/Users/rafalwiewiora/repos/runs-n-poses_RPW"
PDB_CACHE = f"{RPW_DIR}/pdb_cache"
LIG_DIR   = f"{RPW_DIR}/aligned_ligands"   # exported ligand PDBs for viewer
OUTPUT_CSV = f"{RPW_DIR}/all_tversky_scores.csv"
PARQUET    = f"{DATA_DIR}/all_similarity_scores.parquet"


def parse_system_id(sys_id):
    """Parse PLINDER system_id → (pdb_id, assembly, protein_chains, ligand_chains)."""
    parts = sys_id.split('__')
    pdb_id = parts[0].lower()
    assembly = int(parts[1])
    protein_chains = [x.split('.')[-1] for x in parts[2].split('_')]
    ligand_chains  = [x.split('.')[-1] for x in parts[3].split('_')]
    return pdb_id, assembly, protein_chains, ligand_chains


# ── Step 1: Identify pairs ───────────────────────────────────────────────

def get_all_pairs():
    log.info("Loading parquet...")
    pq = pd.read_parquet(PARQUET)
    train = pq[pq['target_release_date'] < '2021-09-30'].copy()
    log.info(f"Training similarity pairs: {len(train):,}")

    ann = (train
           .sort_values('sucos_shape_pocket_qcov', ascending=False)
           .groupby('group_key').head(1)
           .reset_index(drop=True))
    log.info(f"Unique query-target pairs: {len(ann):,}")
    return ann


# ── Step 2: Download assembly CIFs ───────────────────────────────────────

def download_one(pdb_id, assembly, cache_dir):
    cif_path = f"{cache_dir}/{pdb_id}_assembly{assembly}.cif"
    if os.path.exists(cif_path) and os.path.getsize(cif_path) > 500:
        return cif_path

    url = f"https://files.rcsb.org/download/{pdb_id}-assembly{assembly}.cif.gz"
    try:
        r = requests.get(url, timeout=60)
        if r.status_code == 200 and len(r.content) > 100:
            data = gzip.decompress(r.content).decode('utf-8', errors='replace')
            with open(cif_path, 'w') as f:
                f.write(data)
            return cif_path
    except Exception:
        pass
    return None


def download_all(pairs_df):
    os.makedirs(PDB_CACHE, exist_ok=True)
    needed = set()
    for _, row in pairs_df.iterrows():
        for col in ['query_system', 'target_system']:
            pdb_id, asm, _, _ = parse_system_id(row[col])
            needed.add((pdb_id, asm))

    # Filter out already-downloaded
    to_download = []
    for pdb_id, asm in needed:
        cif_path = f"{PDB_CACHE}/{pdb_id}_assembly{asm}.cif"
        if not (os.path.exists(cif_path) and os.path.getsize(cif_path) > 500):
            to_download.append((pdb_id, asm))

    log.info(f"Need {len(needed)} assemblies, {len(to_download)} to download")

    if not to_download:
        return 0

    ok, fail = 0, 0
    def _dl(args):
        return args, download_one(args[0], args[1], PDB_CACHE)

    with ThreadPoolExecutor(max_workers=20) as ex:
        futures = {ex.submit(_dl, a): a for a in to_download}
        for fut in as_completed(futures):
            args, path = fut.result()
            if path:
                ok += 1
            else:
                fail += 1
            total = ok + fail
            if total % 200 == 0:
                log.info(f"  Download: {total}/{len(to_download)} ({fail} failed)")

    log.info(f"Download done: {ok} ok, {fail} failed")
    return fail


# ── Step 3: Process pairs ────────────────────────────────────────────────

def process_all(pairs_df, resume=False):
    """Align proteins in PyMOL and compute Tversky for each pair."""
    import pymol
    pymol.finish_launching(['pymol', '-cq'])
    from pymol import cmd
    cmd.feedback('disable', 'all', 'actions')
    cmd.feedback('disable', 'all', 'results')
    cmd.set('cif_use_auth', 0)

    from rdkit import Chem, RDLogger
    from rdkit.Chem.rdShapeHelpers import ShapeTverskyIndex, ShapeTanimotoDist
    RDLogger.DisableLog('rdApp.*')

    os.makedirs(LIG_DIR, exist_ok=True)

    # Load existing results if resuming
    done_keys = set()
    existing_results = []
    if resume and os.path.exists(OUTPUT_CSV):
        existing = pd.read_csv(OUTPUT_CSV)
        done_keys = set(existing['group_key'])
        existing_results = existing.to_dict('records')
        log.info(f"Resuming: {len(done_keys)} pairs already done")

    results = list(existing_results)
    n_ok, n_fail, n_skip = 0, 0, 0
    t0 = time.time()

    for i, (_, row) in enumerate(pairs_df.iterrows()):
        gk = row['group_key']
        if gk in done_keys:
            n_skip += 1
            continue

        if (i - n_skip) % 100 == 0 and (i - n_skip) > 0:
            elapsed = time.time() - t0
            rate = (n_ok + n_fail) / elapsed if elapsed > 0 else 0
            remaining = (len(pairs_df) - i) / rate / 60 if rate > 0 else 0
            log.info(f"Pair {i}/{len(pairs_df)} | ok={n_ok} fail={n_fail} | "
                     f"{rate:.1f} pairs/s | ~{remaining:.0f} min remaining")
            pd.DataFrame(results).to_csv(OUTPUT_CSV, index=False)

        try:
            r = _process_one(cmd, Chem, ShapeTverskyIndex, ShapeTanimotoDist, row)
            if r is not None:
                results.append(r)
                n_ok += 1
            else:
                n_fail += 1
        except Exception as e:
            n_fail += 1
            if n_fail <= 20:
                log.warning(f"  Error pair {i} ({gk}): {e}")

    elapsed = time.time() - t0
    log.info(f"Processing done in {elapsed/60:.1f} min: {n_ok} ok, {n_fail} fail, {n_skip} skipped")
    return pd.DataFrame(results)


def _process_one(cmd, Chem, ShapeTverskyIndex, ShapeTanimotoDist, row):
    q_sys, t_sys = row['query_system'], row['target_system']
    group_key = row['group_key']

    q_pdb, q_asm, q_pchains, q_lchains = parse_system_id(q_sys)
    t_pdb, t_asm, t_pchains, t_lchains = parse_system_id(t_sys)

    q_file = f"{PDB_CACHE}/{q_pdb}_assembly{q_asm}.cif"
    t_file = f"{PDB_CACHE}/{t_pdb}_assembly{t_asm}.cif"
    if not os.path.exists(q_file) or not os.path.exists(t_file):
        return None

    cmd.delete('all')
    cmd.load(q_file, 'query')
    cmd.load(t_file, 'target')

    # Build selections
    q_prot = ' or '.join(f'chain {c}' for c in q_pchains)
    t_prot = ' or '.join(f'chain {c}' for c in t_pchains)
    q_lig  = ' or '.join(f'chain {c}' for c in q_lchains)
    t_lig  = ' or '.join(f'chain {c}' for c in t_lchains)

    # Verify protein CA atoms
    nq = cmd.count_atoms(f'query and ({q_prot}) and name CA')
    nt = cmd.count_atoms(f'target and ({t_prot}) and name CA')
    if nq < 10 or nt < 10:
        return None

    # Align target protein onto query protein
    align_rmsd, n_aligned = None, None
    try:
        aln = cmd.align(
            f'target and ({t_prot}) and name CA',
            f'query and ({q_prot}) and name CA',
        )
        align_rmsd, n_aligned = aln[0], aln[1]
    except Exception:
        try:
            aln = cmd.cealign(
                f'query and ({q_prot})',
                f'target and ({t_prot})',
            )
            align_rmsd = aln['RMSD']
            n_aligned  = aln['alignment_length']
        except Exception:
            return None

    # Extract ligand PDB blocks
    q_lig_pdb = cmd.get_pdbstr(f'query and ({q_lig}) and not resn HOH')
    t_lig_pdb = cmd.get_pdbstr(f'target and ({t_lig}) and not resn HOH')
    if not q_lig_pdb.strip() or not t_lig_pdb.strip():
        return None

    # Build RDKit mols
    q_mol = Chem.MolFromPDBBlock(q_lig_pdb, removeHs=True, sanitize=False)
    t_mol = Chem.MolFromPDBBlock(t_lig_pdb, removeHs=True, sanitize=False)
    if q_mol is None or t_mol is None:
        return None
    if q_mol.GetNumAtoms() < 3 or t_mol.GetNumAtoms() < 3:
        return None

    # Compute shape metrics
    try:
        tversky = ShapeTverskyIndex(q_mol, t_mol, 1.0, 0.0) * 100
    except Exception:
        return None
    try:
        tanimoto = (1.0 - ShapeTanimotoDist(q_mol, t_mol)) * 100
    except Exception:
        tanimoto = None

    # Save ligand PDBs for viewer (lightweight)
    safe_gk = group_key.replace('/', '_')
    with open(f"{LIG_DIR}/{safe_gk}_query.pdb", 'w') as f:
        f.write(q_lig_pdb)
    with open(f"{LIG_DIR}/{safe_gk}_target.pdb", 'w') as f:
        f.write(t_lig_pdb)

    return {
        'group_key': group_key,
        'query_system': q_sys,
        'target_system': t_sys,
        'tversky': round(tversky, 2),
        'tanimoto': round(tanimoto, 2) if tanimoto is not None else None,
        'q_atoms': q_mol.GetNumAtoms(),
        't_atoms': t_mol.GetNumAtoms(),
        'align_rmsd': round(align_rmsd, 3) if align_rmsd else None,
        'n_aligned': n_aligned,
        'pq_sucos_protein': row.get('sucos_protein'),
        'pq_sucos_shape': row.get('sucos_shape'),
        'pq_sucos_shape_pcov': row.get('sucos_shape_pocket_qcov'),
    }


# ── Main ──────────────────────────────────────────────────────────────────

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()

    pairs_df = get_all_pairs()
    download_all(pairs_df)
    results_df = process_all(pairs_df, resume=args.resume)
    results_df.to_csv(OUTPUT_CSV, index=False)
    log.info(f"Final: {len(results_df)} results → {OUTPUT_CSV}")
