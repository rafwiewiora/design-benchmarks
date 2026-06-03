#!/usr/bin/env python3
"""
Compute ShapeTverskyIndex for top-N alternative training targets per query.

For each query system, the paper assigned a single "most similar" training
target (by sucos_shape_pocket_qcov). This script considers the top-N
candidates from the full similarity parquet, computes protein-aligned
Tversky for each, and finds the best 3D match.

Results stream to CSV so progress can be monitored mid-run:
    tail -f topn_tversky_scores.csv
    python -c "import pandas as pd; df=pd.read_csv('topn_tversky_scores.csv'); ..."

Usage:
    python compute_topn_tversky.py [--resume] [--topn 5]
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
        logging.FileHandler('compute_topn_tversky.log'),
    ],
)
log = logging.getLogger()

RPW_DIR   = "/Users/rafalwiewiora/repos/runs-n-poses_RPW"
DATA_DIR  = "/Users/rafalwiewiora/Downloads/runs-n-poses/data/paper_data"
PDB_CACHE = f"{RPW_DIR}/pdb_cache"
PARQUET   = f"{DATA_DIR}/all_similarity_scores.parquet"
OUTPUT_CSV = f"{RPW_DIR}/topn_tversky_scores.csv"
EXISTING_CSV = f"{RPW_DIR}/all_tversky_scores.csv"


def parse_system_id(sys_id):
    parts = sys_id.split('__')
    pdb_id = parts[0].lower()
    assembly = int(parts[1])
    protein_chains = [x.split('.')[-1] for x in parts[2].split('_')]
    ligand_chains  = [x.split('.')[-1] for x in parts[3].split('_')]
    return pdb_id, assembly, protein_chains, ligand_chains


def download_one(pdb_id, assembly):
    cif_path = f"{PDB_CACHE}/{pdb_id}_assembly{assembly}.cif"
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


def get_topn_candidates(topn=5):
    """For each group_key, get top-N training targets by sucos_shape_pocket_qcov."""
    log.info("Loading parquet...")
    pq = pd.read_parquet(PARQUET, columns=[
        'query_system', 'target_system', 'group_key',
        'sucos_shape_pocket_qcov', 'target_release_date',
    ])
    train = pq[pq['target_release_date'] < '2021-09-30'].copy()
    log.info(f"Training similarity pairs: {len(train):,}")

    # Top-N per group_key
    topn_df = (train
               .sort_values('sucos_shape_pocket_qcov', ascending=False)
               .groupby('group_key').head(topn)
               .reset_index(drop=True))
    log.info(f"Top-{topn} candidates: {len(topn_df):,} pairs "
             f"for {topn_df['group_key'].nunique()} group_keys")

    # Exclude the top-1 (already computed in all_tversky_scores.csv)
    existing = pd.read_csv(EXISTING_CSV)
    existing_pairs = set(zip(existing['group_key'], existing['target_system']))
    mask = topn_df.apply(
        lambda r: (r['group_key'], r['target_system']) not in existing_pairs, axis=1)
    new_df = topn_df[mask].reset_index(drop=True)
    log.info(f"After excluding already-computed: {len(new_df):,} new pairs")
    return new_df


def download_targets(pairs_df):
    """Download any missing target CIFs."""
    needed = set()
    for _, row in pairs_df.iterrows():
        pdb_id, asm, _, _ = parse_system_id(row['target_system'])
        cif_path = f"{PDB_CACHE}/{pdb_id}_assembly{asm}.cif"
        if not (os.path.exists(cif_path) and os.path.getsize(cif_path) > 500):
            needed.add((pdb_id, asm))

    if not needed:
        log.info("All target CIFs already cached")
        return

    log.info(f"Downloading {len(needed)} target CIFs...")
    ok, fail = 0, 0
    with ThreadPoolExecutor(max_workers=20) as ex:
        futures = {ex.submit(download_one, p, a): (p, a) for p, a in needed}
        for fut in as_completed(futures):
            path = fut.result()
            if path:
                ok += 1
            else:
                fail += 1
    log.info(f"Download: {ok} ok, {fail} failed")


def process_one(cmd, Chem, ShapeTverskyIndex, ShapeTanimotoDist, row):
    """Align proteins and compute Tversky for one pair."""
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

    q_prot = ' or '.join(f'chain {c}' for c in q_pchains)
    t_prot = ' or '.join(f'chain {c}' for c in t_pchains)
    q_lig  = ' or '.join(f'chain {c}' for c in q_lchains)
    t_lig  = ' or '.join(f'chain {c}' for c in t_lchains)

    nq = cmd.count_atoms(f'query and ({q_prot}) and name CA')
    nt = cmd.count_atoms(f'target and ({t_prot}) and name CA')
    if nq < 10 or nt < 10:
        return None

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

    q_lig_pdb = cmd.get_pdbstr(f'query and ({q_lig}) and not resn HOH')
    t_lig_pdb = cmd.get_pdbstr(f'target and ({t_lig}) and not resn HOH')
    if not q_lig_pdb.strip() or not t_lig_pdb.strip():
        return None

    q_mol = Chem.MolFromPDBBlock(q_lig_pdb, removeHs=True, sanitize=False)
    t_mol = Chem.MolFromPDBBlock(t_lig_pdb, removeHs=True, sanitize=False)
    if q_mol is None or t_mol is None:
        return None
    if q_mol.GetNumAtoms() < 3 or t_mol.GetNumAtoms() < 3:
        return None

    try:
        tversky = ShapeTverskyIndex(q_mol, t_mol, 1.0, 0.0) * 100
    except Exception:
        return None
    try:
        tanimoto = (1.0 - ShapeTanimotoDist(q_mol, t_mol)) * 100
    except Exception:
        tanimoto = None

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
        'rank': row.get('_rank', None),
    }


def process_all(pairs_df, resume=False):
    import pymol
    pymol.finish_launching(['pymol', '-cq'])
    from pymol import cmd
    cmd.feedback('disable', 'all', 'actions')
    cmd.feedback('disable', 'all', 'results')
    cmd.set('cif_use_auth', 0)

    from rdkit import Chem, RDLogger
    from rdkit.Chem.rdShapeHelpers import ShapeTverskyIndex, ShapeTanimotoDist
    RDLogger.DisableLog('rdApp.*')

    # Resume support
    done_keys = set()
    results = []
    if resume and os.path.exists(OUTPUT_CSV):
        existing = pd.read_csv(OUTPUT_CSV)
        done_keys = set(zip(existing['group_key'], existing['target_system']))
        results = existing.to_dict('records')
        log.info(f"Resuming: {len(done_keys)} pairs already done")

    n_ok, n_fail, n_skip = 0, 0, 0
    t0 = time.time()

    for i, (_, row) in enumerate(pairs_df.iterrows()):
        key = (row['group_key'], row['target_system'])
        if key in done_keys:
            n_skip += 1
            continue

        if (n_ok + n_fail) > 0 and (n_ok + n_fail) % 50 == 0:
            elapsed = time.time() - t0
            rate = (n_ok + n_fail) / elapsed if elapsed > 0 else 0
            remaining_pairs = len(pairs_df) - i
            remaining_min = remaining_pairs / rate / 60 if rate > 0 else 0
            log.info(f"Pair {i}/{len(pairs_df)} | ok={n_ok} fail={n_fail} skip={n_skip} | "
                     f"{rate:.1f}/s | ~{remaining_min:.0f} min left")
            # Stream results to CSV
            pd.DataFrame(results).to_csv(OUTPUT_CSV, index=False)
            # Print running hypothesis check
            _print_hypothesis_check(results)

        try:
            r = process_one(cmd, Chem, ShapeTverskyIndex, ShapeTanimotoDist, row)
            if r is not None:
                results.append(r)
                n_ok += 1
            else:
                n_fail += 1
        except Exception as e:
            n_fail += 1
            if n_fail <= 20:
                log.warning(f"  Error ({row['group_key']}, {row['target_system']}): {e}")

    elapsed = time.time() - t0
    log.info(f"Done in {elapsed/60:.1f} min: {n_ok} ok, {n_fail} fail, {n_skip} skip")
    return pd.DataFrame(results)


def _print_hypothesis_check(results):
    """Print a running check: how many low-Tversky systems get a better alternative."""
    if not results:
        return
    import pandas as pd

    topn = pd.DataFrame(results)
    existing = pd.read_csv(EXISTING_CSV)
    af3 = pd.read_csv(f"{RPW_DIR}/af3.csv", low_memory=False)
    af3 = af3.rename(columns={'target': 'system_id'})
    af3['group_key'] = af3['system_id'] + '__' + af3['ligand_instance_chain']
    af3 = af3.sort_values(['lddt_pli', 'rmsd'], ascending=[False, True]).drop_duplicates('group_key', keep='first')

    # Combine: for each group_key, get max Tversky across original + alternatives
    combined = pd.concat([
        existing[['group_key', 'tversky']].rename(columns={'tversky': 'tv'}),
        topn[['group_key', 'tversky']].rename(columns={'tversky': 'tv'}),
    ])
    best = combined.groupby('group_key')['tv'].max().reset_index()
    orig = existing.set_index('group_key')['tversky']

    # Merge with AF3 success
    best = best.merge(af3[['group_key', 'rmsd']], on='group_key', how='inner')
    best['success'] = (best['rmsd'] < 2).astype(int)
    best['orig_tv'] = best['group_key'].map(orig)

    # Count improvements
    low_orig = best[best['orig_tv'] < 50]
    improved = low_orig[low_orig['tv'] > low_orig['orig_tv']]
    jumped = low_orig[low_orig['tv'] >= 50]

    n_computed = len(topn)
    n_gk = topn['group_key'].nunique()
    log.info(f"  --- Hypothesis check ({n_computed} alt pairs, {n_gk} queries) ---")
    log.info(f"  Low-Tversky (<50) systems: {len(low_orig)}")
    log.info(f"  Improved by alt target:    {len(improved)} ({len(improved)/max(len(low_orig),1)*100:.0f}%)")
    log.info(f"  Jumped above 50:           {len(jumped)} ({len(jumped)/max(len(low_orig),1)*100:.0f}%)")
    if len(jumped) > 0:
        log.info(f"    of which successes: {jumped['success'].sum()}, "
                 f"failures: {(1-jumped['success']).sum():.0f}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--topn', type=int, default=5)
    args = parser.parse_args()

    os.makedirs(PDB_CACHE, exist_ok=True)

    candidates = get_topn_candidates(topn=args.topn)

    # Add rank within each group_key
    candidates['_rank'] = candidates.groupby('group_key').cumcount() + 2  # rank 2..N (1 is original)

    download_targets(candidates)
    results_df = process_all(candidates, resume=args.resume)
    results_df.to_csv(OUTPUT_CSV, index=False)
    log.info(f"Final: {len(results_df)} results → {OUTPUT_CSV}")

    # Final hypothesis check
    _print_hypothesis_check(results_df.to_dict('records'))
