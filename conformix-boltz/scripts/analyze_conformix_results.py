#!/usr/bin/env python3
"""
Analyze ConforMix-Boltz and ConforMix-BioEmu sampling results for TNFα trimer.

Parses CIF structure files at different β (RMSD steering) targets,
computes RMSD to symmetric (1TNF) and asymmetric (6OP0) references,
and inter-chain COM asymmetry metrics.
"""

import argparse
import json
import warnings
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.PDBParser import PDBParser

warnings.filterwarnings('ignore')


def get_chain_ca_positions(structure, chain_id):
    """Get Ca positions for a specific chain as ordered array with resids."""
    positions = []
    resids = []
    for model in structure:
        try:
            chain = model[chain_id]
        except KeyError:
            break
        for residue in chain:
            if residue.get_id()[0] != ' ':
                continue
            for atom in residue:
                if atom.get_name() == 'CA':
                    positions.append(atom.get_vector().get_array())
                    resids.append(residue.get_id()[1])
        break
    return np.array(positions) if positions else np.array([]).reshape(0, 3), resids


def kabsch_rmsd(P, Q):
    """Compute RMSD after optimal superposition (Kabsch algorithm)."""
    assert P.shape == Q.shape, f"Shape mismatch: {P.shape} vs {Q.shape}"
    P_centered = P - P.mean(axis=0)
    Q_centered = Q - Q.mean(axis=0)
    H = P_centered.T @ Q_centered
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    sign_matrix = np.diag([1, 1, np.sign(d)])
    R = Vt.T @ sign_matrix @ U.T
    P_rotated = P_centered @ R.T
    return np.sqrt(np.mean(np.sum((P_rotated - Q_centered) ** 2, axis=1)))


def compute_matched_rmsd(sample_struct, ref_struct, chain_pairs=None):
    """
    Compute full trimer RMSD between sample and reference.
    Chain pairs are matched by residue ID.
    """
    if chain_pairs is None:
        chain_pairs = [('A', 'A'), ('B', 'B'), ('C', 'C')]

    all_sample = []
    all_ref = []
    for s_chain, r_chain in chain_pairs:
        s_pos, s_resids = get_chain_ca_positions(sample_struct, s_chain)
        r_pos, r_resids = get_chain_ca_positions(ref_struct, r_chain)
        if len(s_pos) == 0 or len(r_pos) == 0:
            continue

        s_dict = dict(zip(s_resids, s_pos))
        r_dict = dict(zip(r_resids, r_pos))
        common = sorted(set(s_dict.keys()) & set(r_dict.keys()))
        for rid in common:
            all_sample.append(s_dict[rid])
            all_ref.append(r_dict[rid])

    if len(all_sample) == 0:
        return float('nan'), 0
    return kabsch_rmsd(np.array(all_sample), np.array(all_ref)), len(all_sample)


def compute_per_chain_rmsd(sample_struct, ref_struct, chain_pairs=None):
    """Compute per-chain RMSD (each chain independently superimposed)."""
    if chain_pairs is None:
        chain_pairs = [('A', 'A'), ('B', 'B'), ('C', 'C')]

    results = {}
    for s_chain, r_chain in chain_pairs:
        s_pos, s_resids = get_chain_ca_positions(sample_struct, s_chain)
        r_pos, r_resids = get_chain_ca_positions(ref_struct, r_chain)
        if len(s_pos) == 0 or len(r_pos) == 0:
            continue

        s_dict = dict(zip(s_resids, s_pos))
        r_dict = dict(zip(r_resids, r_pos))
        common = sorted(set(s_dict.keys()) & set(r_dict.keys()))
        if len(common) < 10:
            continue

        s_matched = np.array([s_dict[r] for r in common])
        r_matched = np.array([r_dict[r] for r in common])
        results[s_chain] = kabsch_rmsd(s_matched, r_matched)

    return results


def compute_inter_chain_com(structure, chain_ids=('A', 'B', 'C')):
    """Compute inter-chain center-of-mass distances."""
    coms = {}
    for cid in chain_ids:
        pos, _ = get_chain_ca_positions(structure, cid)
        if len(pos) == 0:
            return {}
        coms[cid] = pos.mean(axis=0)

    dists = {}
    for c1, c2 in [('A', 'B'), ('B', 'C'), ('A', 'C')]:
        dists[f'{c1}{c2}'] = float(np.linalg.norm(coms[c1] - coms[c2]))

    dists['std'] = float(np.std([dists['AB'], dists['BC'], dists['AC']]))
    return dists


def analyze_conformix_boltz(results_dir, ref_dir, output_dir, label='conformix_boltz'):
    """Analyze ConforMix-Boltz results across β targets."""
    results_dir = Path(results_dir)
    ref_dir = Path(ref_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Load references
    pdb_parser = PDBParser(QUIET=True)
    ref_sym = pdb_parser.get_structure('1TNF', str(ref_dir / '1TNF.pdb'))
    ref_asym = pdb_parser.get_structure('6OP0', str(ref_dir / '6OP0.pdb'))

    cif_parser = MMCIFParser(QUIET=True)

    # Find all variation directories
    run_dirs = sorted(results_dir.glob('run*/'))
    if not run_dirs:
        run_dirs = [results_dir]

    all_results = []
    for run_dir in run_dirs:
        var_dirs = sorted(run_dir.glob('variation_*'))
        if not var_dirs:
            continue

        for var_dir in var_dirs:
            try:
                beta = float(var_dir.name.split('beta_')[1])
            except (IndexError, ValueError):
                continue

            cif_dir = var_dir / 'tnfa_trimer'
            if not cif_dir.exists():
                continue

            cif_files = sorted(cif_dir.glob('tnfa_trimer_model_*.cif'))
            for cif_file in cif_files:
                model_idx = int(cif_file.stem.split('_')[-1])
                try:
                    struct = cif_parser.get_structure('sample', str(cif_file))
                except Exception as e:
                    print(f"  Error parsing {cif_file}: {e}")
                    continue

                rmsd_sym, n_sym = compute_matched_rmsd(struct, ref_sym)
                rmsd_asym, n_asym = compute_matched_rmsd(struct, ref_asym)
                per_chain_sym = compute_per_chain_rmsd(struct, ref_sym)
                per_chain_asym = compute_per_chain_rmsd(struct, ref_asym)
                com_dists = compute_inter_chain_com(struct)

                # Load confidence
                conf_file = cif_dir / f'confidence_tnfa_trimer_model_{model_idx}.json'
                plddt = None
                if conf_file.exists():
                    with open(conf_file) as f:
                        conf = json.load(f)
                        plddt = conf.get('aggregate_score', conf.get('plddt'))

                all_results.append({
                    'beta': beta,
                    'model_idx': model_idx,
                    'rmsd_sym': rmsd_sym,
                    'rmsd_asym': rmsd_asym,
                    'n_atoms_sym': n_sym,
                    'n_atoms_asym': n_asym,
                    'per_chain_sym': per_chain_sym,
                    'per_chain_asym': per_chain_asym,
                    'com_dists': com_dists,
                    'com_std': com_dists.get('std', float('nan')),
                    'plddt': plddt,
                })

    if not all_results:
        print("No results found!")
        return None

    # Convert to arrays
    betas = np.array([r['beta'] for r in all_results])
    rmsd_syms = np.array([r['rmsd_sym'] for r in all_results])
    rmsd_asyms = np.array([r['rmsd_asym'] for r in all_results])
    com_stds = np.array([r['com_std'] for r in all_results])
    plddts = np.array([r['plddt'] if r['plddt'] is not None else np.nan for r in all_results])
    unique_betas = sorted(set(betas))

    print(f"Analyzed {len(all_results)} structures across {len(unique_betas)} β targets")
    print(f"\n{'β':>8s} {'RMSD→1TNF':>10s} {'RMSD→6OP0':>10s} {'COM std':>8s} {'pLDDT':>8s}  {'n':>3s}")
    print("-" * 55)
    for b in unique_betas:
        mask = betas == b
        print(f"{b:8.2f} {rmsd_syms[mask].mean():10.2f} {rmsd_asyms[mask].mean():10.2f} "
              f"{com_stds[mask].mean():8.2f} {np.nanmean(plddts[mask]):8.1f}  {mask.sum():3d}")

    best_idx = np.argmin(rmsd_asyms)
    best = all_results[best_idx]
    print(f"\n*** Best asymmetric match: β={best['beta']:.2f}, model {best['model_idx']}")
    print(f"    RMSD to 6OP0: {best['rmsd_asym']:.2f} Å, RMSD to 1TNF: {best['rmsd_sym']:.2f} Å")
    print(f"    COM std: {best['com_std']:.2f} Å")
    if best['per_chain_asym']:
        for c, v in best['per_chain_asym'].items():
            print(f"    Chain {c} RMSD to 6OP0: {v:.2f} Å")

    best_com_idx = np.argmax(com_stds)
    best_com = all_results[best_com_idx]
    print(f"\n*** Most asymmetric (by COM): β={best_com['beta']:.2f}, model {best_com['model_idx']}")
    print(f"    COM std: {best_com['com_std']:.2f} Å, RMSD to 6OP0: {best_com['rmsd_asym']:.2f} Å")
    if best_com['com_dists']:
        print(f"    COM dists: AB={best_com['com_dists'].get('AB', 0):.1f}, "
              f"BC={best_com['com_dists'].get('BC', 0):.1f}, "
              f"AC={best_com['com_dists'].get('AC', 0):.1f} Å")

    # === Generate Figures ===
    fig, axes = plt.subplots(2, 3, figsize=(20, 12))
    fig.suptitle(f'{label}: {len(all_results)} samples, {len(unique_betas)} β targets',
                 fontsize=16, fontweight='bold')

    # 1. RMSD vs β
    ax = axes[0, 0]
    beta_means_sym = [rmsd_syms[betas == b].mean() for b in unique_betas]
    beta_means_asym = [rmsd_asyms[betas == b].mean() for b in unique_betas]
    ax.plot(unique_betas, beta_means_sym, 'o-', color='#2196F3', label='vs 1TNF (sym)', linewidth=2, markersize=6)
    ax.plot(unique_betas, beta_means_asym, '^-', color='#FF5722', label='vs 6OP0 (asym)', linewidth=2, markersize=6)
    for b in unique_betas:
        mask = betas == b
        ax.scatter(np.full(mask.sum(), b), rmsd_syms[mask], c='#2196F3', s=15, alpha=0.3)
        ax.scatter(np.full(mask.sum(), b), rmsd_asyms[mask], c='#FF5722', s=15, alpha=0.3)
    ax.set_xlabel('β (RMSD target, Å)', fontsize=12)
    ax.set_ylabel('Full Trimer RMSD (Å)', fontsize=12)
    ax.set_title('RMSD vs Steering Strength', fontsize=13)
    ax.legend(fontsize=10)

    # 2. 2D RMSD landscape
    ax = axes[0, 1]
    scatter = ax.scatter(rmsd_syms, rmsd_asyms, c=betas, cmap='viridis', s=40, alpha=0.7,
                         edgecolors='white', linewidth=0.3)
    ax.plot([0, 30], [0, 30], 'k--', alpha=0.3)
    ax.scatter([0], [21.7], c='blue', s=200, marker='*', zorder=5, label='1TNF')
    ax.scatter([21.7], [0], c='red', s=200, marker='*', zorder=5, label='6OP0')
    ax.set_xlabel('RMSD to 1TNF (Å)', fontsize=12)
    ax.set_ylabel('RMSD to 6OP0 (Å)', fontsize=12)
    ax.set_title('2D RMSD Landscape', fontsize=13)
    plt.colorbar(scatter, ax=ax, label='β (Å)')
    ax.legend(fontsize=9)

    # 3. COM asymmetry vs β
    ax = axes[0, 2]
    beta_means_com = [com_stds[betas == b].mean() for b in unique_betas]
    ax.plot(unique_betas, beta_means_com, 'o-', color='#9C27B0', linewidth=2, markersize=6)
    for b in unique_betas:
        mask = betas == b
        ax.scatter(np.full(mask.sum(), b), com_stds[mask], c='#9C27B0', s=20, alpha=0.4)
    ax.axhline(0.2, color='blue', linestyle='--', alpha=0.5, label='1TNF ref (0.2 Å)')
    ax.axhline(1.9, color='red', linestyle='--', alpha=0.5, label='6OP0 ref (1.9 Å)')
    ax.set_xlabel('β (RMSD target, Å)', fontsize=12)
    ax.set_ylabel('COM Distance Std (Å)', fontsize=12)
    ax.set_title('Inter-Chain Asymmetry vs β', fontsize=13)
    ax.legend(fontsize=10)

    # 4. Per-chain RMSD to 6OP0
    ax = axes[1, 0]
    for cid, color in [('A', '#2196F3'), ('B', '#4CAF50'), ('C', '#FF5722')]:
        vals = [r['per_chain_asym'].get(cid, np.nan) for r in all_results]
        b_vals = [r['beta'] for r in all_results]
        ax.scatter(b_vals, vals, c=color, s=20, alpha=0.5, label=f'Chain {cid}')
    ax.set_xlabel('β (RMSD target, Å)', fontsize=12)
    ax.set_ylabel('Per-Chain RMSD to 6OP0 (Å)', fontsize=12)
    ax.set_title('Per-Chain RMSD to Asymmetric Ref', fontsize=13)
    ax.legend(fontsize=10)

    # 5. pLDDT vs β
    ax = axes[1, 1]
    valid = ~np.isnan(plddts)
    if valid.any():
        sc = ax.scatter(betas[valid], plddts[valid], c=rmsd_asyms[valid],
                        cmap='coolwarm_r', s=40, alpha=0.7, edgecolors='white', linewidth=0.3)
        plt.colorbar(sc, ax=ax, label='RMSD to 6OP0 (Å)')
    ax.set_xlabel('β (RMSD target, Å)', fontsize=12)
    ax.set_ylabel('pLDDT Score', fontsize=12)
    ax.set_title('Model Confidence vs β', fontsize=13)

    # 6. COM distance breakdown
    ax = axes[1, 2]
    ab = [r['com_dists'].get('AB', np.nan) for r in all_results]
    bc = [r['com_dists'].get('BC', np.nan) for r in all_results]
    ac = [r['com_dists'].get('AC', np.nan) for r in all_results]
    ax.scatter(betas, ab, c='#2196F3', s=20, alpha=0.5, label='A-B')
    ax.scatter(betas, bc, c='#4CAF50', s=20, alpha=0.5, label='B-C')
    ax.scatter(betas, ac, c='#FF5722', s=20, alpha=0.5, label='A-C')
    ax.axhline(21.6, color='gray', linestyle='--', alpha=0.3, label='1TNF ref (~21.6)')
    ax.set_xlabel('β (RMSD target, Å)', fontsize=12)
    ax.set_ylabel('COM Distance (Å)', fontsize=12)
    ax.set_title('Inter-Chain COM Distances', fontsize=13)
    ax.legend(fontsize=9)

    plt.tight_layout()
    fig_path = output_dir / f'{label}_analysis.png'
    plt.savefig(fig_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"\nSaved figure: {fig_path}")

    # Save JSON
    json_results = {
        'label': label,
        'n_samples': len(all_results),
        'n_beta_targets': len(unique_betas),
        'beta_range': [float(min(unique_betas)), float(max(unique_betas))],
        'summary_by_beta': {
            f'{b:.2f}': {
                'n': int((betas == b).sum()),
                'rmsd_sym_mean': float(rmsd_syms[betas == b].mean()),
                'rmsd_sym_std': float(rmsd_syms[betas == b].std()),
                'rmsd_asym_mean': float(rmsd_asyms[betas == b].mean()),
                'rmsd_asym_std': float(rmsd_asyms[betas == b].std()),
                'com_std_mean': float(com_stds[betas == b].mean()),
                'plddt_mean': float(np.nanmean(plddts[betas == b])),
            }
            for b in unique_betas
        },
        'best_asymmetric': {
            'beta': float(best['beta']),
            'model_idx': best['model_idx'],
            'rmsd_asym': float(best['rmsd_asym']),
            'rmsd_sym': float(best['rmsd_sym']),
            'com_std': float(best['com_std']),
        },
        'most_asymmetric_com': {
            'beta': float(best_com['beta']),
            'model_idx': best_com['model_idx'],
            'com_std': float(best_com['com_std']),
            'rmsd_asym': float(best_com['rmsd_asym']),
            'com_dists': best_com['com_dists'],
        },
        'all_samples': [
            {
                'beta': float(r['beta']),
                'model_idx': r['model_idx'],
                'rmsd_sym': float(r['rmsd_sym']),
                'rmsd_asym': float(r['rmsd_asym']),
                'com_std': float(r['com_std']),
                'plddt': float(r['plddt']) if r['plddt'] is not None else None,
            }
            for r in all_results
        ],
    }

    json_path = output_dir / f'{label}_results.json'
    with open(json_path, 'w') as f:
        json.dump(json_results, f, indent=2)
    print(f"Saved results: {json_path}")
    return json_results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Analyze ConforMix sampling results')
    parser.add_argument('--results-dir', required=True, help='Path to ConforMix results directory')
    parser.add_argument('--ref-dir', default='results/references', help='Reference PDB directory')
    parser.add_argument('--output-dir', default='results/analysis', help='Output directory')
    parser.add_argument('--label', default='conformix_boltz', help='Label for output files')
    args = parser.parse_args()

    analyze_conformix_boltz(args.results_dir, args.ref_dir, args.output_dir, args.label)
