#!/usr/bin/env python3
"""
Analyze ConforMix-Boltz results for DcpS homodimer.

DcpS (scavenger decapping enzyme) is a homodimer with:
- Symmetric form: 1XML (both chains identical, C2 symmetry)
- Asymmetric form: 1XMM (one chain "open", one "closed", ~8 Å RMSD between chains)

Key metrics:
- RMSD to 1XML (symmetric reference)
- RMSD to 1XMM (asymmetric reference, best chain assignment)
- Self-asymmetry: RMSD between chain A and chain B of the sample structure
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


def match_and_rmsd(sample_pos, sample_resids, ref_pos, ref_resids):
    """Match residues by ID and compute RMSD."""
    s_dict = dict(zip(sample_resids, sample_pos))
    r_dict = dict(zip(ref_resids, ref_pos))
    common = sorted(set(s_dict.keys()) & set(r_dict.keys()))
    if len(common) < 10:
        return float('nan'), 0
    s_matched = np.array([s_dict[r] for r in common])
    r_matched = np.array([r_dict[r] for r in common])
    return kabsch_rmsd(s_matched, r_matched), len(common)


def compute_dimer_rmsd(sample_struct, ref_struct, chain_pairs):
    """Compute whole-dimer RMSD between sample and reference."""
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


def compute_self_asymmetry(structure, chain_a='A', chain_b='B'):
    """Compute RMSD between the two chains of the same structure.

    For symmetric homodimers this should be ~0, for asymmetric ~8 Å.
    Matches by residue ID to handle different chain lengths.
    """
    pos_a, resids_a = get_chain_ca_positions(structure, chain_a)
    pos_b, resids_b = get_chain_ca_positions(structure, chain_b)
    if len(pos_a) == 0 or len(pos_b) == 0:
        return float('nan')
    # Match by residue ID for proper alignment
    a_dict = dict(zip(resids_a, pos_a))
    b_dict = dict(zip(resids_b, pos_b))
    common = sorted(set(a_dict.keys()) & set(b_dict.keys()))
    if len(common) < 10:
        return float('nan')
    matched_a = np.array([a_dict[r] for r in common])
    matched_b = np.array([b_dict[r] for r in common])
    return kabsch_rmsd(matched_a, matched_b)


def analyze_dcps(results_dir, ref_dir, output_dir, label='dcps_beta_scan'):
    """Analyze ConforMix-Boltz results for DcpS homodimer."""
    results_dir = Path(results_dir)
    ref_dir = Path(ref_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    cif_parser = MMCIFParser(QUIET=True)

    # Load references
    ref_sym = cif_parser.get_structure('1XML', str(ref_dir / '1xml_symmetric.cif'))
    ref_asym = cif_parser.get_structure('1XMM', str(ref_dir / '1xmm_asymmetric.cif'))

    # Determine reference chain assignments
    # 1XML: chains A, B (symmetric)
    # 1XMM: chains A, B, C, D (2 dimers; A≈D open, B≈C closed)
    # Functional dimer 1: A+B; Functional dimer 2: C+D

    # Compute self-asymmetry of references
    ref_sym_self = compute_self_asymmetry(ref_sym, 'A', 'B')
    # For 1XMM, use dimer 1 (A+B)
    ref_asym_self = compute_self_asymmetry(ref_asym, 'A', 'B')
    print(f"Reference self-asymmetry (chain A vs B RMSD):")
    print(f"  1XML (symmetric): {ref_sym_self:.2f} Å")
    print(f"  1XMM (asymmetric): {ref_asym_self:.2f} Å")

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

            cif_dir = var_dir / 'dcps_homodimer'
            if not cif_dir.exists():
                continue

            cif_files = sorted(cif_dir.glob('dcps_homodimer_model_*.cif'))
            for cif_file in cif_files:
                model_idx = int(cif_file.stem.split('_')[-1])
                try:
                    struct = cif_parser.get_structure('sample', str(cif_file))
                except Exception as e:
                    print(f"  Error parsing {cif_file}: {e}")
                    continue

                # Self-asymmetry: RMSD between chains A and B of this sample
                self_asym = compute_self_asymmetry(struct, 'A', 'B')

                # RMSD to symmetric reference (1XML) - try both chain orderings
                rmsd_sym_ab, n_sym = compute_dimer_rmsd(struct, ref_sym,
                                                         [('A', 'A'), ('B', 'B')])
                rmsd_sym_ba, _ = compute_dimer_rmsd(struct, ref_sym,
                                                     [('A', 'B'), ('B', 'A')])
                rmsd_sym = min(rmsd_sym_ab, rmsd_sym_ba)

                # RMSD to asymmetric reference (1XMM dimer 1: A+B) - try both orderings
                rmsd_asym_ab, n_asym = compute_dimer_rmsd(struct, ref_asym,
                                                           [('A', 'A'), ('B', 'B')])
                rmsd_asym_ba, _ = compute_dimer_rmsd(struct, ref_asym,
                                                      [('A', 'B'), ('B', 'A')])
                rmsd_asym = min(rmsd_asym_ab, rmsd_asym_ba)

                # Per-chain RMSD to 1XMM (best assignment)
                per_chain = {}
                if rmsd_asym_ab <= rmsd_asym_ba:
                    for c in ['A', 'B']:
                        s_pos, s_res = get_chain_ca_positions(struct, c)
                        r_pos, r_res = get_chain_ca_positions(ref_asym, c)
                        rmsd, _ = match_and_rmsd(s_pos, s_res, r_pos, r_res)
                        per_chain[c] = rmsd
                else:
                    for s_c, r_c in [('A', 'B'), ('B', 'A')]:
                        s_pos, s_res = get_chain_ca_positions(struct, s_c)
                        r_pos, r_res = get_chain_ca_positions(ref_asym, r_c)
                        rmsd, _ = match_and_rmsd(s_pos, s_res, r_pos, r_res)
                        per_chain[s_c] = rmsd

                # Inter-chain COM distance
                pos_a, _ = get_chain_ca_positions(struct, 'A')
                pos_b, _ = get_chain_ca_positions(struct, 'B')
                com_dist = float(np.linalg.norm(pos_a.mean(axis=0) - pos_b.mean(axis=0)))

                # Load confidence
                conf_file = cif_dir / f'confidence_dcps_homodimer_model_{model_idx}.json'
                confidence = None
                ptm = None
                iptm = None
                if conf_file.exists():
                    with open(conf_file) as f:
                        conf = json.load(f)
                        confidence = conf.get('confidence_score')
                        ptm = conf.get('ptm')
                        iptm = conf.get('iptm')

                all_results.append({
                    'beta': beta,
                    'model_idx': model_idx,
                    'rmsd_sym': rmsd_sym,
                    'rmsd_asym': rmsd_asym,
                    'self_asym': self_asym,
                    'per_chain_asym': per_chain,
                    'com_dist': com_dist,
                    'confidence': confidence,
                    'ptm': ptm,
                    'iptm': iptm,
                    'n_atoms': n_sym,
                })

    if not all_results:
        print("No results found!")
        return None

    # Convert to arrays
    betas = np.array([r['beta'] for r in all_results])
    rmsd_syms = np.array([r['rmsd_sym'] for r in all_results])
    rmsd_asyms = np.array([r['rmsd_asym'] for r in all_results])
    self_asyms = np.array([r['self_asym'] for r in all_results])
    com_dists = np.array([r['com_dist'] for r in all_results])
    unique_betas = sorted(set(betas))

    print(f"\nAnalyzed {len(all_results)} structures across {len(unique_betas)} β targets")
    print(f"\n{'β':>6s} {'RMSD→1XML':>10s} {'RMSD→1XMM':>10s} {'Self-asym':>10s} {'COM dist':>10s}  {'n':>3s}")
    print("-" * 55)
    for b in unique_betas:
        mask = betas == b
        print(f"{b:6.1f} {rmsd_syms[mask].mean():10.2f} {rmsd_asyms[mask].mean():10.2f} "
              f"{self_asyms[mask].mean():10.2f} {com_dists[mask].mean():10.2f}  {mask.sum():3d}")

    # Classify hits
    # Asymmetric if self-asymmetry > 5 Å (ref is ~8 Å) and RMSD to 1XMM < 8 Å
    asym_mask = (self_asyms > 5) & (rmsd_asyms < 8)
    n_asym = asym_mask.sum()
    print(f"\nAsymmetric hits (self-asym > 5 Å & RMSD to 1XMM < 8 Å): {n_asym}/{len(all_results)}")

    best_idx = np.argmin(rmsd_asyms)
    best = all_results[best_idx]
    print(f"\n*** Best asymmetric match: β={best['beta']:.1f}, model {best['model_idx']}")
    print(f"    RMSD to 1XMM: {best['rmsd_asym']:.2f} Å, RMSD to 1XML: {best['rmsd_sym']:.2f} Å")
    print(f"    Self-asymmetry: {best['self_asym']:.2f} Å")
    if best['per_chain_asym']:
        for c, v in best['per_chain_asym'].items():
            print(f"    Chain {c} RMSD to 1XMM: {v:.2f} Å")

    # === Generate Figures ===
    fig, axes = plt.subplots(2, 3, figsize=(20, 12))
    fig.suptitle(f'DcpS ConforMix-Boltz: {len(all_results)} samples ({label})',
                 fontsize=16, fontweight='bold')

    # 1. RMSD vs β
    ax = axes[0, 0]
    for b in unique_betas:
        mask = betas == b
        ax.scatter(np.full(mask.sum(), b), rmsd_syms[mask], c='#2196F3', s=20, alpha=0.4)
        ax.scatter(np.full(mask.sum(), b), rmsd_asyms[mask], c='#FF5722', s=20, alpha=0.4)
    beta_means_sym = [rmsd_syms[betas == b].mean() for b in unique_betas]
    beta_means_asym = [rmsd_asyms[betas == b].mean() for b in unique_betas]
    ax.plot(unique_betas, beta_means_sym, 'o-', color='#2196F3', label='vs 1XML (sym)', linewidth=2, markersize=6)
    ax.plot(unique_betas, beta_means_asym, '^-', color='#FF5722', label='vs 1XMM (asym)', linewidth=2, markersize=6)
    ax.set_xlabel('β (RMSD target, Å)', fontsize=12)
    ax.set_ylabel('Whole Dimer RMSD (Å)', fontsize=12)
    ax.set_title('A. RMSD vs Steering Strength', fontsize=13, fontweight='bold')
    ax.legend(fontsize=10)
    ax.grid(alpha=0.15)

    # 2. 2D RMSD landscape
    ax = axes[0, 1]
    scatter = ax.scatter(rmsd_syms, rmsd_asyms, c=betas, cmap='viridis', s=40, alpha=0.7,
                         edgecolors='white', linewidth=0.3)
    ax.plot([0, 25], [0, 25], 'k--', alpha=0.3)
    ax.scatter([0], [rmsd_asyms.max()], c='blue', s=200, marker='*', zorder=5, label='1XML')
    ax.scatter([rmsd_syms.max()], [0], c='red', s=200, marker='*', zorder=5, label='1XMM')
    ax.set_xlabel('RMSD to 1XML (Å)', fontsize=12)
    ax.set_ylabel('RMSD to 1XMM (Å)', fontsize=12)
    ax.set_title('B. 2D RMSD Landscape', fontsize=13, fontweight='bold')
    plt.colorbar(scatter, ax=ax, label='β (Å)')
    ax.legend(fontsize=9)
    ax.grid(alpha=0.15)

    # 3. Self-asymmetry vs β
    ax = axes[0, 2]
    for b in unique_betas:
        mask = betas == b
        ax.scatter(np.full(mask.sum(), b), self_asyms[mask], c='#9C27B0', s=20, alpha=0.5)
    beta_means_sa = [self_asyms[betas == b].mean() for b in unique_betas]
    ax.plot(unique_betas, beta_means_sa, 'o-', color='#9C27B0', linewidth=2, markersize=6)
    ax.axhline(ref_sym_self, color='blue', linestyle='--', alpha=0.5, label=f'1XML ref ({ref_sym_self:.1f} Å)')
    ax.axhline(ref_asym_self, color='red', linestyle='--', alpha=0.5, label=f'1XMM ref ({ref_asym_self:.1f} Å)')
    ax.axhline(5, color='gray', linestyle=':', alpha=0.3, label='Asymmetric threshold')
    ax.set_xlabel('β (RMSD target, Å)', fontsize=12)
    ax.set_ylabel('Self-Asymmetry (Chain A vs B RMSD, Å)', fontsize=12)
    ax.set_title('C. Conformational Asymmetry', fontsize=13, fontweight='bold')
    ax.legend(fontsize=9)
    ax.grid(alpha=0.15)

    # 4. Per-chain RMSD to 1XMM
    ax = axes[1, 0]
    for cid, color in [('A', '#2196F3'), ('B', '#FF5722')]:
        vals = [r['per_chain_asym'].get(cid, np.nan) for r in all_results]
        b_vals = [r['beta'] for r in all_results]
        ax.scatter(b_vals, vals, c=color, s=20, alpha=0.5, label=f'Chain {cid}')
    ax.set_xlabel('β (RMSD target, Å)', fontsize=12)
    ax.set_ylabel('Per-Chain RMSD to 1XMM (Å)', fontsize=12)
    ax.set_title('D. Per-Chain RMSD to Asymmetric Ref', fontsize=13, fontweight='bold')
    ax.legend(fontsize=10)
    ax.grid(alpha=0.15)

    # 5. COM distance vs β
    ax = axes[1, 1]
    for b in unique_betas:
        mask = betas == b
        ax.scatter(np.full(mask.sum(), b), com_dists[mask], c='#009688', s=20, alpha=0.5)
    beta_means_com = [com_dists[betas == b].mean() for b in unique_betas]
    ax.plot(unique_betas, beta_means_com, 'o-', color='#009688', linewidth=2, markersize=6)
    ax.set_xlabel('β (RMSD target, Å)', fontsize=12)
    ax.set_ylabel('Inter-Chain COM Distance (Å)', fontsize=12)
    ax.set_title('E. Dimer COM Distance', fontsize=13, fontweight='bold')
    ax.grid(alpha=0.15)

    # 6. RMSD to 1XMM vs self-asymmetry (scatter)
    ax = axes[1, 2]
    scatter2 = ax.scatter(self_asyms, rmsd_asyms, c=betas, cmap='viridis', s=40, alpha=0.7,
                          edgecolors='white', linewidth=0.3)
    ax.axvline(5, color='gray', linestyle=':', alpha=0.3)
    ax.axhline(8, color='gray', linestyle=':', alpha=0.3)
    ax.set_xlabel('Self-Asymmetry (Chain A vs B RMSD, Å)', fontsize=12)
    ax.set_ylabel('RMSD to 1XMM (Å)', fontsize=12)
    ax.set_title('F. Asymmetry vs Reference Match', fontsize=13, fontweight='bold')
    plt.colorbar(scatter2, ax=ax, label='β (Å)')
    ax.grid(alpha=0.15)

    plt.tight_layout()
    fig_path = output_dir / f'{label}_analysis.png'
    plt.savefig(fig_path, dpi=150, bbox_inches='tight')
    plt.close()
    print(f"\nSaved figure: {fig_path}")

    # Save JSON
    json_results = {
        'protein': 'DcpS',
        'symmetric_ref': '1XML',
        'asymmetric_ref': '1XMM',
        'ref_self_asymmetry_sym': float(ref_sym_self),
        'ref_self_asymmetry_asym': float(ref_asym_self),
        'label': label,
        'n_samples': len(all_results),
        'n_beta_targets': len(unique_betas),
        'n_asymmetric_hits': int(n_asym),
        'summary_by_beta': {
            f'{b:.1f}': {
                'n': int((betas == b).sum()),
                'rmsd_sym_mean': float(rmsd_syms[betas == b].mean()),
                'rmsd_asym_mean': float(rmsd_asyms[betas == b].mean()),
                'self_asym_mean': float(self_asyms[betas == b].mean()),
                'self_asym_std': float(self_asyms[betas == b].std()),
                'com_dist_mean': float(com_dists[betas == b].mean()),
            }
            for b in unique_betas
        },
        'best_asymmetric': {
            'beta': float(best['beta']),
            'model_idx': best['model_idx'],
            'rmsd_asym': float(best['rmsd_asym']),
            'rmsd_sym': float(best['rmsd_sym']),
            'self_asym': float(best['self_asym']),
        },
        'all_samples': [
            {
                'beta': float(r['beta']),
                'model_idx': r['model_idx'],
                'rmsd_sym': float(r['rmsd_sym']),
                'rmsd_asym': float(r['rmsd_asym']),
                'self_asym': float(r['self_asym']),
                'com_dist': float(r['com_dist']),
                'per_chain_asym': {k: float(v) for k, v in r['per_chain_asym'].items()},
                'confidence': r['confidence'],
                'ptm': r['ptm'],
                'iptm': r['iptm'],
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
    parser = argparse.ArgumentParser(description='Analyze DcpS ConforMix results')
    parser.add_argument('--results-dir', required=True, help='Path to ConforMix results directory')
    parser.add_argument('--ref-dir', required=True, help='Directory with 1xml_symmetric.cif and 1xmm_asymmetric.cif')
    parser.add_argument('--output-dir', default='results/analysis', help='Output directory')
    parser.add_argument('--label', default='dcps_beta_scan', help='Label for output files')
    args = parser.parse_args()

    analyze_dcps(args.results_dir, args.ref_dir, args.output_dir, args.label)
