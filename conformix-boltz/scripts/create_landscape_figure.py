#!/usr/bin/env python3
"""Create a 2D RMSD landscape figure showing symmetric and asymmetric basins.

Plots RMSD to 1TNF (symmetric) vs RMSD to 6OP0 (asymmetric) for all samples,
colored by β, to visualize the conformational exploration landscape.
"""

import json
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from pathlib import Path
from collections import defaultdict

ANALYSIS_DIR = Path(__file__).parent.parent / "results" / "analysis"


def load_json(path):
    with open(path) as f:
        return json.load(f)


def collect_all_data():
    """Collect all samples with both RMSD values."""
    all_points = []

    # Broad run
    path = ANALYSIS_DIR / "conformix_boltz_broad_results.json"
    if path.exists():
        data = load_json(path)
        for s in data["all_samples"]:
            all_points.append({
                "beta": s["beta"], "rmsd_sym": s["rmsd_sym"],
                "rmsd_asym": s["rmsd_asym"], "src": "broad"
            })

    # Aggressive run
    path = ANALYSIS_DIR / "conformix_boltz_aggressive_results.json"
    if path.exists():
        data = load_json(path)
        for s in data["all_samples"]:
            all_points.append({
                "beta": s["beta"], "rmsd_sym": s["rmsd_sym"],
                "rmsd_asym": s["rmsd_asym"], "src": "aggressive"
            })

    # Fine scan
    path = ANALYSIS_DIR / "conformix_boltz_fine_scan_results.json"
    if path.exists():
        data = load_json(path)
        for s in data["all_samples"]:
            all_points.append({
                "beta": s["beta"], "rmsd_sym": s["rmsd_sym"],
                "rmsd_asym": s["rmsd_asym"], "src": "fine"
            })

    # Multi-seed β=10
    for seed in range(1, 6):
        path = ANALYSIS_DIR / f"seed_{seed}_results.json"
        if path.exists():
            data = load_json(path)
            for s in data["all_samples"]:
                all_points.append({
                    "beta": 10.0, "rmsd_sym": s["rmsd_sym"],
                    "rmsd_asym": s["rmsd_asym"], "src": "multiseed"
                })

    # Broad-ref
    path = ANALYSIS_DIR / "conformix_boltz_broadref_results.json"
    if path.exists():
        data = load_json(path)
        for s in data["all_samples"]:
            all_points.append({
                "beta": s["beta"], "rmsd_sym": s["rmsd_sym"],
                "rmsd_asym": s["rmsd_asym"], "src": "broadref"
            })

    # Threshold scan
    for beta in [11, 12, 13, 14, 15]:
        for seed in range(1, 6):
            path = ANALYSIS_DIR / f"threshold_b{beta}_s{seed}_results.json"
            if path.exists():
                data = load_json(path)
                for s in data["all_samples"]:
                    all_points.append({
                        "beta": float(beta), "rmsd_sym": s["rmsd_sym"],
                        "rmsd_asym": s["rmsd_asym"], "src": "threshold"
                    })

    return all_points


def main():
    all_points = collect_all_data()
    print(f"Loaded {len(all_points)} data points")

    betas = np.array([p["beta"] for p in all_points])
    rmsd_sym = np.array([p["rmsd_sym"] for p in all_points])
    rmsd_asym = np.array([p["rmsd_asym"] for p in all_points])

    fig, ax = plt.subplots(figsize=(10, 8))

    # Custom colormap: blue (low β) → orange → green (high β)
    cmap = plt.cm.viridis

    # Sort by beta so high-beta points are drawn on top
    order = np.argsort(betas)

    scatter = ax.scatter(
        rmsd_sym[order], rmsd_asym[order],
        c=betas[order], cmap=cmap, s=30, alpha=0.65,
        edgecolors='white', linewidths=0.3, zorder=2
    )

    # Reference points
    ax.scatter([0], [21.7], c='#1565c0', s=250, marker='*', zorder=5,
              edgecolors='navy', linewidths=1)
    ax.text(0.8, 22.2, '1TNF\n(symmetric)', fontsize=9, color='#1565c0',
           fontweight='bold', ha='left')

    ax.scatter([21.7], [0], c='#c62828', s=250, marker='*', zorder=5,
              edgecolors='darkred', linewidths=1)
    ax.text(22.2, 0.8, '6OP0\n(asymmetric)', fontsize=9, color='#c62828',
           fontweight='bold', ha='left')

    # Diagonal
    ax.plot([0, 25], [0, 25], 'k--', alpha=0.15, linewidth=1)

    # Region annotations with boxes
    # Symmetric basin
    ax.add_patch(plt.Rectangle((0, 19), 3.5, 4, fill=False,
                               edgecolor='#1565c0', linewidth=2, linestyle='--', alpha=0.5))
    ax.text(1.75, 23.5, 'Symmetric\nbasin', fontsize=10, fontweight='bold',
           color='#1565c0', ha='center', alpha=0.7)

    # Asymmetric basin
    ax.add_patch(plt.Rectangle((19, 1.5), 4, 2, fill=False,
                               edgecolor='#2e7d32', linewidth=2, linestyle='--', alpha=0.5))
    ax.text(21, 4, 'Asymmetric\nbasin', fontsize=10, fontweight='bold',
           color='#2e7d32', ha='center', alpha=0.7)

    # Intermediate region
    ax.add_patch(plt.Circle((10, 18), 4, fill=False,
                            edgecolor='#e65100', linewidth=1.5, linestyle=':', alpha=0.4))
    ax.text(10, 13.5, 'Disrupted\nintermediates', fontsize=9, fontweight='bold',
           color='#e65100', ha='center', alpha=0.6)

    # Best structure annotation
    best_idx = np.argmin(rmsd_asym)
    ax.annotate(f'Best: {rmsd_asym[best_idx]:.2f} Å to 6OP0',
               xy=(rmsd_sym[best_idx], rmsd_asym[best_idx]),
               xytext=(rmsd_sym[best_idx] - 3, rmsd_asym[best_idx] + 3),
               arrowprops=dict(arrowstyle='->', color='#2e7d32', lw=1.5),
               fontsize=10, fontweight='bold', color='#2e7d32',
               bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.9,
                        edgecolor='#2e7d32'))

    # Colorbar
    cbar = plt.colorbar(scatter, ax=ax, shrink=0.8, pad=0.02)
    cbar.set_label('β (RMSD steering target, Å)', fontsize=11, fontweight='bold')

    ax.set_xlabel('RMSD to 1TNF (symmetric, Å)', fontsize=13, fontweight='bold')
    ax.set_ylabel('RMSD to 6OP0 (asymmetric, Å)', fontsize=13, fontweight='bold')
    ax.set_title('2D RMSD Landscape: Conformational Exploration by ConforMix-Boltz',
                fontsize=14, fontweight='bold')

    ax.set_xlim(-1, 25)
    ax.set_ylim(-1, 25)
    ax.set_aspect('equal')
    ax.grid(alpha=0.1)

    ax.text(0.98, 0.02, f'n = {len(all_points)} structures',
           transform=ax.transAxes, fontsize=9, color='gray', ha='right', va='bottom')

    plt.tight_layout()

    outpath = ANALYSIS_DIR / "paper_figure_landscape.png"
    fig.savefig(outpath, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {outpath}")

    pdf_path = ANALYSIS_DIR / "paper_figure_landscape.pdf"
    fig.savefig(pdf_path, bbox_inches='tight', facecolor='white')
    print(f"Saved: {pdf_path}")
    plt.close()


if __name__ == "__main__":
    main()
