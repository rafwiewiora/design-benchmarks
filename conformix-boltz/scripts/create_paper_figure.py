#!/usr/bin/env python3
"""Create a clean, focused figure suitable for publication or presentation.

Single panel showing RMSD to 6OP0 vs β with mean ± std error bars,
highlighting the sharp phase transition at β=13.
"""

import json
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from collections import defaultdict

ANALYSIS_DIR = Path(__file__).parent.parent / "results" / "analysis"

def load_json(path):
    with open(path) as f:
        return json.load(f)

def collect_all_data():
    """Collect all sample-level data."""
    all_points = []

    # Broad run (β=0-10, 200 samples)
    data = load_json(ANALYSIS_DIR / "conformix_boltz_broad_results.json")
    for s in data["all_samples"]:
        all_points.append({"beta": s["beta"], "rmsd_asym": s["rmsd_asym"], "src": "broad"})

    # Aggressive run (β=0-25, 100 samples)
    data = load_json(ANALYSIS_DIR / "conformix_boltz_aggressive_results.json")
    for s in data["all_samples"]:
        all_points.append({"beta": s["beta"], "rmsd_asym": s["rmsd_asym"], "src": "aggressive"})

    # Fine scan (β=8.5-10.5, 180 samples)
    data = load_json(ANALYSIS_DIR / "conformix_boltz_fine_scan_results.json")
    for s in data["all_samples"]:
        all_points.append({"beta": s["beta"], "rmsd_asym": s["rmsd_asym"], "src": "fine"})

    # Multi-seed β=10
    for seed in range(1, 6):
        path = ANALYSIS_DIR / f"seed_{seed}_results.json"
        if path.exists():
            data = load_json(path)
            for s in data["all_samples"]:
                all_points.append({"beta": 10.0, "rmsd_asym": s["rmsd_asym"], "src": "multiseed"})

    # Broad-ref reuse
    path = ANALYSIS_DIR / "conformix_boltz_broadref_results.json"
    if path.exists():
        data = load_json(path)
        for s in data["all_samples"]:
            all_points.append({"beta": s["beta"], "rmsd_asym": s["rmsd_asym"], "src": "broadref"})

    # Threshold scan (β=11-15)
    for beta in [11, 12, 13, 14, 15]:
        for seed in range(1, 6):
            path = ANALYSIS_DIR / f"threshold_b{beta}_s{seed}_results.json"
            if path.exists():
                data = load_json(path)
                for s in data["all_samples"]:
                    all_points.append({"beta": float(beta), "rmsd_asym": s["rmsd_asym"], "src": "threshold"})

    return all_points

def main():
    all_points = collect_all_data()

    # Group by β (round to nearest 0.5)
    beta_groups = defaultdict(list)
    for p in all_points:
        b = round(p["beta"] * 2) / 2  # round to nearest 0.5
        beta_groups[b].append(p["rmsd_asym"])

    sorted_betas = sorted(beta_groups.keys())
    means = [np.mean(beta_groups[b]) for b in sorted_betas]
    stds = [np.std(beta_groups[b]) for b in sorted_betas]
    mins = [np.min(beta_groups[b]) for b in sorted_betas]
    counts = [len(beta_groups[b]) for b in sorted_betas]

    # Create figure
    fig, ax = plt.subplots(figsize=(12, 6))

    # Background regions
    ax.axvspan(-0.5, 6.5, alpha=0.06, color='blue', label='_nolegend_')
    ax.axvspan(6.5, 12.5, alpha=0.06, color='orange', label='_nolegend_')
    ax.axvspan(12.5, 26, alpha=0.06, color='green', label='_nolegend_')

    # Region labels
    ax.text(3, 24, 'Symmetric\nbasin', color='#1f77b4', fontsize=11, fontweight='bold',
            ha='center', alpha=0.7)
    ax.text(9.5, 24, 'Stochastic\nregime', color='#ff7f0e', fontsize=11, fontweight='bold',
            ha='center', alpha=0.7)
    ax.text(19, 24, 'Reliable\nasymmetric', color='#2ca02c', fontsize=11, fontweight='bold',
            ha='center', alpha=0.7)

    # Plot individual points
    for p in all_points:
        is_asym = p["rmsd_asym"] < 5
        color = '#2ca02c' if is_asym else '#888888'
        alpha = 0.6 if is_asym else 0.15
        size = 20 if is_asym else 8
        ax.scatter(p["beta"], p["rmsd_asym"], c=color, alpha=alpha, s=size, zorder=2, linewidths=0)

    # Plot mean ± std as connected line for non-asymmetric region
    non_asym_betas = [b for b, m in zip(sorted_betas, means) if m > 5]
    non_asym_means = [m for m in means if m > 5]

    # Plot mean for asymmetric region
    asym_betas = [b for b, m in zip(sorted_betas, means) if m < 5]
    asym_means = [m for m in means if m < 5]
    if asym_betas:
        ax.scatter(asym_betas, asym_means, c='#2ca02c', s=80, zorder=5, marker='D',
                  edgecolors='darkgreen', linewidths=1.5, label='Mean (asymmetric)')

    # Reference lines
    ax.axhline(y=5, color='red', linestyle='--', alpha=0.4, linewidth=1)
    ax.text(25.5, 5.3, '5 Å\nthreshold', color='red', alpha=0.4, fontsize=8, ha='right')

    # Vertical threshold line
    ax.axvline(x=12.5, color='green', linestyle=':', alpha=0.5, linewidth=2)
    ax.annotate('β = 13\nthreshold', xy=(12.5, 12), fontsize=10, fontweight='bold',
               color='green', alpha=0.7, ha='center',
               bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='green'))

    # Best RMSD annotation
    best_idx = np.argmin([p["rmsd_asym"] for p in all_points])
    best = all_points[best_idx]
    ax.annotate(f'Best: {best["rmsd_asym"]:.2f} Å',
               xy=(best["beta"], best["rmsd_asym"]),
               xytext=(best["beta"] + 2, best["rmsd_asym"] + 1.5),
               arrowprops=dict(arrowstyle='->', color='darkgreen', lw=1.5),
               fontsize=10, fontweight='bold', color='darkgreen',
               bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.9, edgecolor='darkgreen'))

    ax.set_xlabel('β (RMSD steering target, Å)', fontsize=13, fontweight='bold')
    ax.set_ylabel('RMSD to 6OP0 (Å)', fontsize=13, fontweight='bold')
    ax.set_title('ConforMix-Boltz: Sharp Phase Transition to Asymmetric TNFα Trimer',
                fontsize=14, fontweight='bold')

    ax.set_xlim(-0.5, 26)
    ax.set_ylim(0, 26)
    ax.grid(alpha=0.15)
    ax.legend(fontsize=10, loc='center left')

    # Add sample count annotation
    ax.text(0.98, 0.02, f'n = {len(all_points)} structures',
           transform=ax.transAxes, fontsize=9, color='gray',
           ha='right', va='bottom')

    plt.tight_layout()

    outpath = ANALYSIS_DIR / "paper_figure_phase_transition.png"
    fig.savefig(outpath, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {outpath}")

    # Also save as PDF for publication
    pdf_path = ANALYSIS_DIR / "paper_figure_phase_transition.pdf"
    fig.savefig(pdf_path, bbox_inches='tight', facecolor='white')
    print(f"Saved: {pdf_path}")

    plt.close()

if __name__ == "__main__":
    main()
