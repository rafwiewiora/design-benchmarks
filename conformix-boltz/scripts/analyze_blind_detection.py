#!/usr/bin/env python3
"""Can we identify asymmetric hits WITHOUT knowing 6OP0?

Tests whether internal structural metrics (COM distance std,
inter-chain COM distances, RMSD from reference) can distinguish
asymmetric from symmetric/disrupted structures.

This is critical for practical applications: if we can reliably
detect asymmetric hits without a ground truth, ConforMix-Boltz
becomes applicable to proteins where the asymmetric state is unknown.
"""

import json
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from sklearn.metrics import roc_auc_score, roc_curve

ANALYSIS_DIR = Path(__file__).parent.parent / "results" / "analysis"


def load_json(path):
    with open(path) as f:
        return json.load(f)


def main():
    # Collect all individual sample data
    all_samples = []

    # Gather from all experiment result files
    result_files = sorted(ANALYSIS_DIR.glob("*_results.json"))

    for path in result_files:
        data = load_json(path)
        if "all_samples" not in data:
            continue
        for sample in data["all_samples"]:
            all_samples.append(sample)

    if not all_samples:
        print("No sample-level data found!")
        return

    print(f"Total samples: {len(all_samples)}")

    # Classify as asymmetric (ground truth)
    for s in all_samples:
        s["is_asym"] = s["rmsd_asym"] < 5

    n_asym = sum(s["is_asym"] for s in all_samples)
    print(f"Asymmetric: {n_asym} ({n_asym/len(all_samples)*100:.1f}%)")
    print(f"Non-asymmetric: {len(all_samples)-n_asym}")

    # Test various blind metrics as classifiers
    metrics = {
        "COM distance std": [s.get("com_std", None) for s in all_samples],
        "RMSD from reference": [s.get("rmsd_sym", None) for s in all_samples],
    }

    # Also extract per-chain RMSD variance if available
    per_chain = []
    for s in all_samples:
        if "per_chain_rmsd_asym" in s:
            vals = list(s["per_chain_rmsd_asym"].values())
            if vals:
                per_chain.append(np.std(vals))
            else:
                per_chain.append(None)
        else:
            per_chain.append(None)

    labels = np.array([s["is_asym"] for s in all_samples])

    fig, axes = plt.subplots(2, 2, figsize=(14, 12))

    # Panel A: RMSD to symmetric ref distribution
    ax = axes[0, 0]
    rmsd_sym = np.array([s["rmsd_sym"] for s in all_samples])
    asym_vals = rmsd_sym[labels]
    noasym_vals = rmsd_sym[~labels]

    ax.hist(noasym_vals, bins=30, alpha=0.6, color='#c62828', label=f'Non-asymmetric (n={len(noasym_vals)})', density=True)
    ax.hist(asym_vals, bins=30, alpha=0.6, color='#2e7d32', label=f'Asymmetric (n={len(asym_vals)})', density=True)
    ax.set_xlabel('RMSD to 1TNF (Å)', fontsize=12)
    ax.set_ylabel('Density', fontsize=12)
    ax.set_title('A. RMSD to Symmetric Reference', fontsize=13, fontweight='bold')
    ax.legend(fontsize=9)
    ax.grid(alpha=0.15)

    # Perfect separation threshold
    if len(asym_vals) > 0 and len(noasym_vals) > 0:
        min_asym = np.min(asym_vals)
        max_noasym = np.max(noasym_vals)
        if min_asym > max_noasym:
            ax.axvline(min_asym, color='black', linestyle='--', alpha=0.5)
            ax.text(min_asym + 0.3, ax.get_ylim()[1] * 0.9, 'Perfect\nseparation!',
                   fontsize=8, color='black')

    # Panel B: COM distance std distribution
    ax = axes[0, 1]
    com_stds = np.array([s.get("com_std", 0) for s in all_samples])
    asym_com = com_stds[labels]
    noasym_com = com_stds[~labels]

    ax.hist(noasym_com, bins=30, alpha=0.6, color='#c62828', label='Non-asymmetric', density=True)
    ax.hist(asym_com, bins=30, alpha=0.6, color='#2e7d32', label='Asymmetric', density=True)
    ax.set_xlabel('COM Distance Std (Å)', fontsize=12)
    ax.set_ylabel('Density', fontsize=12)
    ax.set_title('B. Inter-Chain COM Distance Variability', fontsize=13, fontweight='bold')
    ax.legend(fontsize=9)
    ax.grid(alpha=0.15)

    # Panel C: 2D scatter (RMSD to 1TNF vs COM std)
    ax = axes[1, 0]
    ax.scatter(rmsd_sym[~labels], com_stds[~labels], c='#c62828', s=20, alpha=0.5, label='Non-asymmetric')
    ax.scatter(rmsd_sym[labels], com_stds[labels], c='#2e7d32', s=20, alpha=0.5, label='Asymmetric')
    ax.set_xlabel('RMSD to 1TNF (Å)', fontsize=12)
    ax.set_ylabel('COM Distance Std (Å)', fontsize=12)
    ax.set_title('C. 2D Feature Space', fontsize=13, fontweight='bold')
    ax.legend(fontsize=9)
    ax.grid(alpha=0.15)

    # Add decision boundary
    # RMSD to 1TNF > 20 Å is a strong indicator
    ax.axvline(20, color='gray', linestyle='--', alpha=0.3)
    ax.axhline(1.5, color='gray', linestyle='--', alpha=0.3)

    # Panel D: ROC curve for RMSD to 1TNF as classifier
    ax = axes[1, 1]

    # ROC for RMSD to 1TNF (higher = more likely asymmetric)
    fpr, tpr, thresholds = roc_curve(labels, rmsd_sym)
    auc = roc_auc_score(labels, rmsd_sym)
    ax.plot(fpr, tpr, color='#1565c0', linewidth=2, label=f'RMSD to 1TNF (AUC={auc:.3f})')

    # ROC for COM std (lower = more likely asymmetric, so negate)
    fpr2, tpr2, _ = roc_curve(labels, -com_stds)
    auc2 = roc_auc_score(labels, -com_stds)
    ax.plot(fpr2, tpr2, color='#e65100', linewidth=2, label=f'COM std (AUC={auc2:.3f})')

    ax.plot([0, 1], [0, 1], 'k--', alpha=0.3)
    ax.set_xlabel('False Positive Rate', fontsize=12)
    ax.set_ylabel('True Positive Rate', fontsize=12)
    ax.set_title('D. ROC Curves for Blind Detection', fontsize=13, fontweight='bold')
    ax.legend(fontsize=10, loc='lower right')
    ax.grid(alpha=0.15)

    plt.tight_layout()

    outpath = ANALYSIS_DIR / "blind_detection.png"
    fig.savefig(outpath, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"\nSaved: {outpath}")

    pdf_path = ANALYSIS_DIR / "blind_detection.pdf"
    fig.savefig(pdf_path, bbox_inches='tight', facecolor='white')
    print(f"Saved: {pdf_path}")
    plt.close()

    # Print classifier performance
    print("\n" + "=" * 60)
    print("BLIND DETECTION PERFORMANCE")
    print("=" * 60)

    # Simple threshold classifiers
    for threshold in [18, 19, 20, 21]:
        pred = rmsd_sym > threshold
        tp = np.sum(pred & labels)
        fp = np.sum(pred & ~labels)
        fn = np.sum(~pred & labels)
        tn = np.sum(~pred & ~labels)
        precision = tp / (tp + fp) if (tp + fp) > 0 else 0
        recall = tp / (tp + fn) if (tp + fn) > 0 else 0
        print(f"  RMSD to 1TNF > {threshold} Å: precision={precision:.3f}, "
              f"recall={recall:.3f} ({tp}TP, {fp}FP, {fn}FN, {tn}TN)")

    # COM std thresholds
    print()
    for threshold in [0.5, 1.0, 1.5, 2.0]:
        pred = com_stds < threshold
        tp = np.sum(pred & labels)
        fp = np.sum(pred & ~labels)
        fn = np.sum(~pred & labels)
        tn = np.sum(~pred & ~labels)
        precision = tp / (tp + fp) if (tp + fp) > 0 else 0
        recall = tp / (tp + fn) if (tp + fn) > 0 else 0
        print(f"  COM std < {threshold} Å: precision={precision:.3f}, "
              f"recall={recall:.3f} ({tp}TP, {fp}FP, {fn}FN, {tn}TN)")

    # Combined classifier
    print("\n  Combined (RMSD > 20 AND COM std < 1.5):")
    pred = (rmsd_sym > 20) & (com_stds < 1.5)
    tp = np.sum(pred & labels)
    fp = np.sum(pred & ~labels)
    fn = np.sum(~pred & labels)
    tn = np.sum(~pred & ~labels)
    precision = tp / (tp + fp) if (tp + fp) > 0 else 0
    recall = tp / (tp + fn) if (tp + fn) > 0 else 0
    print(f"    precision={precision:.3f}, recall={recall:.3f} "
          f"({tp}TP, {fp}FP, {fn}FN, {tn}TN)")


if __name__ == "__main__":
    main()
