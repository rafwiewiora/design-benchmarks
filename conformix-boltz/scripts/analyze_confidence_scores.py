#!/usr/bin/env python3
"""Analyze Boltz-2 confidence scores for asymmetric vs symmetric structures.

Tests whether confidence metrics (pTM, ipTM, pLDDT, ESS) differ
between asymmetric hits and failures. High confidence in asymmetric
structures would validate them as physically meaningful predictions.
"""

import json
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from collections import defaultdict

RESULTS_DIR = Path(__file__).parent.parent / "results"
ANALYSIS_DIR = RESULTS_DIR / "analysis"


def classify_sample(rmsd_to_6op0):
    if rmsd_to_6op0 < 5:
        return "asymmetric"
    elif rmsd_to_6op0 < 10:
        return "intermediate"
    else:
        return "non-asymmetric"


def collect_confidence_data():
    """Collect confidence scores with matching RMSD data from analysis JSONs."""
    # First, build a mapping from analysis results
    analysis_data = {}  # (experiment, model_idx) -> sample data
    for path in sorted(ANALYSIS_DIR.glob("*_results.json")):
        data = json.load(open(path))
        if "all_samples" not in data:
            continue
        for s in data["all_samples"]:
            key = (path.stem.replace("_results", ""), s.get("model_idx", -1))
            analysis_data[key] = s

    # Now find all confidence JSONs in result directories
    samples = []
    conf_dirs = [
        RESULTS_DIR / "conformix_boltz_fine_transition",
        RESULTS_DIR / "conformix_boltz_alpha_sensitivity",
        RESULTS_DIR / "conformix_boltz_tstart_sensitivity",
        RESULTS_DIR / "conformix_boltz_threshold",
    ]

    for base_dir in conf_dirs:
        if not base_dir.exists():
            continue
        for conf_path in sorted(base_dir.rglob("confidence_*.json")):
            try:
                conf = json.load(open(conf_path))
            except Exception:
                continue

            # Find matching analysis data
            # Try to get the RMSD from analysis results
            model_idx = int(conf_path.stem.split("_")[-1])
            parent = conf_path.parent

            # Get the RMSD to 6OP0 from analysis
            # We need to match this with the analysis results
            sample = {
                "confidence_score": conf.get("confidence_score"),
                "ptm": conf.get("ptm"),
                "iptm": conf.get("iptm"),
                "plddt": conf.get("complex_plddt"),
                "iplddt": conf.get("complex_iplddt"),
                "pde": conf.get("complex_pde"),
                "ipde": conf.get("complex_ipde"),
                "alpha": conf.get("alpha", 15.0),
                "beta": conf.get("beta"),
                "tstart": conf.get("tstart", 200),
                "rmsd_from_ref": conf.get("rmsd"),  # RMSD from symmetric ref
                "model_idx": model_idx,
                "source": str(conf_path),
            }

            # Extract ESS statistics
            ess_trace = conf.get("ess_trace", [])
            if ess_trace:
                sample["ess_min"] = min(ess_trace)
                sample["ess_mean"] = np.mean(ess_trace)
                sample["ess_final"] = ess_trace[-1] if ess_trace else None

            # Try to get chains_ptm
            chains_ptm = conf.get("chains_ptm", {})
            if chains_ptm:
                ptm_vals = [v for v in chains_ptm.values() if isinstance(v, (int, float))]
                if ptm_vals:
                    sample["chain_ptm_std"] = np.std(ptm_vals)
                    sample["chain_ptm_min"] = min(ptm_vals)

            samples.append(sample)

    return samples


def main():
    samples = collect_confidence_data()
    print(f"Total confidence records: {len(samples)}")

    if not samples:
        print("No confidence data found!")
        return

    # We can classify by RMSD from symmetric reference
    # RMSD > 20 from 1TNF-like ref → likely asymmetric
    # RMSD < 5 from ref → symmetric
    # Between → disrupted

    for s in samples:
        rmsd = s["rmsd_from_ref"]
        if rmsd is None:
            s["category"] = "unknown"
        elif rmsd > 18:
            s["category"] = "high_rmsd"  # likely asymmetric
        elif rmsd < 5:
            s["category"] = "low_rmsd"  # symmetric
        else:
            s["category"] = "mid_rmsd"  # disrupted/intermediate

    # Filter out unknowns
    samples = [s for s in samples if s["category"] != "unknown"]

    cats = defaultdict(list)
    for s in samples:
        cats[s["category"]].append(s)

    print(f"\nCategories (by RMSD from symmetric reference):")
    for cat, items in sorted(cats.items()):
        print(f"  {cat}: {len(items)} samples")

    # Compare confidence metrics
    fig, axes = plt.subplots(2, 3, figsize=(18, 10))

    metrics = [
        ("confidence_score", "Confidence Score"),
        ("ptm", "pTM Score"),
        ("iptm", "ipTM Score"),
        ("plddt", "Complex pLDDT"),
        ("ess_min", "Min ESS"),
        ("rmsd_from_ref", "RMSD from Symmetric Ref (Å)"),
    ]

    cat_colors = {
        "high_rmsd": "#2e7d32",
        "mid_rmsd": "#e65100",
        "low_rmsd": "#c62828",
    }
    cat_labels = {
        "high_rmsd": "Asymmetric (RMSD>18)",
        "mid_rmsd": "Disrupted (5-18)",
        "low_rmsd": "Symmetric (RMSD<5)",
    }

    for idx, (metric, label) in enumerate(metrics):
        ax = axes[idx // 3, idx % 3]

        for cat in ["low_rmsd", "mid_rmsd", "high_rmsd"]:
            if cat not in cats:
                continue
            vals = [s[metric] for s in cats[cat] if s.get(metric) is not None]
            if vals:
                ax.hist(vals, bins=20, alpha=0.5, color=cat_colors[cat],
                       label=f'{cat_labels[cat]} (n={len(vals)})', density=True)

        ax.set_xlabel(label, fontsize=11)
        ax.set_ylabel('Density', fontsize=11)
        ax.set_title(f'{"ABCDEF"[idx]}. {label}', fontsize=12, fontweight='bold')
        ax.legend(fontsize=8)
        ax.grid(alpha=0.15)

    plt.tight_layout()

    outpath = ANALYSIS_DIR / "confidence_analysis.png"
    fig.savefig(outpath, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"\nSaved: {outpath}")

    pdf_path = ANALYSIS_DIR / "confidence_analysis.pdf"
    fig.savefig(pdf_path, bbox_inches='tight', facecolor='white')
    print(f"Saved: {pdf_path}")
    plt.close()

    # Print statistics
    print("\n" + "=" * 70)
    print("CONFIDENCE SCORE COMPARISON")
    print("=" * 70)

    for metric, label in metrics[:5]:
        print(f"\n  {label}:")
        for cat in ["high_rmsd", "mid_rmsd", "low_rmsd"]:
            if cat not in cats:
                continue
            vals = [s[metric] for s in cats[cat] if s.get(metric) is not None]
            if vals:
                print(f"    {cat_labels[cat]:>25s}: {np.mean(vals):.4f} ± {np.std(vals):.4f}")

    # ESS analysis
    print("\n--- ESS Analysis ---")
    for cat in ["high_rmsd", "mid_rmsd", "low_rmsd"]:
        if cat not in cats:
            continue
        ess_mins = [s["ess_min"] for s in cats[cat] if s.get("ess_min") is not None]
        ess_means = [s["ess_mean"] for s in cats[cat] if s.get("ess_mean") is not None]
        if ess_mins:
            print(f"  {cat_labels[cat]:>25s}: min ESS={np.mean(ess_mins):.2f}±{np.std(ess_mins):.2f}, "
                  f"mean ESS={np.mean(ess_means):.2f}±{np.std(ess_means):.2f}")


if __name__ == "__main__":
    main()
