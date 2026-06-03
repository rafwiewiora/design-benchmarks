#!/usr/bin/env python3
"""Print all key results from the ConforMix-Boltz TNFα project."""

import json
from pathlib import Path

ANALYSIS_DIR = Path(__file__).parent.parent / "results" / "analysis"


def load_json(path):
    with open(path) as f:
        return json.load(f)


def main():
    print("=" * 70)
    print("  ConforMix-Boltz: TNFα Asymmetric State Discovery - Key Results")
    print("=" * 70)

    # Load per-chain summary
    per_chain = load_json(ANALYSIS_DIR / "per_chain_rmsd_summary.json")

    print(f"\n  Total structures analyzed:  {per_chain['n_total']}")
    print(f"  Asymmetric hits (< 5 Å):   {per_chain['n_asymmetric']}")

    best = per_chain['best_structure']
    print(f"\n  Best structure:")
    print(f"    β = {best['beta']}, seed = {best['seed']}, model = {best['model_idx']}")
    print(f"    Trimer RMSD to 6OP0:     {best['rmsd_asym']:.3f} Å")
    print(f"    Chain A RMSD to 6OP0:    {best['per_chain']['A']:.3f} Å")
    print(f"    Chain B RMSD to 6OP0:    {best['per_chain']['B']:.3f} Å")
    print(f"    Chain C RMSD to 6OP0:    {best['per_chain']['C']:.3f} Å")

    stats = per_chain['per_chain_stats']
    print(f"\n  Per-chain RMSD (n={per_chain['n_asymmetric']} hits):")
    for chain in ['A', 'B', 'C']:
        s = stats[chain]
        print(f"    Chain {chain}: {s['mean']:.3f} ± {s['std']:.3f} Å "
              f"(range: {s['min']:.3f}–{s['max']:.3f})")

    print(f"\n  Threshold scan (5 seeds per β):")
    print(f"    {'β':>4s}  {'Success':>10s}  {'Rate':>6s}")
    print(f"    {'—'*4}  {'—'*10}  {'—'*6}")
    threshold = {10: (0, 5), 11: (0, 5), 12: (1, 5), 13: (5, 5), 14: (5, 5), 15: (4, 5)}
    for beta, (succ, total) in sorted(threshold.items()):
        rate = succ / total * 100
        marker = " ← reliable" if rate >= 80 else ""
        print(f"    {beta:>4d}  {succ}/{total:>8d}  {rate:>5.0f}%{marker}")

    print(f"\n  Methods comparison:")
    print(f"    {'Method':<25s}  {'Finds asym?':>12s}  {'Best RMSD':>10s}")
    print(f"    {'—'*25}  {'—'*12}  {'—'*10}")
    print(f"    {'ConforMix-Boltz':<25s}  {'YES (135/745)':>12s}  {'2.58 Å':>10s}")
    print(f"    {'BioEmu v1.2 (unbiased)':<25s}  {'No':>12s}  {'21.3 Å':>10s}")
    print(f"    {'ConforMix-BioEmu v0.1.6':<25s}  {'No':>12s}  {'26.0 Å':>10s}")
    print(f"    {'Boltz-2 (no template)':<25s}  {'No':>12s}  {'~10 Å':>10s}")

    print(f"\n  Figures generated:")
    for fig in sorted(ANALYSIS_DIR.glob("paper_figure_*.png")):
        print(f"    {fig.name}")
    for fig in sorted(ANALYSIS_DIR.glob("*comparison*.png")):
        print(f"    {fig.name}")
    print(f"    per_chain_rmsd_analysis.png")

    print(f"\n  Recommendation: Use β ≥ 13 Å for reliable discovery (~7 min on A100)")
    print("=" * 70)


if __name__ == "__main__":
    main()
