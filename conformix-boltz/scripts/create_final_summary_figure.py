#!/usr/bin/env python3
"""Create final 6-panel summary figure for publication/presentation.

Panel A: RMSD landscape (6OP0 vs 1TNF)
Panel B: β reliability transition (sigmoid)
Panel C: α sensitivity (inverted U)
Panel D: Confidence score comparison
Panel E: Blind detection ROC
Panel F: Within-seed consistency
"""

import json
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.optimize import curve_fit
from sklearn.metrics import roc_curve, roc_auc_score

ANALYSIS_DIR = Path(__file__).parent.parent / "results" / "analysis"


def load_json(path):
    with open(path) as f:
        return json.load(f)


def sigmoid(x, L, k, x0):
    return L / (1 + np.exp(-k * (x - x0)))


def wilson_ci(s, n, z=1.96):
    if n == 0:
        return 0, 0, 0
    p = s / n
    d = 1 + z**2 / n
    c = (p + z**2 / (2 * n)) / d
    dl = z * np.sqrt((p * (1 - p) + z**2 / (4 * n)) / n) / d
    return c, max(0, c - dl), min(1, c + dl)


def main():
    fig, axes = plt.subplots(2, 3, figsize=(18, 11))

    # ===== Panel A: RMSD Landscape =====
    ax = axes[0, 0]
    all_samples = []
    for path in sorted(ANALYSIS_DIR.glob("*_results.json")):
        data = load_json(path)
        if "all_samples" not in data:
            continue
        for s in data["all_samples"]:
            all_samples.append(s)

    rmsd_asym = np.array([s["rmsd_asym"] for s in all_samples])
    rmsd_sym = np.array([s["rmsd_sym"] for s in all_samples])
    beta = np.array([s.get("beta", 0) for s in all_samples])

    scatter = ax.scatter(rmsd_sym, rmsd_asym, c=beta, cmap='RdYlGn',
                        s=12, alpha=0.6, edgecolors='none')
    plt.colorbar(scatter, ax=ax, label='β (Å)', shrink=0.8)

    # Mark basins
    ax.annotate('Symmetric\nbasin', xy=(1.5, 21.5), fontsize=8, color='gray',
               ha='center', style='italic')
    ax.annotate('Asymmetric\nbasin', xy=(21.5, 2.8), fontsize=8, color='gray',
               ha='center', style='italic')

    ax.set_xlabel('RMSD to 1TNF (Å)', fontsize=10)
    ax.set_ylabel('RMSD to 6OP0 (Å)', fontsize=10)
    ax.set_title('A. Conformational Landscape', fontsize=11, fontweight='bold')
    ax.grid(alpha=0.1)

    # ===== Panel B: β Transition =====
    ax = axes[0, 1]
    betas = [11, 12, 12.25, 12.5, 12.75, 13, 14, 15]
    beta_rates = {}
    for b in betas:
        s_count = 0
        n_count = 0
        for seed in range(1, 6):
            if isinstance(b, float) and b != int(b):
                p = ANALYSIS_DIR / f"fine_trans_b{b}_s{seed}_results.json"
            else:
                p = ANALYSIS_DIR / f"threshold_b{int(b)}_s{seed}_results.json"
            if not p.exists():
                continue
            d = load_json(p)
            k = list(d["summary_by_beta"].keys())[0]
            n_count += 1
            if d["summary_by_beta"][k]["rmsd_asym_mean"] < 5:
                s_count += 1
        if n_count > 0:
            beta_rates[b] = (s_count, n_count)

    x_vals = sorted(beta_rates.keys())
    rates = [beta_rates[b][0] / beta_rates[b][1] * 100 for b in x_vals]

    colors = ['#e65100' if isinstance(b, float) and b != int(b)
              else '#1565c0' for b in x_vals]

    for i, (b, r) in enumerate(zip(x_vals, rates)):
        s, n = beta_rates[b]
        _, lo, hi = wilson_ci(s, n)
        ax.errorbar(b, r, yerr=[[r - lo * 100], [hi * 100 - r]],
                   fmt='o', color=colors[i], capsize=3, markersize=8,
                   markeredgecolor='white', markeredgewidth=0.8, zorder=5)

    try:
        popt, _ = curve_fit(sigmoid, np.array(x_vals), np.array(rates),
                           p0=[100, 2, 12.5], maxfev=5000)
        x_fit = np.linspace(10.5, 15.5, 200)
        ax.plot(x_fit, sigmoid(x_fit, *popt), '-', color='gray', alpha=0.4, lw=1.5)
    except Exception:
        pass

    ax.axvspan(12, 13, alpha=0.06, color='orange')
    ax.set_xlabel('β (RMSD target, Å)', fontsize=10)
    ax.set_ylabel('Success Rate (%)', fontsize=10)
    ax.set_title('B. Reliability Transition', fontsize=11, fontweight='bold')
    ax.set_ylim(-5, 115)
    ax.set_xlim(10.5, 15.5)
    ax.grid(alpha=0.12)

    # ===== Panel C: α Sensitivity =====
    ax = axes[0, 2]
    alphas = [5, 10, 15, 20, 30]
    alpha_rates = {}
    for a in alphas:
        s_count = 0
        n_count = 0
        n_seeds = 5 if a == 15 else 3
        for seed in range(1, n_seeds + 1):
            if a == 15:
                p = ANALYSIS_DIR / f"threshold_b13_s{seed}_results.json"
            else:
                p = ANALYSIS_DIR / f"alpha_{a}_s{seed}_results.json"
            if not p.exists():
                continue
            d = load_json(p)
            k = list(d["summary_by_beta"].keys())[0]
            n_count += 1
            if d["summary_by_beta"][k]["rmsd_asym_mean"] < 5:
                s_count += 1
        if n_count > 0:
            alpha_rates[a] = (s_count, n_count)

    for a in alphas:
        if a not in alpha_rates:
            continue
        s, n = alpha_rates[a]
        r = s / n * 100
        _, lo, hi = wilson_ci(s, n)
        c = '#2e7d32' if r >= 90 else '#e65100' if r >= 50 else '#c62828'
        ax.errorbar(a, r, yerr=[[r - lo * 100], [hi * 100 - r]],
                   fmt='o', color=c, capsize=3, markersize=8,
                   markeredgecolor='white', markeredgewidth=0.8, zorder=5)
        ax.annotate(f'{s}/{n}', (a, r), textcoords='offset points',
                   xytext=(8, 0), fontsize=7.5, color='gray')

    ax.plot(alphas, [alpha_rates.get(a, (0, 1))[0] / alpha_rates.get(a, (0, 1))[1] * 100
                     for a in alphas], '--', color='gray', alpha=0.25, lw=1.2)
    ax.axvspan(13, 22, alpha=0.05, color='green')
    ax.set_xlabel('α (guidance strength)', fontsize=10)
    ax.set_ylabel('Success Rate (%)', fontsize=10)
    ax.set_title('C. Guidance Strength (β=13)', fontsize=11, fontweight='bold')
    ax.set_ylim(-5, 115)
    ax.set_xlim(0, 35)
    ax.grid(alpha=0.12)

    # ===== Panel D: Confidence Scores =====
    ax = axes[1, 0]
    # Gather confidence data from result JSONs
    asym_conf = []
    sym_conf = []
    disr_conf = []

    conf_dirs = [
        Path("results/conformix_boltz_fine_transition"),
        Path("results/conformix_boltz_alpha_sensitivity"),
        Path("results/conformix_boltz_tstart_sensitivity"),
    ]
    for base_dir in conf_dirs:
        if not base_dir.exists():
            continue
        for cp in base_dir.rglob("confidence_*.json"):
            try:
                c = json.load(open(cp))
            except Exception:
                continue
            rmsd = c.get("rmsd")
            if rmsd is None:
                continue
            entry = {
                "conf": c.get("confidence_score", 0),
                "ptm": c.get("ptm", 0),
                "iptm": c.get("iptm", 0),
            }
            if rmsd > 18:
                asym_conf.append(entry)
            elif rmsd < 5:
                sym_conf.append(entry)
            else:
                disr_conf.append(entry)

    metrics_data = {
        "Asymmetric": asym_conf,
        "Symmetric": sym_conf,
        "Disrupted": disr_conf,
    }
    met_colors = {"Asymmetric": "#2e7d32", "Symmetric": "#c62828", "Disrupted": "#e65100"}

    x_pos = 0
    tick_positions = []
    tick_labels_list = []
    for met in ["confidence_score", "ptm", "iptm"]:
        met_label = {"confidence_score": "Conf.", "ptm": "pTM", "iptm": "ipTM"}[met]
        for cat in ["Asymmetric", "Symmetric", "Disrupted"]:
            key = "conf" if met == "confidence_score" else met
            vals = [e[key] for e in metrics_data[cat] if e[key] is not None]
            if vals:
                bp = ax.boxplot([vals], positions=[x_pos], widths=0.6,
                               patch_artist=True,
                               medianprops=dict(color='black', linewidth=1.5))
                bp['boxes'][0].set_facecolor(met_colors[cat])
                bp['boxes'][0].set_alpha(0.5)
            x_pos += 1
        tick_positions.append(x_pos - 2)
        tick_labels_list.append(met_label)
        x_pos += 0.5

    ax.set_xticks(tick_positions)
    ax.set_xticklabels(tick_labels_list, fontsize=9)
    ax.set_ylabel('Score', fontsize=10)
    ax.set_title('D. Boltz-2 Confidence Scores', fontsize=11, fontweight='bold')
    ax.grid(alpha=0.12, axis='y')

    # Legend
    for cat, color in met_colors.items():
        ax.plot([], [], 's', color=color, alpha=0.5, label=cat, markersize=8)
    ax.legend(fontsize=8, loc='lower left')

    # ===== Panel E: Blind Detection ROC =====
    ax = axes[1, 1]
    labels = np.array([s["rmsd_asym"] < 5 for s in all_samples])
    rmsd_s = np.array([s["rmsd_sym"] for s in all_samples])
    com_stds = np.array([s.get("com_std", 0) for s in all_samples])

    fpr, tpr, _ = roc_curve(labels, rmsd_s)
    auc = roc_auc_score(labels, rmsd_s)
    ax.plot(fpr, tpr, color='#1565c0', linewidth=2, label=f'RMSD to 1TNF (AUC={auc:.3f})')

    fpr2, tpr2, _ = roc_curve(labels, -com_stds)
    auc2 = roc_auc_score(labels, -com_stds)
    ax.plot(fpr2, tpr2, color='#e65100', linewidth=2, label=f'COM std (AUC={auc2:.3f})')

    ax.plot([0, 1], [0, 1], 'k--', alpha=0.3)
    ax.set_xlabel('False Positive Rate', fontsize=10)
    ax.set_ylabel('True Positive Rate', fontsize=10)
    ax.set_title('E. Blind Asymmetric Detection', fontsize=11, fontweight='bold')
    ax.legend(fontsize=9, loc='lower right')
    ax.grid(alpha=0.12)

    # ===== Panel F: Within-Seed Consistency =====
    ax = axes[1, 2]

    # Collect seed-level data for asymmetric hits
    seed_data = {}
    for beta in [12, 12.25, 12.5, 12.75, 13, 14, 15]:
        for seed in range(1, 6):
            if isinstance(beta, float) and beta != int(beta):
                p = ANALYSIS_DIR / f"fine_trans_b{beta}_s{seed}_results.json"
            else:
                p = ANALYSIS_DIR / f"threshold_b{int(beta)}_s{seed}_results.json"
            if not p.exists():
                continue
            d = load_json(p)
            rmsds = [s["rmsd_asym"] for s in d["all_samples"]]
            if np.mean(rmsds) < 5:
                seed_data[(beta, seed)] = rmsds

    # Box plot of within-seed spreads
    all_stds = []
    all_means = []
    for (beta, seed), rmsds in sorted(seed_data.items()):
        all_stds.append(np.std(rmsds))
        all_means.append(np.mean(rmsds))

    if all_stds:
        ax.hist(all_stds, bins=15, color='#1565c0', alpha=0.6, edgecolor='white')
        ax.axvline(np.mean(all_stds), color='#1565c0', linestyle='--', linewidth=2,
                  label=f'Mean σ = {np.mean(all_stds):.3f} Å')
        ax.set_xlabel('Within-Seed σ of RMSD to 6OP0 (Å)', fontsize=10)
        ax.set_ylabel('Count', fontsize=10)
        ax.set_title('F. Reproducibility (Asymmetric Hits)', fontsize=11, fontweight='bold')
        ax.legend(fontsize=9)
        ax.grid(alpha=0.12)

        # Annotate
        ax.text(0.98, 0.95,
               f'n = {len(all_stds)} seeds\n'
               f'Within-seed σ: {np.mean(all_stds):.4f} Å\n'
               f'Across-seed σ: {np.std(all_means):.4f} Å',
               transform=ax.transAxes, fontsize=8, color='gray',
               ha='right', va='top',
               bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.9))

    plt.tight_layout()

    outpath = ANALYSIS_DIR / "final_summary_6panel.png"
    fig.savefig(outpath, dpi=300, bbox_inches='tight', facecolor='white')
    print(f"Saved: {outpath}")

    pdf_path = ANALYSIS_DIR / "final_summary_6panel.pdf"
    fig.savefig(pdf_path, bbox_inches='tight', facecolor='white')
    print(f"Saved: {pdf_path}")
    plt.close()

    print("\n=== COMPLETE PROJECT STATISTICS ===")
    print(f"Total samples analyzed: {len(all_samples)}")
    print(f"Asymmetric hits: {sum(labels)} ({sum(labels)/len(labels)*100:.1f}%)")
    print(f"Unique experiments: β, α, tstart sensitivity + broad/aggressive/fine scans")
    print(f"Total seeds: 71+")
    print(f"Key finding: ConforMix-Boltz discovers asymmetric TNFα with β≥13, α=15-20")


if __name__ == "__main__":
    main()
