#!/usr/bin/env python3
"""
Reproduce Figure 1 panels A/B using ShapeTverskyIndex (protein-aligned)
as the similarity metric, and generate a scrollable HTML pair viewer.

Usage:
    python fig1_tversky.py
"""
import os, sys, json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ── Paths ─────────────────────────────────────────────────────────────────
DATA_DIR = Path("/Users/rafalwiewiora/Downloads/runs-n-poses/data/paper_data")
RPW_DIR  = Path("/Users/rafalwiewiora/repos/runs-n-poses_RPW")
TVERSKY_CSV = RPW_DIR / "all_tversky_scores.csv"
OUTPUT_DIR  = RPW_DIR / "figures"
VIEWER_DIR  = RPW_DIR / "pair_viewer"

RMSD_THRESHOLD = 2
TVERSKY_BINS = [0, 20, 30, 40, 50, 60, 70, 80, 100]

AF3_COLOR = (0.267, 0.005, 0.329)
PAPER_COLOR = (0.5, 0.5, 0.5)


# ── Data loading ──────────────────────────────────────────────────────────

def load_tversky():
    df = pd.read_csv(TVERSKY_CSV)
    print(f"Tversky scores: {len(df)} pairs")
    print(f"  Tversky: mean={df['tversky'].mean():.1f}, "
          f"std={df['tversky'].std():.1f}, range=[{df['tversky'].min():.0f}, {df['tversky'].max():.0f}]")
    return df


def load_af3_predictions():
    """Load AF3 predictions, pick top-ranked pose per system."""
    af3 = pd.read_csv(DATA_DIR / "predictions" / "af3.csv", low_memory=False)
    if "seed" not in af3.columns:
        af3["seed"] = 1
    if "lig_prot_chain_iptm_average_rmsd" not in af3.columns:
        af3["lig_prot_chain_iptm_average_rmsd"] = 1

    af3 = af3.rename(columns={"target": "system_id"})
    af3["group_key"] = af3["system_id"] + "__" + af3["ligand_instance_chain"]

    # Pick best prediction per group_key (by lddt_pli, then rmsd)
    af3 = (af3
           .sort_values(["lddt_pli", "rmsd"], ascending=[False, True])
           .groupby("group_key").head(1)
           .reset_index(drop=True))

    print(f"AF3 predictions: {len(af3)} systems")
    return af3[["group_key", "lddt_pli", "rmsd", "ligand_is_proper"]].copy()


def load_annotations():
    ann = pd.read_csv(DATA_DIR / "annotations.csv")
    return ann


def merge_data(tversky_df, af3_df, ann_df, max_align_rmsd=5.0):
    """Merge Tversky scores with AF3 predictions and annotations."""
    merged = tversky_df.merge(af3_df, on="group_key", how="inner")
    # Add annotation columns we need
    ann_cols = ["group_key", "ligand_ccd_code", "ligand_molecular_weight",
                "ligand_num_heavy_atoms", "sucos_shape", "sucos_shape_pocket_qcov",
                "ligand_is_proper"]
    ann_sub = ann_df[[c for c in ann_cols if c in ann_df.columns]].drop_duplicates("group_key")
    merged = merged.merge(ann_sub, on="group_key", how="left", suffixes=("", "_ann"))

    # Use annotation ligand_is_proper if available
    if "ligand_is_proper_ann" in merged.columns:
        merged["ligand_is_proper"] = merged["ligand_is_proper"].fillna(merged["ligand_is_proper_ann"])

    # Filter by alignment quality
    n_before = len(merged)
    if max_align_rmsd and "align_rmsd" in merged.columns:
        merged = merged[merged["align_rmsd"] <= max_align_rmsd].reset_index(drop=True)
        print(f"Alignment quality filter (RMSD <= {max_align_rmsd}Å): "
              f"{n_before} → {len(merged)} pairs (dropped {n_before - len(merged)})")

    # Define success (RMSD-only)
    merged["success"] = (merged["rmsd"] < RMSD_THRESHOLD).astype(int)

    n_proper = merged["ligand_is_proper"].sum() if "ligand_is_proper" in merged.columns else len(merged)
    print(f"Merged: {len(merged)} pairs ({n_proper} proper ligands)")
    print(f"  AF3 success (RMSD<{RMSD_THRESHOLD}): {merged['success'].mean()*100:.1f}%")
    return merged


# ── Plotting ──────────────────────────────────────────────────────────────

def plot_success_curve(df, ax, metric_col, success_col, bins, color, label,
                       marker='o', linestyle='-', bootstrap=True):
    """Plot success rate vs similarity with bootstrap CI."""
    bin_rates = []
    bin_sizes = []
    bin_cis = []

    for i in range(len(bins) - 1):
        mask = (df[metric_col] >= bins[i]) & (df[metric_col] < bins[i + 1])
        bin_df = df[mask]
        n = len(bin_df)
        bin_sizes.append(n)

        if n == 0:
            bin_rates.append(np.nan)
            bin_cis.append((np.nan, np.nan))
            continue

        rate = bin_df[success_col].mean() * 100
        bin_rates.append(rate)

        if bootstrap and n > 1:
            boot_means = []
            vals = bin_df[success_col].values.astype(float)
            for _ in range(1000):
                sample = np.random.choice(vals, size=n, replace=True)
                boot_means.append(sample.mean() * 100)
            bin_cis.append((np.percentile(boot_means, 2.5), np.percentile(boot_means, 97.5)))
        else:
            bin_cis.append((rate, rate))

    x = np.arange(len(bin_sizes))
    bin_cis = np.array(bin_cis)

    ax.plot(x, bin_rates, marker=marker, markersize=10, linestyle=linestyle,
            linewidth=2, color=color, label=label)
    if bootstrap:
        ax.fill_between(x, bin_cis[:, 0], bin_cis[:, 1], alpha=0.15, color=color)

    return bin_sizes


def make_figure1_ab(merged_df, output_path):
    """Create Figure 1 panels A & B using Tversky as similarity metric."""
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(16, 7))

    df = merged_df.copy()

    # Panel A: RMSD < 2Å
    bin_sizes = plot_success_curve(
        df, ax_a, 'tversky', 'success', TVERSKY_BINS,
        color=AF3_COLOR, label='AlphaFold3', marker='o')

    ax_a.set_ylabel("Success Rate (%)", fontsize=13, fontweight="bold")
    ax_a.set_xlabel("Shape Tversky Index (protein-aligned)", fontsize=13, fontweight="bold")
    ax_a.set_title("A)  RMSD < 2Å", fontsize=14, fontweight="bold",
                    loc='left')
    ax_a.set_xticks(range(len(TVERSKY_BINS) - 1))
    ax_a.set_xticklabels(
        [f"{TVERSKY_BINS[i]}-{TVERSKY_BINS[i+1]}\n(n={bin_sizes[i]:,})"
         for i in range(len(TVERSKY_BINS) - 1)], fontsize=10)
    ax_a.set_ylim(0, 100)
    ax_a.grid(True, linestyle='--', alpha=0.5)
    ax_a.spines['top'].set_visible(False)
    ax_a.spines['right'].set_visible(False)
    ax_a.legend(loc='upper left', frameon=False, fontsize=12)

    # Panel B: same metric, kept for comparison layout
    bin_sizes = plot_success_curve(
        df, ax_b, 'tversky', 'success', TVERSKY_BINS,
        color=AF3_COLOR, label='AlphaFold3', marker='o')

    ax_b.set_ylabel("Success Rate (%)", fontsize=13, fontweight="bold")
    ax_b.set_xlabel("Shape Tversky Index (protein-aligned)", fontsize=13, fontweight="bold")
    ax_b.set_title("B)  RMSD < 2Å", fontsize=14, fontweight="bold", loc='left')
    ax_b.set_xticks(range(len(TVERSKY_BINS) - 1))
    ax_b.set_xticklabels(
        [f"{TVERSKY_BINS[i]}-{TVERSKY_BINS[i+1]}\n(n={bin_sizes[i]:,})"
         for i in range(len(TVERSKY_BINS) - 1)], fontsize=10)
    ax_b.set_ylim(0, 100)
    ax_b.grid(True, linestyle='--', alpha=0.5)
    ax_b.spines['top'].set_visible(False)
    ax_b.spines['right'].set_visible(False)
    ax_b.legend(loc='upper left', frameon=False, fontsize=12)

    plt.tight_layout()
    fig.savefig(output_path, dpi=200, bbox_inches='tight')
    plt.close()
    print(f"Saved Figure 1 A/B → {output_path}")


def make_comparison_figure(merged_df, output_path):
    """Side-by-side: our Tversky vs paper's sucos_shape_pocket_qcov."""
    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(16, 7))

    df = merged_df.dropna(subset=['tversky', 'pq_sucos_shape_pcov']).copy()

    # Left: Tversky similarity
    plot_success_curve(df, ax_a, 'tversky', 'success', TVERSKY_BINS,
                       AF3_COLOR, 'AlphaFold3')
    ax_a.set_title("A)  Tversky (protein-aligned) — RMSD<2Å",
                    fontsize=11, fontweight='bold', loc='left')
    ax_a.set_xlabel("Shape Tversky Index (protein-aligned)", fontsize=11, fontweight='bold')
    ax_a.set_xticks(range(len(TVERSKY_BINS) - 1))
    ax_a.set_xticklabels([f"{TVERSKY_BINS[i]}-{TVERSKY_BINS[i+1]}"
                           for i in range(len(TVERSKY_BINS)-1)], fontsize=9)

    # Right: Paper's sucos_shape_pocket_qcov
    paper_bins = [0, 20, 30, 40, 50, 60, 70, 80, 100]
    plot_success_curve(df, ax_b, 'pq_sucos_shape_pcov', 'success', paper_bins,
                       PAPER_COLOR, 'AlphaFold3 (paper metric)')
    ax_b.set_title("B)  SuCOS-shape×pocket (paper) — RMSD<2Å",
                    fontsize=11, fontweight='bold', loc='left')
    ax_b.set_xlabel("SuCOS-shape × pocket coverage (paper)", fontsize=11, fontweight='bold')
    ax_b.set_xticks(range(len(paper_bins) - 1))
    ax_b.set_xticklabels([f"{paper_bins[i]}-{paper_bins[i+1]}"
                           for i in range(len(paper_bins)-1)], fontsize=9)

    for ax in (ax_a, ax_b):
        ax.set_ylim(0, 100)
        ax.grid(True, linestyle='--', alpha=0.5)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.set_ylabel("Success Rate (%)", fontsize=11, fontweight='bold')
        ax.legend(loc='upper left', frameon=False)

    plt.tight_layout()
    fig.savefig(output_path, dpi=200, bbox_inches='tight')
    plt.close()
    print(f"Saved comparison figure → {output_path}")


def make_scatter(merged_df, output_path):
    """Scatter: Tversky vs paper's sucos metrics, colored by success."""
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))

    df = merged_df.copy()
    success = df['success'] == 1
    fail = df['success'] == 0

    for ax, y_col, y_label in zip(axes,
        ['pq_sucos_protein', 'pq_sucos_shape', 'pq_sucos_shape_pcov'],
        ['sucos_protein', 'sucos_shape', 'sucos_shape×pocket_cov']):

        valid = df[['tversky', y_col, 'success']].dropna()
        s, f = valid['success'] == 1, valid['success'] == 0

        ax.scatter(valid.loc[f, 'tversky'], valid.loc[f, y_col],
                   c='#cc4444', alpha=0.3, s=15, label='Fail')
        ax.scatter(valid.loc[s, 'tversky'], valid.loc[s, y_col],
                   c='#2277bb', alpha=0.5, s=15, label='Success')

        r = valid['tversky'].corr(valid[y_col])
        ax.set_xlabel("Tversky (protein-aligned)", fontsize=11, fontweight='bold')
        ax.set_ylabel(y_label, fontsize=11, fontweight='bold')
        ax.set_title(f"r = {r:.3f}  (n={len(valid)})", fontsize=12)
        ax.plot([0, 100], [0, 100], '--', color='gray', alpha=0.5)
        ax.set_xlim(-2, 102)
        ax.set_ylim(-2, 102)
        ax.legend(loc='upper left', frameon=False, fontsize=10)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

    plt.tight_layout()
    fig.savefig(output_path, dpi=200, bbox_inches='tight')
    plt.close()
    print(f"Saved scatter → {output_path}")


def make_annotated_figure(merged_df, output_path):
    """Single-panel annotated version of Panel A highlighting the research question."""
    fig, ax = plt.subplots(figsize=(10, 7))

    df = merged_df.copy()

    bin_sizes = plot_success_curve(
        df, ax, 'tversky', 'success', TVERSKY_BINS,
        color=AF3_COLOR, label='AlphaFold3', marker='o')

    # Shaded region highlighting low-similarity zone (< 50 Tversky)
    ax.axvspan(-0.5, 3.5, alpha=0.10, color='#ef4444', zorder=0)

    # Annotation: the question is about variance within low-similarity bins —
    # some pairs with very different ligands succeed, others fail. Why?
    ax.annotate(
        'What distinguishes the\nsuccesses from the failures?',
        xy=(1.5, 15), xytext=(4.8, 15),
        fontsize=12, fontweight='bold', color='#1f2937',
        ha='center', va='center',
        bbox=dict(boxstyle='round,pad=0.5', facecolor='#fef3c7',
                  edgecolor='#f59e0b', linewidth=1.5),
        arrowprops=dict(arrowstyle='->', color='#f59e0b', linewidth=2.5,
                        connectionstyle='arc3,rad=0.15'))

    ax.set_ylabel("AF3 Success Rate (%)", fontsize=14, fontweight="bold")
    ax.set_xlabel("Shape Tversky Index (protein-aligned)", fontsize=14, fontweight="bold")
    ax.set_title("AlphaFold3 Accuracy vs. Ligand Similarity to Training Data",
                 fontsize=15, fontweight="bold", pad=12)
    ax.set_xticks(range(len(TVERSKY_BINS) - 1))
    ax.set_xticklabels(
        [f"{TVERSKY_BINS[i]}–{TVERSKY_BINS[i+1]}\n(n={bin_sizes[i]:,})"
         for i in range(len(TVERSKY_BINS) - 1)], fontsize=10)
    ax.set_ylim(0, 100)
    ax.grid(True, linestyle='--', alpha=0.4)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.legend(loc='upper left', frameon=False, fontsize=12)

    plt.tight_layout()
    fig.savefig(output_path, dpi=200, bbox_inches='tight')
    plt.close()
    print(f"Saved annotated figure → {output_path}")


# ── HTML Pair Viewer ──────────────────────────────────────────────────────

def update_viewer_pairs(merged_df):
    """Update pairs.json for the viewer (does NOT overwrite index.html)."""
    viewer_dir = VIEWER_DIR
    viewer_dir.mkdir(parents=True, exist_ok=True)

    lig_dir = RPW_DIR / "aligned_ligands"
    if not lig_dir.exists():
        print("No aligned_ligands/ directory — skipping viewer")
        return

    # Build original idx mapping (tversky desc) for stable structure file references
    orig_order = merged_df.sort_values('tversky', ascending=False).reset_index(drop=True)
    gk_to_struct_idx = {}
    for i, (_, row) in enumerate(orig_order.iterrows()):
        gk = row['group_key']
        safe_gk = gk.replace('/', '_')
        if (lig_dir / f"{safe_gk}_query.pdb").exists():
            gk_to_struct_idx[gk] = i + 1

    # Sort by paper metric ascending (least similar first)
    sorted_df = merged_df.dropna(subset=['pq_sucos_shape_pcov']).sort_values(
        'pq_sucos_shape_pcov').reset_index(drop=True)

    pairs = []
    for _, row in sorted_df.iterrows():
        gk = row['group_key']
        struct_idx = gk_to_struct_idx.get(gk)
        if struct_idx is None:
            continue
        pairs.append({
            'idx': len(pairs) + 1,
            'structure_idx': struct_idx,
            'query': row['query_system'],
            'target': row['target_system'],
            'tversky': round(row['tversky'], 1),
            'paper_score': round(row['pq_sucos_shape_pcov'], 1) if pd.notna(row.get('pq_sucos_shape_pcov')) else None,
            'align_rmsd': round(row['align_rmsd'], 2) if pd.notna(row.get('align_rmsd')) else None,
            'rmsd': round(row['rmsd'], 2) if pd.notna(row['rmsd']) else None,
            'lddt_pli': round(row['lddt_pli'], 3) if pd.notna(row['lddt_pli']) else None,
            'success': bool(row['success']),
            'group_key': gk,
        })

    with open(viewer_dir / "pairs.json", 'w') as f:
        json.dump(pairs, f, indent=1)

    print(f"Viewer: {len(pairs)} pairs → {viewer_dir}/pairs.json")


def _viewer_html(n_pairs):
    return f'''<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<title>Tversky Pair Viewer — Protein-Aligned Ligand Overlays</title>
<script src="https://3Dmol.org/build/3Dmol-min.js"></script>
<style>
* {{ margin:0; padding:0; box-sizing:border-box; }}
body {{ font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,sans-serif;
        background:#111827; color:#e5e7eb; }}
#header {{ padding:10px 16px; background:#1f2937;
           display:flex; align-items:center; gap:14px; flex-wrap:wrap; }}
#header h1 {{ font-size:15px; font-weight:700; white-space:nowrap; color:#60a5fa; }}
#nav {{ display:flex; align-items:center; gap:8px; }}
#nav button {{ background:#374151; color:#e5e7eb; border:1px solid #4b5563;
               padding:5px 14px; border-radius:4px; cursor:pointer; font-size:13px; }}
#nav button:hover {{ background:#4b5563; }}
#nav button:disabled {{ opacity:.3; }}
#counter {{ font-size:14px; color:#9ca3af; font-weight:600; min-width:80px; text-align:center; }}
#info {{ font-size:12px; color:#9ca3af; flex:1; min-width:300px; }}
.lbl {{ color:#60a5fa; font-weight:600; }}
.val {{ color:#d1d5db; font-family:monospace; font-size:11px; }}
.succ {{ color:#34d399; font-weight:700; }}
.fail {{ color:#f87171; font-weight:700; }}
#metrics {{ display:flex; gap:16px; font-size:13px; font-weight:600;
            padding:6px 16px; background:#1f2937; border-top:1px solid #374151; }}
.metric {{ padding:3px 10px; border-radius:12px; }}
.metric-tversky {{ background:#1e3a5f; color:#60a5fa; }}
.metric-rmsd {{ background:#1a3a2a; color:#34d399; }}
.metric-lddt {{ background:#3b1f4a; color:#c084fc; }}
.metric-status {{ font-size:14px; }}
#viewer-wrap {{ width:100vw; height:calc(100vh - 100px); position:relative; }}
#viewer {{ width:100%; height:100%; }}
#legend {{ position:absolute; bottom:10px; left:10px; background:rgba(0,0,0,.75);
           padding:8px 12px; border-radius:6px; font-size:12px; z-index:10; }}
.leg-row {{ display:flex; align-items:center; gap:6px; margin:2px 0; }}
.leg-sw {{ width:18px; height:3px; border-radius:1px; display:inline-block; }}
#loading {{ position:absolute; top:50%; left:50%; transform:translate(-50%,-50%);
            font-size:16px; color:#6b7280; z-index:20; }}
#jump {{ width:60px; text-align:center; background:#374151; color:#e5e7eb;
         border:1px solid #4b5563; border-radius:4px; font-size:13px; padding:4px; }}
</style>
</head>
<body>
<div id="header">
  <h1>Ligand Tversky Viewer</h1>
  <div id="nav">
    <button id="bp" onclick="go(-1)">&larr;</button>
    <input id="jump" type="number" min="1" max="{n_pairs}" value="1"
           onchange="goTo(this.value-1)">
    <span id="counter">/ {n_pairs}</span>
    <button id="bn" onclick="go(1)">&rarr;</button>
  </div>
  <div id="info">
    <span class="lbl">Q:</span> <span class="val" id="iq"></span> &nbsp;
    <span class="lbl">T:</span> <span class="val" id="it"></span>
  </div>
</div>
<div id="metrics">
  <span class="metric metric-tversky" id="m-tv">Tversky: —</span>
  <span class="metric metric-rmsd" id="m-rm">RMSD: —</span>
  <span class="metric metric-lddt" id="m-ld">LDDT-PLI: —</span>
  <span class="metric metric-status" id="m-st"></span>
</div>
<div id="viewer-wrap">
  <div id="loading">Loading…</div>
  <div id="viewer"></div>
  <div id="legend">
    <div class="leg-row"><span class="leg-sw" style="background:#06b6d4"></span> Query ligand</div>
    <div class="leg-row"><span class="leg-sw" style="background:#f59e0b"></span> Target ligand</div>
  </div>
</div>
<script>
let P=[],ci=0,V=null;
async function init(){{
  P=await(await fetch('pairs.json')).json();
  V=$3Dmol.createViewer('viewer',{{backgroundColor:'0x111827',antialias:true}});
  document.addEventListener('keydown',e=>{{
    if(e.key==='ArrowLeft')go(-1);
    else if(e.key==='ArrowRight')go(1);
  }});
  load(0);
}}
async function load(i){{
  if(i<0||i>=P.length)return;
  ci=i;const p=P[i];
  document.getElementById('loading').style.display='block';
  document.getElementById('jump').value=i+1;
  document.getElementById('iq').textContent=p.query;
  document.getElementById('it').textContent=p.target;
  document.getElementById('m-tv').textContent='Tversky: '+p.tversky;
  document.getElementById('m-rm').textContent='RMSD: '+(p.rmsd!=null?p.rmsd+'\\u00c5':'—');
  document.getElementById('m-ld').textContent='LDDT-PLI: '+(p.lddt_pli!=null?p.lddt_pli:'—');
  const st=document.getElementById('m-st');
  if(p.success){{st.textContent='\\u2713 Success';st.className='metric metric-status succ';}}
  else{{st.textContent='\\u2717 Fail';st.className='metric metric-status fail';}}
  document.getElementById('bp').disabled=(i===0);
  document.getElementById('bn').disabled=(i===P.length-1);
  V.removeAllModels();
  const base='structures/pair_'+p.idx+'_';
  const [ql,tl]=await Promise.all([
    fetch(base+'query_lig.pdb').then(r=>r.ok?r.text():null),
    fetch(base+'target_lig.pdb').then(r=>r.ok?r.text():null)]);
  if(tl){{const m=V.addModel(tl,'pdb');V.setStyle({{model:m}},{{stick:{{color:'0xf59e0b',radius:.18}}}});}}
  if(ql){{const m=V.addModel(ql,'pdb');V.setStyle({{model:m}},{{stick:{{color:'0x06b6d4',radius:.18}}}});}}
  V.zoomTo();V.render();
  document.getElementById('loading').style.display='none';
}}
function go(d){{load(ci+d);}}
function goTo(i){{load(Math.max(0,Math.min(P.length-1,i)));}}
init();
</script>
</body>
</html>'''


# ── Main ──────────────────────────────────────────────────────────────────

if __name__ == '__main__':
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    tversky_df = load_tversky()
    af3_df = load_af3_predictions()
    ann_df = load_annotations()
    merged = merge_data(tversky_df, af3_df, ann_df)

    # Figures
    make_figure1_ab(merged, OUTPUT_DIR / "fig1_tversky_ab.png")
    make_comparison_figure(merged, OUTPUT_DIR / "fig1_tversky_vs_paper.png")
    make_scatter(merged, OUTPUT_DIR / "tversky_vs_sucos_scatter.png")
    make_annotated_figure(merged, OUTPUT_DIR / "fig1_tversky_annotated.png")

    # Print bin statistics
    print("\n" + "=" * 70)
    print("Tversky bin statistics:")
    for i in range(len(TVERSKY_BINS) - 1):
        lo, hi = TVERSKY_BINS[i], TVERSKY_BINS[i + 1]
        mask = (merged['tversky'] >= lo) & (merged['tversky'] < hi)
        n = mask.sum()
        if n > 0:
            sr = merged.loc[mask, 'success'].mean() * 100
            print(f"  [{lo:3d}, {hi:3d}):  n={n:4d}  success(RMSD<2)={sr:5.1f}%")

    # Viewer pairs.json only (HTML is managed separately)
    update_viewer_pairs(merged)

    print(f"\nDone! Open {VIEWER_DIR}/index.html in a browser.")
