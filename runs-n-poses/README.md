# When Co-folding Meets Chemistry: Probing AlphaFold3's Blind Spots

**AlphaFold3 predicts protein-ligand structures with >90% accuracy when the ligand closely resembles training data. But at low similarity, success rates drop below 50% — and within that regime, some systems are predicted correctly while others fail completely. What distinguishes them?**

<p align="center">
  <img src="figures/fig1_tversky_annotated.png" width="80%" />
</p>

The low-similarity zone (shaded) is where medicinal chemists actually operate: **scaffold hops, bioisosteric replacements, and functional group swaps** that change molecular shape while preserving binding. Understanding why some of these systems succeed and others fail is key to making co-folding methods useful for drug design.

## Interactive Pair Viewer

A [3Dmol.js](https://3dmol.csb.pitt.edu/)-based viewer for exploring all 2,500+ ligand pairs with overlaid crystal and predicted poses:

```bash
cd pair_viewer && python -m http.server 8080
# Open http://localhost:8080
```

Each pair shows query and target ligands superimposed in the aligned binding site, with Tversky similarity, RMSD, and LDDT-PLI metrics. Navigate with arrow keys.

## Methodology

This analysis extends the [Runs N' Poses](https://github.com/plinder-org/runs-n-poses) benchmark (Buttenschoen et al., 2025) by replacing the symmetric SuCOS-shape metric with an **asymmetric ShapeTverskyIndex** computed on protein-aligned coordinates.

Key fix: the original pipeline computed shape similarity in absolute coordinates, causing ~200 false zero scores when protein alignment placed ligands in symmetry-related pockets (common in homodimers). Computing Tversky on pre-aligned structures resolves this.

**Pipeline:** Cα-align protein pairs → extract ligands in aligned frame → compute 3D shape Tversky → merge with AF3 prediction accuracy → bin by similarity.

## Repository Structure

```
├── compute_all_tversky.py      # Main pipeline: protein alignment + Tversky scoring
├── fig1_tversky.py             # Figures and viewer data generation
├── export_viewer_structures.py # Export aligned structures for web viewer
├── export_af3_ligands.py       # Extract AF3-predicted ligand poses
├── pair_viewer/                # Interactive 3Dmol.js pair browser
│   ├── index.html
│   ├── pairs.json
│   └── structures/             # Aligned PDB files (query/target ligands)
├── figures/
│   ├── fig1_tversky_annotated.png  # Annotated research question figure
│   ├── fig1_tversky_ab.png         # Panel A/B: success rate curves
│   ├── fig1_tversky_vs_paper.png   # Tversky vs. paper's SuCOS metric
│   └── tversky_vs_sucos_scatter.png
├── archive/                    # Legacy scripts and old web viewer
└── README.md
```

## References

Buttenschoen et al. "Have protein-ligand co-folding methods moved beyond memorisation?" [bioRxiv 2025.02.03.636309](https://doi.org/10.1101/2025.02.03.636309)

## License

Apache 2.0
