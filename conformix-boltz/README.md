# ConforMix-Boltz

**Physics-informed guidance for protein structure prediction diffusion models.**

ConforMix-Boltz steers diffusion-based structure prediction models toward design-relevant protein conformations at inference time — without retraining. The core idea: transfer enhanced-sampling concepts (umbrella sampling, metadynamics) into the denoising process of generative models, creating guiding potentials that direct conformational exploration.

<p align="center">
  <img src="figures/paper_figure_landscape.png" width="48%" />
  <img src="figures/paper_figure_phase_transition.png" width="48%" />
</p>
<p align="center">
  <em>Left:</em> Conformational landscape explored by ConforMix-Boltz on TNF-alpha, traversing from the symmetric basin through disrupted intermediates to the asymmetric target. <em>Right:</em> Sharp phase transition in guidance strength — beyond a critical threshold, predictions reliably shift from symmetric to asymmetric.
</p>

---

## Method

Standard structure prediction models (AlphaFold, Boltz, ESMFold) predict a single dominant conformation — typically the most stable or most represented state in training data. For homo-oligomeric proteins, this means predicting symmetric structures even when functionally relevant asymmetric states exist.

ConforMix-Boltz introduces RMSD-based guiding potentials into the reverse diffusion process of [Boltz](https://github.com/jwohlwend/boltz). At each denoising step, the model's score function is augmented with a gradient term that biases the trajectory away from a reference structure (e.g., the symmetric prediction) by a target RMSD:

- **Beta (β)**: Target RMSD from the symmetric reference — controls *how far* to push
- **Alpha (α)**: Guidance strength — controls *how hard* to push
- **t_start**: Diffusion timestep where guidance begins — controls *when* to intervene

This is directly analogous to umbrella sampling in molecular dynamics, where a harmonic bias potential is applied along a collective variable to enhance sampling of rare conformational states.

## Key Results

**TNF-alpha trimer** — a symmetric homotrimer with a known but rarely predicted asymmetric state (PDB: 6OP0):
- Guidance reveals a **sharp phase transition** at β ≈ 12.5 Å, with a sigmoid transition from 0% to >90% success rate over a narrow 1 Å window
- Best asymmetric structure: **2.58 Å RMSD** to the experimental asymmetric reference
- **Blind detection** of asymmetric hits using symmetry-based metrics alone (no reference structure needed) achieves near-perfect classification

**DcpS homodimer** — validation on a second system:
- **0.93 Å RMSD** to the known asymmetric state at optimal guidance
- 84% success rate, confirming transferability across protein architectures

<p align="center">
  <img src="figures/generalizability_comparison.png" width="70%" />
</p>
<p align="center">
  <em>Cross-system comparison showing ConforMix-Boltz generalizes across homo-oligomeric architectures.</em>
</p>

## Repository Structure

```
conformix-boltz/
├── scripts/
│   ├── analyze_conformix_results.py     # TNF-alpha analysis pipeline
│   ├── analyze_dcps_results.py          # DcpS analysis pipeline
│   ├── analyze_blind_detection.py       # Reference-free hit detection (ROC)
│   ├── analyze_confidence_scores.py     # Boltz confidence score analysis
│   ├── create_paper_figure.py           # Phase transition figure
│   ├── create_landscape_figure.py       # RMSD landscape figure
│   ├── create_final_summary_figure.py   # Multi-panel summary
│   └── print_key_results.py            # Summary statistics
├── figures/                             # Publication figures
└── README.md
```

## Future Directions

This is an active research project. Planned and in-progress experiments:

**Generalized guiding potentials.** The current RMSD-based potential is the simplest possible collective variable. We're building guidance modules for:
- **Contact map potentials** — steer toward or away from specific inter-residue contacts
- **Distance matrix potentials** — bias full pairwise distance distributions
- **Learned collective variables** — use variational autoencoders or diffusion maps to discover and target slow degrees of freedom automatically

**Free energy estimation.** Combining biased ensembles across β values using MBAR (Multistate Bennett Acceptance Ratio) to recover unbiased conformational free energy landscapes — connecting the generative model's output distribution to physical thermodynamics.

**Allosteric target discovery.** Applying ConforMix-Boltz to proteins with suspected but uncharacterized asymmetric states — particularly allosteric drug targets where alternative conformations create druggable pockets invisible to standard prediction.

**Integration with co-folding.** Extending guidance to protein-ligand co-folding models, where conformational steering could enable structure prediction for ligand-induced fit scenarios without requiring bound-state templates.

**Synthetic training data.** Using guided ensembles as training data for next-generation structure prediction models, teaching them to predict conformational diversity natively rather than requiring inference-time intervention.

## Dependencies

- Python 3.10+
- NumPy, SciPy, Matplotlib
- [Boltz](https://github.com/jwohlwend/boltz) (for running predictions)
- BioPython (for structure parsing)

## References

- Richman, Dror et al. "Steering Protein Structure Generation with Twisted Diffusion." NeurIPS 2025.
- Xie, Noé et al. "Enhanced Sampling of Diffusion Model Predictions." 2026.
- Shirts & Chodera. "Statistically optimal analysis of samples from multiple equilibrium states." *J. Chem. Phys.* 2008.

## License

MIT
