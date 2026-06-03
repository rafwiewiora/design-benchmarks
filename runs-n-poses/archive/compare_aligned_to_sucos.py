"""
Compute ShapeTverskyIndex on the PyMOL protein-aligned crystal ligands
and compare to the parquet's sucos_protein.
"""
import os
import json
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdShapeHelpers, AllChem, rdShapeAlign
from rdkit.Chem.rdShapeHelpers import ShapeTverskyIndex
from rdkit.Chem.FeatMaps import FeatMaps
from rdkit import RDConfig

RDLogger.DisableLog('rdApp.*')

RPW = "/Users/rafalwiewiora/repos/runs-n-poses_RPW"
STRUCT_DIR = f"{RPW}/web_viewer/structures"
PARQUET = "/Users/rafalwiewiora/Downloads/runs-n-poses/data/paper_data/all_similarity_scores.parquet"

# ── SuCOS scoring (same as paper) ──────────────────────────────────────────
FDEF = AllChem.BuildFeatureFactory(os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))
FEAT_MAP_PARAMS = {k: FeatMaps.FeatMapParams() for k in FDEF.GetFeatureFamilies()}
PHARMACOPHORE_FEATURES = (
    "Donor", "Acceptor", "NegIonizable", "PosIonizable",
    "ZnBinder", "Aromatic", "Hydrophobe", "LumpedHydrophobe",
)

def get_sucos_score(mol_1, mol_2):
    feat_lists = []
    for mol in [mol_1, mol_2]:
        raw = FDEF.GetFeaturesForMol(mol)
        feat_lists.append([f for f in raw if f.GetFamily() in PHARMACOPHORE_FEATURES])
    if len(feat_lists[0]) == 0 or len(feat_lists[1]) == 0:
        fm_score = 0.0
    else:
        fmaps = [FeatMaps.FeatMap(feats=x, weights=[1]*len(x), params=FEAT_MAP_PARAMS) for x in feat_lists]
        fmaps[0].scoreMode = FeatMaps.FeatMapScoreMode.All
        fm_score = fmaps[0].ScoreFeats(feat_lists[1]) / min(fmaps[0].GetNumFeatures(), len(feat_lists[1]))
    fm_score = np.clip(fm_score, 0, 1)
    protrude = rdShapeHelpers.ShapeProtrudeDist(mol_1, mol_2, allowReordering=False)
    protrude = np.clip(protrude, 0, 1)
    return 0.5 * fm_score + 0.5 * (1 - protrude)

# ── Load pairs metadata ────────────────────────────────────────────────────
with open(f"{RPW}/web_viewer/pairs.json") as f:
    pairs = json.load(f)

# ── Load parquet for reference values ──────────────────────────────────────
print("Loading parquet...")
pq = pd.read_parquet(PARQUET)
pq_dedup = pq.drop_duplicates(subset=['query_system', 'target_system'])
pq_lookup = {}
for _, row in pq_dedup.iterrows():
    pq_lookup[(row['query_system'], row['target_system'])] = {
        'sucos_protein': row['sucos_protein'],
        'sucos_shape': row['sucos_shape'],
    }

# ── Compute scores on PyMOL-aligned crystal ligands ────────────────────────
print("Computing scores on aligned crystal ligands...")
results = []

for p in pairs:
    idx = p['idx']
    qsys = p['query']
    tsys = p['target']

    ql_file = f"{STRUCT_DIR}/pair_{idx}_query_lig.pdb"
    tl_file = f"{STRUCT_DIR}/pair_{idx}_target_lig.pdb"

    if not os.path.exists(ql_file) or not os.path.exists(tl_file):
        continue

    # Check file sizes (empty selections save as tiny files)
    if os.path.getsize(ql_file) < 200 or os.path.getsize(tl_file) < 200:
        continue

    qmol = Chem.MolFromPDBFile(ql_file, removeHs=True, sanitize=False)
    tmol = Chem.MolFromPDBFile(tl_file, removeHs=True, sanitize=False)

    if qmol is None or tmol is None:
        continue
    if qmol.GetNumAtoms() < 3 or tmol.GetNumAtoms() < 3:
        continue

    # These are already in the protein-aligned frame from PyMOL export
    # Score 1: Asymmetric Tversky (our metric)
    try:
        tversky = ShapeTverskyIndex(qmol, tmol, 1.0, 0.0)
    except:
        tversky = None

    # Score 2: SuCOS (paper's metric, on the same aligned coordinates)
    try:
        sucos = get_sucos_score(qmol, tmol)
    except:
        sucos = None

    # Score 3: Shape Tanimoto (symmetric volume overlap)
    try:
        tanimoto = 1.0 - rdShapeHelpers.ShapeTanimotoDist(qmol, tmol)
    except:
        tanimoto = None

    # Parquet reference
    pq_vals = pq_lookup.get((qsys, tsys), {})

    results.append({
        'idx': idx,
        'query': qsys,
        'target': tsys,
        'q_atoms': qmol.GetNumAtoms(),
        't_atoms': tmol.GetNumAtoms(),
        'tversky_aligned': tversky,
        'sucos_aligned': sucos,
        'tanimoto_aligned': tanimoto,
        'pq_sucos_protein': pq_vals.get('sucos_protein'),
        'pq_sucos_shape': pq_vals.get('sucos_shape'),
    })

df = pd.DataFrame(results)

# Scale to 0-100
for col in ['tversky_aligned', 'sucos_aligned', 'tanimoto_aligned']:
    df[col] = df[col] * 100

print(f"\nComputed {len(df)} pairs")
print(f"Pairs with parquet match: {df['pq_sucos_protein'].notna().sum()}")

# ── Correlations ───────────────────────────────────────────────────────────
print("\n" + "=" * 70)
print("Correlations (Pearson r):")
cols = ['tversky_aligned', 'sucos_aligned', 'tanimoto_aligned',
        'pq_sucos_protein', 'pq_sucos_shape']
valid = df[cols].dropna()
print(f"  n = {len(valid)} pairs with all scores\n")
corr = valid[cols].corr()

# Rename for readability
nice = {
    'tversky_aligned': 'Tversky(pymol)',
    'sucos_aligned': 'SuCOS(pymol)',
    'tanimoto_aligned': 'Tanimoto(pymol)',
    'pq_sucos_protein': 'sucos_protein(pq)',
    'pq_sucos_shape': 'sucos_shape(pq)',
}
corr = corr.rename(index=nice, columns=nice)
print(corr.to_string(float_format=lambda x: f"{x:.3f}"))

# ── Summary stats ──────────────────────────────────────────────────────────
print("\n" + "=" * 70)
print("Summary statistics:")
for col in cols:
    v = df[col].dropna()
    label = nice.get(col, col)
    print(f"  {label:>20s}: mean={v.mean():.1f}  std={v.std():.1f}  "
          f"min={v.min():.1f}  max={v.max():.1f}")

# ── Save ───────────────────────────────────────────────────────────────────
out = f"{RPW}/aligned_scores_comparison.csv"
df.to_csv(out, index=False)
print(f"\nSaved to {out}")
