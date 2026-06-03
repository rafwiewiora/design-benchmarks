"""
Validate our shape overlap metric against the paper's sucos_protein.

For a small batch of query-target pairs:
1. Load query crystal ligand from ground_truth
2. Load target crystal ligand from target PDB (HETATM records)
3. Align proteins (using BioPython or simple CA alignment), transform target ligand
4. Compute:
   a. ShapeTverskyIndex (our metric)
   b. SuCOS score (paper's metric: 50% pharmacophore + 50% shape protrude)
5. Compare to pre-computed sucos_protein from the parquet
"""

import os
import csv
import numpy as np
import pandas as pd
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdShapeHelpers, rdShapeAlign
from rdkit.Chem.rdShapeHelpers import ShapeTverskyIndex
from rdkit.Chem.FeatMaps import FeatMaps
from rdkit import RDConfig

RDLogger.DisableLog('rdApp.*')

# ── SuCOS scoring (copied from paper's similarity_scoring.py) ──────────────
FDEF = AllChem.BuildFeatureFactory(
    os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef")
)
FEAT_MAP_PARAMS = {k: FeatMaps.FeatMapParams() for k in FDEF.GetFeatureFamilies()}
PHARMACOPHORE_FEATURES = (
    "Donor", "Acceptor", "NegIonizable", "PosIonizable",
    "ZnBinder", "Aromatic", "Hydrophobe", "LumpedHydrophobe",
)

def get_feature_map_score(mol_1, mol_2,
                          score_mode=FeatMaps.FeatMapScoreMode.All):
    feat_lists = []
    for molecule in [mol_1, mol_2]:
        raw_feats = FDEF.GetFeaturesForMol(molecule)
        feat_lists.append([
            f for f in raw_feats if f.GetFamily() in PHARMACOPHORE_FEATURES
        ])
    if len(feat_lists[0]) == 0 or len(feat_lists[1]) == 0:
        return 0.0
    feat_maps = [
        FeatMaps.FeatMap(feats=x, weights=[1]*len(x), params=FEAT_MAP_PARAMS)
        for x in feat_lists
    ]
    feat_maps[0].scoreMode = score_mode
    score = feat_maps[0].ScoreFeats(feat_lists[1])
    return score / min(feat_maps[0].GetNumFeatures(), len(feat_lists[1]))

def get_sucos_score(mol_1, mol_2):
    fm_score = get_feature_map_score(mol_1, mol_2)
    fm_score = np.clip(fm_score, 0, 1)
    protrude_dist = rdShapeHelpers.ShapeProtrudeDist(
        mol_1, mol_2, allowReordering=False
    )
    protrude_dist = np.clip(protrude_dist, 0, 1)
    return 0.5 * fm_score + 0.5 * (1 - protrude_dist)


# ── extract ligand from PDB file ───────────────────────────────────────────
def extract_ligand_from_pdb(pdb_file, exclude_resnames=None):
    """Extract the largest non-polymer ligand from a PDB file as an RDKit mol."""
    if exclude_resnames is None:
        exclude_resnames = {'HOH','WAT','SO4','PO4','CL','NA','MG','CA','ZN',
                            'FE','K','GOL','EDO','DMS','ACE','NME','NH2'}
    # Try using the _ligand.sdf if it exists
    sdf_file = pdb_file.replace('.pdb', '_ligand.sdf').replace('_chains.pdb', '_ligand.sdf')
    if os.path.exists(sdf_file):
        mol = Chem.MolFromMolFile(sdf_file)
        if mol is not None and mol.GetNumAtoms() >= 3:
            return mol

    # Fall back to extracting from PDB
    mol = Chem.MolFromPDBFile(pdb_file, removeHs=True, sanitize=False)
    if mol is None:
        return None
    # This gets everything — we'd need to filter, which is complex.
    # Better to rely on the pre-extracted SDF files.
    return None


# ── main validation ─────────────────────────────────────────────────────────
RPW_DIR = Path("/Users/rafalwiewiora/repos/runs-n-poses_RPW")
GT_DIR = Path("/Users/rafalwiewiora/Downloads/ground_truth")
PARQUET = Path("/Users/rafalwiewiora/Downloads/runs-n-poses/data/paper_data/all_similarity_scores.parquet")

# Load the first 100 pairs from RPW annotations
ann = pd.read_csv(RPW_DIR / "annotations.csv")
# Get unique query-target pairs (first 100)
pairs = ann[['query_system', 'target_system', 'ligand_ccd_code',
             'ligand_instance_chain', 'group_key']].drop_duplicates(
    subset='query_system').head(100)

# Load parquet sucos_protein for these pairs
print("Loading parquet for reference sucos_protein values...")
pq = pd.read_parquet(PARQUET)
pq_dedup = pq.drop_duplicates(subset=['query_system', 'target_system']).set_index(
    ['query_system', 'target_system']
)
pq_lookup = pq_dedup[
    ['sucos_protein', 'sucos_shape', 'sucos_protein_pocket_qcov',
     'sucos_shape_pocket_qcov', 'pocket_qcov']
].to_dict('index')

results = []

for idx, row in pairs.iterrows():
    qsys = row['query_system']
    tsys = row['target_system']
    lig_chain = row['ligand_instance_chain']
    lig_ccd = row['ligand_ccd_code']

    if pd.isna(lig_chain) or pd.isna(qsys) or pd.isna(tsys):
        continue

    # Query crystal ligand
    query_sdf = GT_DIR / qsys / "ligand_files" / f"{lig_chain}.sdf"
    if not query_sdf.exists():
        continue

    query_mol = Chem.MolFromMolFile(str(query_sdf))
    if query_mol is None or query_mol.GetNumAtoms() < 3:
        continue

    # Target crystal ligand — check for pre-extracted SDF
    tpdb = tsys.split('__')[0].lower()
    target_sdf = RPW_DIR / "target_structures" / f"{tpdb}_ligand.sdf"
    target_ligand_ccd_sdf = RPW_DIR / "target_structures" / f"{tpdb}_ligand_{lig_ccd}.sdf"

    target_mol = None
    for tf in [target_ligand_ccd_sdf, target_sdf]:
        if tf.exists():
            target_mol = Chem.MolFromMolFile(str(tf))
            if target_mol is not None and target_mol.GetNumAtoms() >= 3:
                break
            target_mol = None

    if target_mol is None:
        continue

    # Both molecules are in their crystal frames.
    # For a fair comparison with sucos_protein, we should NOT re-align the
    # ligands — sucos_protein uses the Foldseek protein alignment to position
    # them, and here both are already in their own crystal frames.
    # The query was aligned to the target by PyMOL in the session, but these
    # raw SDF files are in their original crystal frames.
    # We need to do a protein alignment to superpose the query onto the target.

    # Load protein structures for alignment
    query_cif = GT_DIR / qsys / "system.cif"
    target_pdb = RPW_DIR / "target_structures" / f"{tpdb}_chains.pdb"
    if not target_pdb.exists():
        target_pdb = RPW_DIR / "target_structures" / f"{tpdb}.pdb"
    if not query_cif.exists() or not target_pdb.exists():
        continue

    # Use PyMOL-free approach: align proteins with BioPython or just compare
    # the pre-computed scores from parquet
    # For now, let's just compare the SMILES-derived vs crystal-derived Tversky
    # scores WITHOUT alignment to see if there's a difference,
    # AND look up the parquet sucos_protein.

    # Score 1: Tversky on the raw crystal ligands (NOT aligned — just in their own frames)
    try:
        tversky_raw = ShapeTverskyIndex(query_mol, target_mol, 1.0, 0.0)
    except:
        tversky_raw = None

    # Score 2: SuCOS on the raw crystal ligands (NOT aligned)
    try:
        sucos_raw = get_sucos_score(query_mol, target_mol)
    except:
        sucos_raw = None

    # Score 3: Align ligands independently (like sucos_shape) then score
    try:
        query_mol_copy = Chem.RWMol(query_mol)
        target_mol_copy = Chem.RWMol(target_mol)
        rdShapeAlign.AlignMol(query_mol_copy, target_mol_copy)
        tversky_aligned = ShapeTverskyIndex(query_mol_copy, target_mol_copy, 1.0, 0.0)
        sucos_aligned = get_sucos_score(query_mol_copy, target_mol_copy)
    except:
        tversky_aligned = None
        sucos_aligned = None

    # Score 4: SMILES-derived target (what calculate_ligand_shape_overlaps.py used)
    smiles_sdf = None
    smiles_dir = RPW_DIR / "ligands" / "targets"
    for f in os.listdir(smiles_dir):
        if f.startswith(f"{tpdb}_") and f.endswith('.sdf'):
            smiles_sdf = smiles_dir / f
            break
    tversky_smiles = None
    if smiles_sdf and smiles_sdf.exists():
        smiles_mol = Chem.MolFromMolFile(str(smiles_sdf))
        if smiles_mol is not None:
            try:
                tversky_smiles = ShapeTverskyIndex(query_mol, smiles_mol, 1.0, 0.0)
            except:
                pass

    # Parquet reference
    pq_key = (qsys, tsys)
    pq_vals = pq_lookup.get(pq_key, {})

    results.append({
        'query_system': qsys,
        'target_system': tsys,
        'query_atoms': query_mol.GetNumAtoms(),
        'target_atoms': target_mol.GetNumAtoms(),
        'tversky_raw_xtal': tversky_raw,
        'sucos_raw_xtal': sucos_raw,
        'tversky_shape_aligned': tversky_aligned,
        'sucos_shape_aligned': sucos_aligned,
        'tversky_smiles_target': tversky_smiles,
        'parquet_sucos_protein': pq_vals.get('sucos_protein'),
        'parquet_sucos_shape': pq_vals.get('sucos_shape'),
        'parquet_pocket_qcov': pq_vals.get('pocket_qcov'),
    })

    if len(results) >= 20:
        break

df = pd.DataFrame(results)
print(f"\nComputed {len(df)} pairs\n")

# Scale our scores to 0-100 to match parquet
for col in ['tversky_raw_xtal', 'sucos_raw_xtal', 'tversky_shape_aligned',
            'sucos_shape_aligned', 'tversky_smiles_target']:
    if col in df.columns:
        df[col] = df[col] * 100

print("=" * 110)
print(f"{'query':>25s}  {'tversky':>8s}  {'sucos':>8s}  {'tversky':>8s}  {'sucos':>8s}  {'tversky':>8s}  {'pq_prot':>8s}  {'pq_shape':>8s}")
print(f"{'':>25s}  {'raw_xtal':>8s}  {'raw_xtal':>8s}  {'shp_aln':>8s}  {'shp_aln':>8s}  {'smiles':>8s}  {'':>8s}  {'':>8s}")
print("-" * 110)
for _, r in df.iterrows():
    q = r['query_system'][-20:]
    print(f"{q:>25s}  "
          f"{r['tversky_raw_xtal']:>8.1f}  "
          f"{r['sucos_raw_xtal']:>8.1f}  "
          f"{r['tversky_shape_aligned']:>8.1f}  "
          f"{r['sucos_shape_aligned']:>8.1f}  "
          f"{r.get('tversky_smiles_target', 0) or 0:>8.1f}  "
          f"{r.get('parquet_sucos_protein', 0) or 0:>8.1f}  "
          f"{r.get('parquet_sucos_shape', 0) or 0:>8.1f}")

print("\n\nCorrelations:")
numeric_cols = ['tversky_raw_xtal', 'sucos_raw_xtal', 'tversky_shape_aligned',
                'sucos_shape_aligned', 'tversky_smiles_target',
                'parquet_sucos_protein', 'parquet_sucos_shape']
corr = df[numeric_cols].corr()
print(corr.to_string(float_format=lambda x: f"{x:.3f}"))
