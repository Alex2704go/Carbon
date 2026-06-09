"""
BN-PAH COMPAS-4: Descriptor Engineering via NetworkX + RDKit
============================================================
Uses NetworkX for graph-based ring detection (bypasses RDKit's valence issues).
Then RDKit for atom classification when available.
"""

import pandas as pd
import numpy as np
from collections import defaultdict, deque
from scipy import stats
from sklearn.linear_model import Ridge
from sklearn.ensemble import GradientBoostingRegressor
from sklearn.model_selection import cross_val_score
from sklearn.preprocessing import StandardScaler
from tqdm import tqdm
import warnings
warnings.filterwarnings('ignore')

import networkx as nx

# ── 1. DATA LOAD ────────────────────────────────────────────────────────────
BASE = "/home/user/compas/compas-main-COMPAS-4/COMPAS-4/BNPBH_csvs"
df = pd.read_csv(f"{BASE}/COMPAS-4D_new.csv")
print(f"Loaded: {len(df)} molecules, {df.shape[1]} columns")

from rdkit import Chem
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')
print("RDKit OK, NetworkX OK")

# ── 2. SMILES → NETWORKX GRAPH ─────────────────────────────────────────────
def smiles_to_nxgraph(smi):
    """Parse SMILES into NetworkX graph. Returns (G, atom_symbols) or (None, None)."""
    if pd.isna(smi):
        return None, None
    
    try:
        mol = Chem.MolFromSmiles(str(smi), sanitize=False)
        if mol is None:
            return None, None
        Chem.SanitizeMol(mol, catchErrors=True)
    except Exception:
        pass
    
    n_atoms = mol.GetNumAtoms()
    G = nx.Graph()
    atom_sym = {}
    
    for a in mol.GetAtoms():
        idx = a.GetIdx()
        sym = a.GetSymbol()
        atom_sym[idx] = sym
        G.add_node(idx, symbol=sym)
    
    for b in mol.GetBonds():
        G.add_edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx(),
                   order=str(b.GetBondType()))
    
    return G, atom_sym

# ── 3. RING DETECTION (NetworkX cycle basis) ───────────────────────────────
def get_all_cycles(G):
    """Return list of all simple cycles using cycle_basis."""
    if G.number_of_nodes() == 0:
        return []
    try:
        # Cycle basis — fundamental cycles
        cb = nx.cycle_basis(G)
        return [frozenset(c) for c in cb if len(c) >= 3]
    except Exception:
        return []

def get_atom_rings(G):
    """Return {atom_idx: [ring_ids]} — which rings each atom belongs to."""
    cycles = get_all_cycles(G)
    atom_rings = defaultdict(list)
    for ri, cyc in enumerate(cycles):
        for a in cyc:
            atom_rings[a].append(ri)
    return atom_rings, cycles

# ── 4. DESCRIPTORS ──────────────────────────────────────────────────────────
def find_B_N(atom_sym):
    b_idx = n_idx = None
    for idx, sym in atom_sym.items():
        if sym == 'B':  b_idx = idx
        elif sym == 'N': n_idx = idx
    return b_idx, n_idx

def bfs_path(G, start, end):
    """BFS: return (#C atoms on shortest path, full path)."""
    visited = {start}
    queue = deque([(start, [])])
    while queue:
        node, path = queue.popleft()
        if node == end:
            c_count = sum(1 for a in path if (G.nodes[a].get('symbol', 'C') == 'C'))
            return c_count, path + [end]
        for neigh in G.neighbors(node):
            if neigh not in visited:
                visited.add(neigh)
                queue.append((neigh, path + [node]))
    return -1, []

def is_inner(G, atom_idx, atom_rings):
    """Atom lies on a fused bond (belongs to ≥2 rings that share ≥2 atoms)."""
    if atom_idx not in atom_rings or len(atom_rings[atom_idx]) < 2:
        return False
    # Check: does this atom share a bond (2 atoms) with another atom in another ring?
    for neigh in G.neighbors(atom_idx):
        if neigh not in atom_rings:
            continue
        # Count rings containing both atom_idx and neigh
        shared = [ri for ri in atom_rings[atom_idx] if ri in atom_rings.get(neigh, [])]
        if len(shared) >= 1:
            return True
    return len(atom_rings[atom_idx]) >= 2

def longest_linear_stretch(G, cycles):
    """Longest chain of linearly-fused rings.
    Linear: two rings share exactly 2 atoms (a bond).
    Returns length of longest path in ring-adjacency graph.
    """
    if not cycles:
        n = G.number_of_nodes()
        return 1 if n >= 3 else 0
    
    n_cycles = len(cycles)
    # Build ring adjacency graph
    adj = defaultdict(list)
    for i in range(n_cycles):
        for j in range(i + 1, n_cycles):
            shared = cycles[i] & cycles[j]
            if len(shared) == 2:  # exactly a shared bond → linear fusion
                adj[i].append(j)
                adj[j].append(i)
    
    if not adj:
        return 1
    
    max_len = 0
    # Iterative DFS to avoid recursion limit
    for start in adj:
        # stack: (node, length, set_of_edges)
        stack = [(start, 1, frozenset())]
        while stack:
            node, length, seen_edges = stack.pop()
            max_len = max(max_len, length)
            for neigh in adj[node]:
                edge = frozenset([node, neigh])
                if edge not in seen_edges:
                    stack.append((neigh, length + 1, seen_edges | {edge}))
    
    return max_len

def count_disrupted_rings(G, b_idx, n_idx, cycles, atom_rings):
    """nDR: rings disrupted by BN substitution.
    
    If B and N are in the SAME ring → 1 disrupted.
    If B and N are in DIFFERENT rings → all rings on the path between them disrupted.
    """
    if b_idx is None or n_idx is None or not cycles:
        return 0
    
    n_cycles = len(cycles)
    # Find rings containing B and N
    b_rings = set(atom_rings.get(b_idx, []))
    n_rings = set(atom_rings.get(n_idx, []))
    
    if not b_rings or not n_rings:
        return 0
    
    # Same ring?
    if b_rings & n_rings:
        return 1  # both in same ring
    
    # Different rings: affected = rings with B + rings with N + rings on path
    affected = b_rings | n_rings
    
    # Path between B and N
    _, path = bfs_path(G, b_idx, n_idx)
    if path and len(path) > 2:
        intermediate = set(path[1:-1])
        # Find rings that contain intermediate atoms but NOT B or N
        for ri, cyc in enumerate(cycles):
            if ri in affected:
                continue
            if cyc & intermediate:  # ring touches the path
                affected.add(ri)
    
    return len(affected)

def compute_descriptors(smi):
    """Compute all 5 descriptor groups from SMILES string."""
    G, atom_sym = smiles_to_nxgraph(smi)
    if G is None:
        return dict(nrings=np.nan, nLL=np.nan, Bi=np.nan, Bo=np.nan,
                    Ni=np.nan, No=np.nan, nSP=np.nan, nDR=np.nan,
                    B_pos='U', N_pos='U')
    
    b_idx, n_idx = find_B_N(atom_sym)
    if b_idx is None or n_idx is None:
        return dict(nrings=np.nan, nLL=np.nan, Bi=np.nan, Bo=np.nan,
                    Ni=np.nan, No=np.nan, nSP=np.nan, nDR=np.nan,
                    B_pos='U', N_pos='U')
    
    atom_rings, cycles = get_atom_rings(G)
    nrings = len(cycles)
    nLL    = longest_linear_stretch(G, cycles)
    Bi     = 1 if is_inner(G, b_idx, atom_rings) else 0
    Bo     = 1 - Bi
    Ni     = 1 if is_inner(G, n_idx, atom_rings) else 0
    No     = 1 - Ni
    nSP, _ = bfs_path(G, b_idx, n_idx)
    nDR    = count_disrupted_rings(G, b_idx, n_idx, cycles, atom_rings)
    
    return dict(nrings=nrings, nLL=nLL, Bi=Bi, Bo=Bo, Ni=Ni, No=No,
                nSP=nSP, nDR=nDR,
                B_pos='Bi' if Bi else 'Bo',
                N_pos='Ni' if Ni else 'No')

# ── 5. COMPUTE ALL ──────────────────────────────────────────────────────────
print(f"\nComputing descriptors for {len(df)} molecules...")
results = []
for smi in tqdm(df['smi'].values, desc='Descriptors', ncols=60):
    results.append(compute_descriptors(smi))
desc_df = pd.DataFrame(results)
df = pd.concat([df, desc_df], axis=1)

n_valid = df['nrings'].notna().sum()
print(f"\nDescriptor distributions (N_valid={n_valid}):")
for col in ['nrings', 'nLL', 'nSP', 'nDR', 'Bi', 'Bo', 'Ni', 'No']:
    v = df[col].dropna()
    print(f"  {col:6s}: min={v.min():.0f}  median={v.median():.1f}  "
          f"max={v.max():.0f}  miss={df[col].isna().sum()}")

# ── 6. E_rel ────────────────────────────────────────────────────────────────
df['Erel'] = df.groupby('nrings')['ene_SVP'].transform(
    lambda x: x - x.min()
)
print(f"\nErel range: {df['Erel'].min():.3f} — {df['Erel'].max():.3f} Hartree")

# ── 7. CORRELATION ANALYSIS ─────────────────────────────────────────────────
print("\n" + "="*70)
print("CORRELATION ANALYSIS")
print("="*70)

feat_cols = ['nrings', 'nLL', 'nSP', 'nDR', 'Bi', 'Bo', 'Ni', 'No']
targets = [('hlg_SVP', 'ΔE_H-L (eV)'), ('Erel', 'E_rel (Hartree)')]

for prop, name in targets:
    valid = df[[prop] + feat_cols].dropna()
    print(f"\n── {name} (N={len(valid)}) ──")
    print(f"  {'Feature':<10} {'Pearson r':>10} {'p-value':>12} {'Sig':>5}")
    print(f"  {'-'*38}")
    for feat in feat_cols:
        r, p = stats.pearsonr(valid[feat], valid[prop])
        sig = "***" if p < 1e-3 else "**" if p < 1e-2 else "*" if p < 5e-2 else ""
        print(f"  {feat:<10} {r:>+10.4f} {p:>12.2e} {sig:>5}")

# ── 8. PARTIAL CORRELATION ──────────────────────────────────────────────────
print("\n── Partial correlation: hlg | nSP, controlled for nDR + nrings ──")

def partial_r(x_col, y_col, controls, data):
    Z = data[controls].values
    Z_int = np.column_stack([np.ones(len(Z)), Z])
    def resid(col):
        return col - Z_int @ np.linalg.solve(Z_int.T @ Z_int, Z_int.T @ col)
    rx = resid(data[x_col].values)
    ry = resid(data[y_col].values)
    return stats.pearsonr(rx, ry)[0]

v2 = df[['hlg_SVP', 'nSP', 'nDR', 'nrings']].dropna()
pr_nSP = partial_r('nSP', 'hlg_SVP', ['nDR', 'nrings'], v2)
pr_nDR = partial_r('nDR', 'hlg_SVP', ['nrings'], v2)
print(f"  r(nSP, hlg | nDR, nrings) = {pr_nSP:+.4f}")
print(f"  r(nDR, hlg | nrings)      = {pr_nDR:+.4f}")

# ── 9. REGRESSION MODELS ────────────────────────────────────────────────────
print("\n" + "="*70)
print("REGRESSION (GBR): predicting ΔE_H-L")
print("="*70)

valid_ml = df[feat_cols + ['hlg_SVP', 'Erel']].dropna()
X = valid_ml[feat_cols].values
y_h = valid_ml['hlg_SVP'].values
y_e = valid_ml['Erel'].values

for y_val, y_name in [(y_h, 'ΔE_H-L (eV)'), (y_e, 'E_rel (Hartree)')]:
    gbr = GradientBoostingRegressor(n_estimators=150, max_depth=5,
                                     random_state=42, learning_rate=0.1,
                                     min_samples_leaf=5)
    cv_mae = cross_val_score(gbr, X, y_val, cv=5, scoring='neg_mean_absolute_error')
    cv_r2  = cross_val_score(gbr, X, y_val, cv=5, scoring='r2')
    print(f"\n  {y_name}:")
    print(f"    MAE: {-cv_mae.mean():.4f} ± {cv_mae.std():.4f}")
    print(f"    R² : {cv_r2.mean():.4f} ± {cv_r2.std():.4f}")
    gbr.fit(X, y_val)
    imp = pd.Series(gbr.feature_importances_, index=feat_cols).sort_values(ascending=False)
    print(f"    Feature importances:")
    for f, v in imp.items():
        n = int(v * 50)
        print(f"      {f:<8} {v:.4f}  {'█'*n}")

# ── 10. ABLATION ────────────────────────────────────────────────────────────
print("\n" + "="*70)
print("ABLATION: drop each feature, measure ΔMAE")
print("="*70)
gbr_ref = GradientBoostingRegressor(n_estimators=150, max_depth=5,
                                     random_state=42, learning_rate=0.1,
                                     min_samples_leaf=5)
base_mae = -cross_val_score(gbr_ref, X, y_h, cv=5,
                             scoring='neg_mean_absolute_error').mean()
print(f"  Baseline MAE (all 8 features): {base_mae:.4f} eV\n")
print(f"  {'Drop':<10} {'MAE':>10} {'ΔMAE':>10}  {'Verdict':>15}")
print(f"  {'-'*46}")
for feat in feat_cols:
    reduced = [f for f in feat_cols if f != feat]
    X_red = valid_ml[reduced].values
    mae = -cross_val_score(gbr_ref, X_red, y_h, cv=5,
                           scoring='neg_mean_absolute_error').mean()
    delta = mae - base_mae
    v = "KEY" if delta > 0.03 else "useful" if delta > 0.01 else "redundant"
    print(f"  {feat:<10} {mae:>10.4f} {delta:>+10.4f}  {v}")

# ── 11. nSP PARITY ──────────────────────────────────────────────────────────
print("\n" + "="*70)
print("nSP PARITY EFFECT (even vs odd nSP)")
print("="*70)
vp = df[['nSP', 'hlg_SVP']].dropna()
vp = vp[vp['nSP'] >= 0]
even = vp[vp['nSP'] % 2 == 0]
odd  = vp[vp['nSP'] % 2 == 1]
print(f"  even nSP: N={len(even):5d}, mean ΔE_H-L = {even['hlg_SVP'].mean():.4f} ± {even['hlg_SVP'].std():.4f} eV")
print(f"  odd  nSP: N={len(odd):5d}, mean ΔE_H-L = {odd['hlg_SVP'].mean():.4f} ± {odd['hlg_SVP'].std():.4f} eV")
t, p = stats.ttest_ind(even['hlg_SVP'], odd['hlg_SVP'])
print(f"  t-test: t={t:.3f}, p={p:.2e}  {'***' if p<1e-3 else '**' if p<1e-2 else '*' if p<5e-2 else ''}")

# Group by nSP value
print("\n  ΔE_H-L by nSP value:")
for nsp_val in sorted(df['nSP'].dropna().unique()):
    grp = vp[vp['nSP'] == nsp_val]
    if len(grp) > 50:
        print(f"    nSP={int(nsp_val):2d}: N={len(grp):5d}, mean={grp['hlg_SVP'].mean():.4f} ± {grp['hlg_SVP'].std():.4f}")

# ── 12. B/N POSITION ────────────────────────────────────────────────────────
print("\n" + "="*70)
print("B/N POSITION EFFECT (Bi/Bo × Ni/No)")
print("="*70)
vb = df[['B_pos', 'N_pos', 'hlg_SVP', 'Erel']].dropna()
for (bp, np_) in sorted(vb.groupby(['B_pos', 'N_pos']).size().index):
    g = vb[(vb['B_pos'] == bp) & (vb['N_pos'] == np_)]
    print(f"  B={bp:2s} N={np_:2s}: N={len(g):5d}  "
          f"ΔHL={g['hlg_SVP'].mean():.3f}±{g['hlg_SVP'].std():.3f}  "
          f"Erel={g['Erel'].mean():.3f}±{g['Erel'].std():.3f}")

# ── 13. SAVE ────────────────────────────────────────────────────────────────
out_cols = ['title', 'name', 'smi', 'hlg_SVP', 'aIP', 'aEA', 'Erel',
            'nrings', 'nLL', 'nSP', 'nDR', 'Bi', 'Bo', 'Ni', 'No', 'B_pos', 'N_pos']
present = [c for c in out_cols if c in df.columns]
df[present].to_csv("/home/user/compas_results.csv", index=False)
print(f"\n✅ Saved: compas_results.csv ({len(df)} rows, {n_valid} with valid descriptors)")
print("\nDone!")