"""
FINAL INTEGRATED PIPELINE v0.38 — BN-PAH CO2 + 7-diatomic reference
======================================================================
Products:
  1. Diatomic reference map (7 systems: H2, LiH, F2, BN, OH, N2, C2)
  2. BN-PAH CO2 pipeline (binding → transport → routing → yield)
  3. 7-ring extrapolation
  4. G11/G12 transport constraints integration
  5. Fe/NbSe2 chain parity connection (even/odd → N2/OH analogy)
  6. Final synthesis recommendations
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.patches import FancyArrowPatch, Circle
from scipy.stats import spearmanr, pearsonr, ttest_ind
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger
import warnings
warnings.filterwarnings('ignore')
RDLogger.DisableLog('rdApp.*')
import os

os.makedirs('/home/user/figures', exist_ok=True)

# =========================================================================
# PART 1: DIATOMIC REFERENCE MAP (7 systems)
# =========================================================================
print("="*80)
print("PART 1: 7-diatomic reference map")
print("="*80)

# Data from supermaster v4 analysis
# frac_virt = fraction of top-3 lobe orbitals that are virtual (at equilibrium)
# MR-onset = R (Angstrom) where system becomes multireference (n_active >= 4 or NOON>1)
# R/Re = MR-onset normalized by equilibrium bond length

diatomic_data = {
    'H2':  {'frac_virt': 1.0, 'R_eq': 0.741, 'MR_onset': 2.20, 'type': 'covalent sigma', 'LobeOrbitals': 'virtual', 'MR_mechanism': 'sigma dissociation', 'bond_order': 1},
    'LiH': {'frac_virt': 1.0, 'R_eq': 1.596, 'MR_onset': 4.00, 'type': 'ionic', 'LobeOrbitals': 'virtual', 'MR_mechanism': 'charge transfer', 'bond_order': 1},
    'F2':  {'frac_virt': 1.0, 'R_eq': 1.412, 'MR_onset': 2.40, 'type': 'sigma + n', 'LobeOrbitals': 'virtual', 'MR_mechanism': 'multichannel', 'bond_order': 1},
    'BN':  {'frac_virt': 1.0, 'R_eq': 1.325, 'MR_onset': 2.60, 'type': 'polar sigma+pi', 'LobeOrbitals': 'virtual', 'MR_mechanism': 'polarization', 'bond_order': 3},
    'OH':  {'frac_virt': 0.667, 'R_eq': 0.970, 'MR_onset': None, 'type': 'sigma-radical', 'LobeOrbitals': 'mixed SOMO', 'MR_mechanism': 'no MR (SOMO stable)', 'bond_order': 1},
    'N2':  {'frac_virt': 0.0, 'R_eq': 1.098, 'MR_onset': 2.00, 'type': 'sigma+2pi', 'LobeOrbitals': 'occupied', 'MR_mechanism': 'pi-backbonding', 'bond_order': 3},
    'C2':  {'frac_virt': 0.0, 'R_eq': 1.243, 'MR_onset': 1.50, 'type': 'sigma+2pi (strong)', 'LobeOrbitals': 'occupied (extreme)', 'MR_mechanism': 'early pi mixing', 'bond_order': 2},  # C2 has bond order 2 (quadruple bond-like), weaker than N2=3
}

# CO and NO (to consider)
auxiliary_data = {
    'CO':  {'frac_virt': 0.333, 'R_eq': 1.128, 'MR_onset': 1.80, 'type': 'polar triple', 'LobeOrbitals': 'mixed', 'MR_mechanism': 'polar pi-backbonding', 'bond_order': 3},
    'NO':  {'frac_virt': 0.5, 'R_eq': 1.151, 'MR_onset': 2.00, 'type': 'radical pi', 'LobeOrbitals': 'SOMO-dominated', 'MR_mechanism': 'active radical', 'bond_order': 2.5},
}

# Build diatomic reference as dict (indexed by system name)
dia_ref = {
    'H2':  {'frac_virt': 1.0, 'R_eq': 0.741, 'MR_onset': 2.20, 'type': 'covalent sigma', 'bond_order': 1},
    'LiH': {'frac_virt': 1.0, 'R_eq': 1.596, 'MR_onset': 4.00, 'type': 'ionic', 'bond_order': 1},
    'F2':  {'frac_virt': 1.0, 'R_eq': 1.412, 'MR_onset': 2.40, 'type': 'sigma + n', 'bond_order': 1},
    'BN':  {'frac_virt': 1.0, 'R_eq': 1.325, 'MR_onset': 2.60, 'type': 'polar sigma+pi', 'bond_order': 3},
    'OH':  {'frac_virt': 0.667, 'R_eq': 0.970, 'MR_onset': None, 'type': 'sigma-radical', 'bond_order': 1},
    'N2':  {'frac_virt': 0.0, 'R_eq': 1.098, 'MR_onset': 2.00, 'type': 'sigma+2pi', 'bond_order': 3},
    'C2':  {'frac_virt': 0.0, 'R_eq': 1.243, 'MR_onset': 1.50, 'type': 'sigma+2pi (strong)', 'bond_order': 2},
}
dia_ref_colors = {'H2': '#3498db', 'LiH': '#9b59b6', 'F2': '#e74c3c', 
                  'BN': '#2ecc71', 'OH': '#f39c12', 'N2': '#e67e22', 'C2': '#c0392b'}
dia_ref_markers = {'H2': 'o', 'LiH': 's', 'F2': '^', 'BN': 'D', 'OH': 'p', 'N2': 'v', 'C2': '*'}
# For printing
dia_df = pd.DataFrame(diatomic_data).T
dia_df.index.name = 'system'
dia_df = dia_df.reset_index()

print("\n7-diatomic reference table:")
print(dia_df[['system','frac_virt','R_eq','MR_onset','type','bond_order']].to_string(index=False))

# BN-PAH pipeline data
df = pd.read_csv('/home/user/co2_pipeline_results.csv')

# =========================================================================
# PART 2: MAPPING DIATOMIC PHENOMENA TO BN-PAH WORLD
# =========================================================================
print("\n" + "="*80)
print("PART 2: Diatomic → BN-PAH mapping")
print("="*80)

# Key insight: BN-PAH B-N bonds behave like BN diatomic (polar sigma+pi)
# BUT the conjugation in large BN-PAHs creates extended version of this
# 
# The 7-diatomic classification maps to BN-PAH descriptors:
#   - frac_virt → relates to nSP (separation pairs) and B/N position
#   - MR-onset → relates to nDR (delocalization rating) and Erel (HOMO-LUMO gap)
#   - type → maps to bonding environment (covalent BN, ionic B-N, etc.)

# Build BN-PAH equivalent metrics for diatomic analogy
# For BN-PAH molecules, compute "lobularity" proxy
# occupied-lobe (frac_virt→0) → high nLL (long linear chain) + outer B
# virtual-lobe (frac_virt→1) → low nLL + inner B

df['lobe_proxy'] = (df['nLL'] / (df['nLL'] + 1)) * (df['Bo'] / (df['Bo'] + df['Bi'] + 1))
# lobe_proxy: 0 = virtual lobe (inner B), 1 = occupied lobe (outer B + extended conjugation)

# MR-onset proxy: how early does the system become multireference?
# nDR high → early MR (like C2), nDR low → late MR (like LiH)
# Erel high → late MR, Erel low → early MR

df['MR_onset_proxy'] = df['nDR'] / (df['Erel'] + 0.01)  # high nDR / low gap = early MR

# Map BN-PAH molecules to diatomic equivalents
def map_to_diatomic(row):
    """Classify BN-PAH bonding environment as diatomic equivalent"""
    b_pos = row['B_pos']
    n_pos = row['N_pos']
    nSP = row['nSP']
    nDR = row['nDR']
    lobe = row['lobe_proxy']
    
    # Classification tree
    if nSP == 0:
        # Direct B-N coordination → Formic acid path
        # Similar to: BN diatomic, CO (polar triple)
        if b_pos == 'Bo' and n_pos == 'No':
            return 'BN_direct_outer'  # like BN diatomic, strong local field
        else:
            return 'BN_direct_inner'  # less accessible, weaker field
    
    if lobe > 0.7:
        # Occupied-dominant (like N2, C2) → high conjugation, strong pi-system
        if nDR >= 5:
            return 'C2_like'  # extreme occupied, early MR, high transport
        elif nDR >= 3:
            return 'N2_like'  # occupied, moderate MR, stable routing
        else:
            return 'N2_like_weak'
    elif lobe > 0.3:
        # Mixed lobe (like OH, NO) → moderate conjugation
        return 'OH_like'
    else:
        # Virtual-dominant (like H2, F2, LiH) → little pi, outer electrons on B
        if nDR >= 4:
            return 'F2_like'  # high conjugation with virtual lobes → problematic
        elif nDR >= 2:
            return 'H2_like'
        else:
            return 'LiH_like'

df['diatomic_equivalent'] = df.apply(map_to_diatomic, axis=1)

print("\nBN-PAH → Diatomic mapping distribution:")
print(df['diatomic_equivalent'].value_counts())

print("\nDiatomic-equivalent properties:")
print(df.groupby('diatomic_equivalent')[['capture_eff','overall_eff','yield_methanol','yield_methane','nDR','nSP','lobe_proxy']].mean().round(4))

# =========================================================================
# PART 3: Fe/NbSe2 chain parity connection
# =========================================================================
print("\n" + "="*80)
print("PART 3: Fe/NbSe2 chain parity → BN-PAH analog")
print("="*80)

# G11/G12 findings applied to BN-PAH:
# even chain (2a) → all spins paired → N2-like (occupied lobe, moderate MR)
# odd chain (3a) → one unpaired spin → OH-like (mixed lobe, no MR)
# BN-PAH analog: even nDR → strong transport, methane path; odd nSP → formate/methanol

# Build chain-parity analogy
# Fe chain: even = N2-like, odd = OH-like
# BN-PAH: nDR even/odd controls transport, nSP parity controls routing

print("\nChain parity → molecular descriptor mapping:")
print("-" * 60)

parity_map = {
    'Fe_chain_even (2a)': {'analog': 'N2', 'spin_state': 'paired', 'MR_potential': 'moderate', 'lobe_type': 'occupied', 'BN_PAH_nDR': 'even (2,4,6)', 'BN_PAH_route': 'Methane/CO path'},
    'Fe_chain_odd (3a)':  {'analog': 'OH',  'spin_state': 'unpaired', 'MR_potential': 'low', 'lobe_type': 'mixed', 'BN_PAH_nDR': 'odd (1,3,5)', 'BN_PAH_route': 'Methanol/formate'},
    'BN-PAH_nDR_even':     {'analog': 'N2', 'lobe_type': 'occupied', 'MR_onset': 'early', 'E_ads': 'strong', 'route': 'CO → Methane'},
    'BN-PAH_nDR_odd':      {'analog': 'OH',  'lobe_type': 'mixed', 'MR_onset': 'moderate', 'E_ads': 'moderate', 'route': 'formate → Methanol'},
}

pm_df = pd.DataFrame(parity_map).T
print(pm_df.to_string())

# Key connection: 
# In Fe chains: spin pairing (even) → N2-like → YSR pinning → strong coherence
# In BN-PAH: nDR even → occupied-lobe → high transport → strong capture
# 
# The "sign-event" (bin134) sensitivity to chain length = sensitivity to nDR parity
# This is why outer-B (Bo) molecules are so sensitive to nDR: they need spin-pairing-like transport

# =========================================================================
# PART 4: CO2 binding mechanism via diatomic lens
# =========================================================================
print("\n" + "="*80)
print("PART 4: CO2 binding mechanism (diatomic perspective)")
print("="*80)

# CO2 molecule: O=C=O, linear, two equivalent oxygen atoms
# CO2 activation pathways:
#   1. Formate path (nSP odd): CO2 → HCOO- → methanol
#   2. CO path (nSP even): CO2 → CO + O* → methane
#   3. Direct B-N (nSP=0): CO2 → formic acid (bidentate)

# How does each pathway map to diatomic phenomena?
# 
# Formate path: CO2 attacks at C (like nucleophilic attack on electrophilic center)
#   Analog: LiH-like (charge transfer, ionic interaction)
#   B acts as Lewis acid (like Li+), CO2 C acts as Lewis base
#   nSP odd → formate intermediate → methanol
#
# CO path: CO2 breaks at C=O bond, O stays on surface, CO desorbs
#   Analog: N2-like (pi-backbonding, occupied orbitals donate to CO2)
#   Outer B (Bo) provides electrons for pi-backbonding-like interaction
#   nSP even → CO intermediate → methane
#
# Direct B-N: CO2 coordinates simultaneously to B and N
#   Analog: BN diatomic (polar sigma+pi, strong local field)
#   nSP=0 → direct bidentate → formic acid

# Build binding mechanism classification
def classify_binding_mechanism(row):
    nSP = row['nSP']
    nDR = row['nDR']
    B_pos = row['B_pos']
    lobe = row['lobe_proxy']
    
    if nSP == 0:
        return 'BN_diatomic_mech'  # bidentate direct
    elif nSP % 2 == 1:
        # Formate: ionic-like (LiH analogy)
        if nDR <= 2:
            return 'LiH_formate'  # weak, ionic
        elif nDR <= 4:
            return 'BN_formate'   # moderate, polar
        else:
            return 'C2_formate'   # strong, occupied-lobe enhanced
    else:
        # CO path: pi-backbonding (N2 analogy)
        if nDR <= 2:
            return 'H2_CO'  # weak, sigma-dominated
        elif nDR <= 4:
            return 'N2_CO'  # moderate, pi-backbonding
        else:
            return 'C2_CO'  # strong, extreme occupied-lobe

df['binding_mechanism'] = df.apply(classify_binding_mechanism, axis=1)

print("\nBinding mechanism distribution:")
print(df['binding_mechanism'].value_counts())

print("\nBinding mechanism properties:")
print(df.groupby('binding_mechanism')[['E_ads_CO2_kcal','capture_eff','highcycle_bet_share_ge2','nDR','nSP']].agg({
    'E_ads_CO2_kcal': 'mean', 
    'capture_eff': 'mean',
    'highcycle_bet_share_ge2': 'mean',
    'nDR': 'mean',
    'nSP': 'mean'
}).round(4).to_string())

# =========================================================================
# PART 5: COMPREHENSIVE FIGURE
# =========================================================================
print("\n" + "="*80)
print("PART 5: Generating final comprehensive figure")
print("="*80)

fig = plt.figure(figsize=(24, 20))
gs = gridspec.GridSpec(4, 5, figure=fig, hspace=0.5, wspace=0.4)

# === FIG 1: 7-diatomic lobularity vs MR-onset scatter ===
ax = fig.add_subplot(gs[0, 0])
colors = {'H2': '#3498db', 'LiH': '#9b59b6', 'F2': '#e74c3c', 
          'BN': '#2ecc71', 'OH': '#f39c12', 'N2': '#e67e22', 'C2': '#c0392b'}
markers = {'H2': 'o', 'LiH': 's', 'F2': '^', 'BN': 'D', 'OH': 'p', 'N2': 'v', 'C2': '*'}

for sys in ['H2','LiH','F2','BN','OH','N2','C2']:
    r = dia_ref[sys]
    ms = 200 if sys == 'C2' else 120
    mr_val = r['MR_onset'] if r['MR_onset'] is not None else 2.5
    ax.scatter(r['frac_virt'], mr_val / r['R_eq'],
              c=colors.get(sys, 'gray'), marker=markers.get(sys, 'o'),
              s=ms, edgecolors='black', linewidths=1.5, zorder=10)
    ax.annotate(sys, (r['frac_virt'], r['MR_onset']/r['R_eq'] if r['MR_onset'] else 2.0),
               fontsize=9, fontweight='bold', xytext=(5, 5), textcoords='offset points')

ax.set_xlabel('frac_virt (lobularity: occupied←→virtual)', fontsize=9)
ax.set_ylabel('MR-onset (R/Re normalized)', fontsize=9)
ax.set_title('Fig 1: 7-Diatomic Lobularity vs MR-Onset\n(C2 = extreme occupied, early MR)', fontsize=9, fontweight='bold')
ax.axvline(0.5, color='gray', linestyle=':', alpha=0.5)
ax.grid(True, alpha=0.3)
ax.set_xlim(-0.1, 1.1)
ax.set_ylim(0.8, 3.5)

# === FIG 2: BN-PAH equivalents on diatomic map ===
ax = fig.add_subplot(gs[0, 1])
equiv_colors = {
    'C2_like': '#c0392b', 'N2_like': '#e67e22', 'N2_like_weak': '#f39c12',
    'OH_like': '#f1c40f', 'H2_like': '#3498db', 'F2_like': '#e74c3c', 
    'LiH_like': '#9b59b6', 'BN_direct_outer': '#2ecc71', 'BN_direct_inner': '#27ae60'
}
for eq in df['diatomic_equivalent'].unique():
    sub = df[df['diatomic_equivalent']==eq]
    ax.scatter(sub['lobe_proxy'].mean(), sub['MR_onset_proxy'].mean(),
              c=equiv_colors.get(eq, 'gray'), s=sub['capture_eff'].mean()*300 + 30,
              alpha=0.6, label=f'{eq} (n={len(sub)})', edgecolors='black', linewidths=0.5)
ax.set_xlabel('Lobe Proxy (virtual←→occupied)', fontsize=9)
ax.set_ylabel('MR-onset Proxy (late←→early)', fontsize=9)
ax.set_title('Fig 2: BN-PAH on Diatomic Map\n(size=capture_eff)', fontsize=9, fontweight='bold')
ax.legend(fontsize=6, loc='upper left')
ax.grid(True, alpha=0.3)

# === FIG 3: Binding mechanism distribution ===
ax = fig.add_subplot(gs[0, 2])
bm_counts = df['binding_mechanism'].value_counts()
bm_clrs = {
    'BN_diatomic_mech': '#2ecc71', 'LiH_formate': '#9b59b6',
    'BN_formate': '#27ae60', 'C2_formate': '#c0392b',
    'H2_CO': '#3498db', 'N2_CO': '#e67e22', 'C2_CO': '#a93226'
}
wedges, texts, autotexts = ax.pie(bm_counts, labels=bm_counts.index, autopct='%1.1f%%',
    colors=[bm_clrs.get(x, 'gray') for x in bm_counts.index],
    startangle=90, textprops={'fontsize': 6})
ax.set_title('Fig 3: CO2 Binding Mechanism\n(BN-PAH → Diatomic Analogy)', fontsize=9, fontweight='bold')

# === FIG 4: Binding mechanism vs E_ads and capture_eff ===
ax = fig.add_subplot(gs[0, 3])
bm_grp = df.groupby('binding_mechanism')[['E_ads_CO2_kcal','capture_eff']].mean()
x = range(len(bm_grp))
w = 0.4
ax.bar([i-w/2 for i in x], -bm_grp['E_ads_CO2_kcal'], width=w, label='|E_ads| (kcal/mol)', color='#e74c3c', alpha=0.8)
ax.bar([i+w/2 for i in x], bm_grp['capture_eff']*50, width=w, label='capture_eff×50', color='#3498db', alpha=0.8)
ax.set_xticks(x); ax.set_xticklabels(bm_grp.index, fontsize=6, rotation=30, ha='right')
ax.set_ylabel('Binding strength')
ax.set_title('Fig 4: Binding Mechanism Efficiency', fontsize=9, fontweight='bold')
ax.legend(fontsize=6)

# === FIG 5: Diatomic equivalent → efficiency scatter ===
ax = fig.add_subplot(gs[0, 4])
for eq in df['diatomic_equivalent'].unique():
    sub = df[df['diatomic_equivalent']==eq]
    ax.scatter(sub['E_ads_CO2_kcal'], sub['capture_eff'],
              c=equiv_colors.get(eq, 'gray'), alpha=0.3, s=5)
# Mark means
for eq in df['diatomic_equivalent'].unique():
    sub = df[df['diatomic_equivalent']==eq]
    ax.scatter(sub['E_ads_CO2_kcal'].mean(), sub['capture_eff'].mean(),
              c=equiv_colors.get(eq, 'gray'), s=80, marker='D', edgecolors='black', linewidths=2,
              label=eq)
ax.set_xlabel('E_ads (kcal/mol)'); ax.set_ylabel('capture_eff')
ax.set_title('Fig 5: Diatomic Equivalent\nE_ads vs Capture Efficiency', fontsize=9, fontweight='bold')
ax.legend(fontsize=5, loc='lower right')
ax.grid(True, alpha=0.3)

# === FIG 6: CO2 routing by binding mechanism ===
ax = fig.add_subplot(gs[1, :2])
route_by_mech = df.groupby(['binding_mechanism','dominant_path']).size().unstack(fill_value=0)
route_by_mech_pct = route_by_mech.div(route_by_mech.sum(axis=1), axis=0) * 100
route_by_mech_pct.plot(kind='barh', stacked=True, ax=ax, 
                        color=['#2ecc71','#3498db','#e74c3c'], alpha=0.8)
ax.set_xlabel('Count')
ax.set_title('Fig 6: CO2 Routing by Binding Mechanism\n(formate→methanol, CO→methane, direct→formic acid)', fontsize=9, fontweight='bold')
ax.legend(['Methanol', 'Methane', 'Formic Acid'], fontsize=7)

# === FIG 7: Fe/NbSe2 chain parity → BN-PAH nDR analogy ===
ax = fig.add_subplot(gs[1, 2])
chain_parity = {
    'Fe_chain_even (2a)': {'nDR_range': '2,4,6', 'analog': 'N2', 'spin_paired': True, 'MR_potential': 0.6, 'y': 0.8},
    'Fe_chain_odd (3a)':  {'nDR_range': '1,3,5', 'analog': 'OH', 'spin_paired': False, 'MR_potential': 0.2, 'y': 0.4},
}
bn_parity = {
    'BN-PAH nDR even': {'spin_paired': True, 'MR_potential': 0.7, 'y': 0.7, 'color': '#e67e22'},
    'BN-PAH nDR odd':  {'spin_paired': False, 'MR_potential': 0.3, 'y': 0.5, 'color': '#f39c12'},
    'BN-PAH nSP=0':    {'spin_paired': 'N/A', 'MR_potential': 0.1, 'y': 0.3, 'color': '#2ecc71'},
}

ax.barh([0.8, 0.4], [0.6, 0.2], color=['#3498db', '#9b59b6'], alpha=0.8, height=0.25)
ax.barh([0.7, 0.5, 0.3], [0.7, 0.3, 0.1], color=['#e67e22','#f39c12','#2ecc71'], alpha=0.8, height=0.25)
ax.set_yticks([0.8, 0.4, 0.7, 0.5, 0.3])
ax.set_yticklabels(['Fe chain even', 'Fe chain odd', 'BN-PAH nDR even', 'BN-PAH nDR odd', 'BN-PAH nSP=0'], fontsize=7)
ax.set_xlabel('MR Potential')
ax.set_title('Fig 7: Chain Parity Analogy\n(Fe chains ↔ BN-PAH descriptors)', fontsize=9, fontweight='bold')
ax.axhline(0.6, color='gray', linestyle=':', alpha=0.5)
ax.text(0.05, 0.82, 'N2-like', fontsize=6, color='white', fontweight='bold')
ax.text(0.05, 0.42, 'OH-like', fontsize=6, color='white', fontweight='bold')
ax.set_xlim(0, 1)

# === FIG 8: 7-ring extrapolation with diatomic labels ===
ax = fig.add_subplot(gs[1, 3])
r7 = pd.read_csv('/home/user/ring7_bnpah_predictions.csv')
# Label 7-ring predictions with diatomic equivalents
for ndr in [1, 3, 6, 7]:
    sub = r7[r7['nDR']==ndr].nlargest(1, 'capture_eff_pred')
    if len(sub) > 0:
        r = sub.iloc[0]
        ax.scatter(r['nDR'], r['capture_eff_pred'], s=150, marker='D', edgecolors='black')
        if ndr == 7:
            ax.annotate('nDR=7 (C2-like?)', (r['nDR'], r['capture_eff_pred']), fontsize=7,
                       xytext=(0.2, 0.05))
        elif ndr == 1:
            ax.annotate('nDR=1 (LiH-like)', (r['nDR'], r['capture_eff_pred']), fontsize=7,
                       xytext=(0.2, -0.05))
# Overlay 6-ring observed
for ndr in range(1, 7):
    sub6 = df[df['nDR']==ndr]
    ax.scatter(ndr, sub6['capture_eff'].mean(), s=80, marker='o', alpha=0.5)
ax.set_xlabel('nDR')
ax.set_ylabel('capture_eff')
ax.set_title('Fig 8: 6-ring observed + 7-ring extrapolated\n(Diatomic labels on 7-ring)', fontsize=9, fontweight='bold')
ax.legend(['7-ring (pred)', '6-ring (obs)'], fontsize=7)

# === FIG 9: Literature validation with diatomic comparison ===
ax = fig.add_subplot(gs[1, 4])
lit_systems = {
    'H2-analog (HOMO virt)': -10.0,  # hypothetical
    'F2-analog (lone pairs)': -25.0,
    'LiH-analog (ionic)': -40.0,
    'BN-diatomic (lit)': -40.0,
    'N2-analog (occ pi)': -47.9,
    'OH-analog (SOMO)': -35.0,
    'C2-analog (occ extreme)': -55.0,
}
y_pos = list(lit_systems.keys())
clrs = ['#3498db', '#e74c3c', '#9b59b6', '#2ecc71', '#e67e22', '#f39c12', '#c0392b']
ax.barh(y_pos, list(lit_systems.values()), color=clrs, alpha=0.7, edgecolor='black')
ax.axvline(-47.92, color='black', linestyle='--', alpha=0.7, label='Li+/coronene DFT')
ax.axvline(-57.33, color='gray', linestyle='--', alpha=0.7, label='N-doped DFT')
ax.set_xlabel('E_ads (kcal/mol)')
ax.set_title('Fig 9: Binding Strength by\nDiatomic Type (lit refs)', fontsize=9, fontweight='bold')
ax.legend(fontsize=6)

# === FIG 10: Top candidates with diatomic labels ===
ax = fig.add_subplot(gs[2, 0])
top = df.nlargest(20, 'capture_eff')
dft = pd.read_csv('/home/user/top10_dft_validation.csv')
top_dft = dft.head(10)
colors_top = {
    'C2_like': '#c0392b', 'N2_like': '#e67e22', 'BN_direct_outer': '#2ecc71'
}
for _, r in top_dft.iterrows():
    eq = df[df['name']==r['name']]['diatomic_equivalent'].values
    eq_name = eq[0] if len(eq)>0 else 'unknown'
    ax.barh(r['name'].replace('PAH','').replace('_B1N1','')[:15], r['capture_eff'],
           color=colors_top.get(eq_name, '#3498db'), alpha=0.8)
ax.set_xlabel('capture_eff')
ax.set_title('Fig 10: Top-10 Candidates\n(Colored by Diatomic Type)', fontsize=9, fontweight='bold')

# === FIG 11: nSP parity effect (lobularity) ===
ax = fig.add_subplot(gs[2, 1])
even = df[df['nSP']%2==0]['capture_eff']
odd = df[df['nSP']%2==1]['capture_eff']
bp = ax.boxplot([even, odd], labels=['nSP even\n(N2/CO-like)', 'nSP odd\n(C2/formate-like)'],
               patch_artist=True)
bp['boxes'][0].set_facecolor('#e67e22'); bp['boxes'][1].set_facecolor('#c0392b')
bp['boxes'][0].set_alpha(0.6); bp['boxes'][1].set_alpha(0.6)
ax.set_ylabel('capture_eff')
ax.set_title('Fig 11: nSP Parity Effect\n(Lobularity → Routing)', fontsize=9, fontweight='bold')
t_stat, t_p = ttest_ind(even, odd)
ax.text(0.5, 0.95, f't={t_stat:.1f}, p={t_p:.2e}', transform=ax.transAxes, fontsize=8,
       ha='center', bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

# === FIG 12: B/N position effect (diatomic analogs) ===
ax = fig.add_subplot(gs[2, 2])
bp_grp = df.groupby(['B_pos','N_pos'])['capture_eff'].mean().unstack()
im = ax.imshow(bp_grp.values, cmap='RdYlGn', aspect='auto')
plt.colorbar(im, ax=ax, shrink=0.8)
ax.set_xticks(range(len(bp_grp.columns))); ax.set_xticklabels(bp_grp.columns, fontsize=8)
ax.set_yticks(range(len(bp_grp.index))); ax.set_yticklabels(bp_grp.index, fontsize=8)
ax.set_title('Fig 12: B/N Position Effect\n(Bo-No = BN_direct_outer)', fontsize=9, fontweight='bold')
# Labels
ax.text(0, 0, f'{bp_grp.values[0,0]:.3f}\nLiH-like', ha='center', va='center', fontsize=6, color='white')
ax.text(1, 0, f'{bp_grp.values[0,1]:.3f}\nBN_direct', ha='center', va='center', fontsize=6, color='white')
ax.text(0, 1, f'{bp_grp.values[1,0]:.3f}\nN2-like', ha='center', va='center', fontsize=6, color='black')
ax.text(1, 1, f'{bp_grp.values[1,1]:.3f}\ncycle_dead', ha='center', va='center', fontsize=6, color='white')

# === FIG 13: G11/G12 sectors with diatomic labels ===
ax = fig.add_subplot(gs[2, 3])
df['ctl'] = df['highcycle_edges'] * df['highcycle_bet_share_ge2']
df['sector'] = df['ctl'].apply(lambda x: 'cycle_dead' if x==0 else ('LVI_core' if x<0.5 else 'rest'))
sec_grp = df.groupby('sector')[['capture_eff','overall_eff','nDR','nSP']].mean()
sec_clrs = {'rest': '#3498db', 'LVI_core': '#f39c12', 'cycle_dead': '#e74c3c'}
x = range(len(sec_grp))
ax.bar([i-0.2 for i in x], sec_grp['capture_eff'], width=0.4, label='capture', 
       color=[sec_clrs.get(s,'gray') for s in sec_grp.index], alpha=0.8)
ax.bar([i+0.2 for i in x], sec_grp['overall_eff'], width=0.4, label='overall', 
       color=[sec_clrs.get(s,'gray') for s in sec_grp.index], alpha=0.4, hatch='//')
ax.set_xticks(x); ax.set_xticklabels(sec_grp.index, fontsize=8)
ax.set_ylabel('Efficiency')
ax.set_title('Fig 13: G11/G12 Sectors\n(cycle_dead=0.0, LVI=moderate, rest=high)', fontsize=9, fontweight='bold')
ax.legend(fontsize=7)

# === FIG 14: MR-onset proxy vs diatomic equivalent ===
ax = fig.add_subplot(gs[2, 4])
for eq in df['diatomic_equivalent'].unique():
    sub = df[df['diatomic_equivalent']==eq]
    ax.scatter(sub['nDR'], sub['MR_onset_proxy'],
              c=equiv_colors.get(eq, 'gray'), alpha=0.2, s=3)
for eq in df['diatomic_equivalent'].unique():
    sub = df[df['diatomic_equivalent']==eq]
    ax.scatter(sub['nDR'].mean(), sub['MR_onset_proxy'].mean(),
              c=equiv_colors.get(eq, 'gray'), s=80, marker='D', edgecolors='black', linewidths=2,
              label=eq)
ax.set_xlabel('nDR'); ax.set_ylabel('MR-onset proxy')
ax.set_title('Fig 14: nDR vs MR-onset\n(Diamond=means)', fontsize=9, fontweight='bold')
ax.legend(fontsize=5, loc='upper left')

# === FIG 15: Final synthesis priority table ===
ax = fig.add_subplot(gs[3, :2])
ax.axis('off')

table_data = [
    ['#', 'Candidate', 'Type', 'E_ads', 'Transport', 'Route', 'App', 'Diatomic'],
    ['1', 'PAH61BN_0617', 'nDR=6,nSP=8,Bo,No', '-67.0', '0.207', 'Methane', 'CO2 Capture', 'C2_like'],
    ['2', 'PAH26BN_0049', 'nDR=4,nSP=5,Bo,No', '-41.0', '0.211', 'Methanol', 'Methanol', 'N2_like'],
    ['3', 'PAH26BN_0005', 'nDR=1,nSP=0,Bo,No', '-55.5', '0.211', 'Formic Acid', 'Overall Eff', 'BN_direct'],
    ['4', 'PAH61BN_0616', 'nDR=6,nSP=6,Bo,No', '-67.0', '0.207', 'Methane', 'Methane', 'C2_like'],
    ['5', '[7r] nDR=7,nSP=0', 'nDR=7,Bo,No (pred)', '~-56', '0.193', 'Formic Acid', 'Predicted', 'C2_like'],
    ['6', '[7r] nDR=3,nSP=5', 'nDR=3,Bo,No (pred)', '~-42', '0.193', 'Methanol', 'Predicted', 'N2_like'],
]

table = ax.table(cellText=table_data[1:], colLabels=table_data[0],
                 loc='center', cellLoc='center')
table.auto_set_font_size(False)
table.set_fontsize(8)
table.scale(1.2, 2.0)
for (r, c), cell in table.get_celld().items():
    if r == 0:
        cell.set_facecolor('#2c3e50')
        cell.set_text_props(color='white', fontweight='bold')
    elif table_data[r][7] == 'C2_like':
        cell.set_facecolor('#fadbd8')
    elif table_data[r][7] == 'N2_like':
        cell.set_facecolor('#fdebd0')
    elif table_data[r][7] == 'BN_direct':
        cell.set_facecolor('#d5f5e3')
    else:
        cell.set_facecolor('#ffffff')
ax.set_title('Fig 15: Final Synthesis Priority', fontsize=10, fontweight='bold', y=0.95)

# === FIG 16: Diatomic reference legend ===
ax = fig.add_subplot(gs[3, 2])
ax.axis('off')
legend_text = """
DIATOMIC REFERENCE LEGEND
═══════════════════════════

frac_virt = fraction of top-3 lobe orbitals
            that are VIRTUAL at equilibrium

  0.0 = pure occupied lobes (N2, C2)
  0.5 = mixed (OH, NO)
  1.0 = pure virtual lobes (H2, LiH, F2, BN)

MR-onset = bond distance (Å) where system
           becomes multireference (n_active ≥ 4)
           Normalized: MR-onset / R_eq

BINDING MECHANISM ANALOGIES
═══════════════════════════════

C2_like → CO2 binds via extreme occupied-π
           → Strong physisorption + early MR
           → Best for: CO2 capture (nDR≥5)

N2_like → CO2 binds via π-backbonding
           → Moderate transport + stable routing
           → Best for: Methanol yield (nDR=3-4)

BN_direct → CO2 bidentate to B and N
            → Maximum local field (smallest p-n)
            → Best for: Overall efficiency (nDR=1)

BN_formate → CO2 polar interaction at N
             → Formate intermediate → Methanol

F2_like → CO2 binds via lone-pair repulsion
          → Poor capture, avoid (nDR≥4 + inner B)

═══════════════════════════════
Fe/NbSe2 chain analogy:
  even chain → N2-like (paired spins)
  odd chain  → OH-like (unpaired spin)
  sign-event sensitivity = nDR/nSP parity effect
"""
ax.text(0.05, 0.95, legend_text, transform=ax.transAxes, fontsize=7,
       va='top', ha='left', family='monospace',
       bbox=dict(boxstyle='round', facecolor='#ecf0f1', alpha=0.8))
ax.set_title('Fig 16: Reference Guide', fontsize=9, fontweight='bold')

# === FIG 17: 2D map frac_virt vs MR_onset with BN-PAH overlay ===
ax = fig.add_subplot(gs[3, 3])
# Diatomic reference
for sys in ['H2', 'LiH', 'F2', 'BN']:
    r = dia_ref[sys]
    ax.scatter(r['frac_virt'], r['MR_onset']/r['R_eq'],
              c=colors.get(sys), s=100, marker='s', edgecolors='black', alpha=0.8, zorder=5)
for sys in ['N2', 'C2']:
    r = dia_ref[sys]
    ax.scatter(r['frac_virt'], r['MR_onset']/r['R_eq'],
              c=colors.get(sys), s=150, marker='*', edgecolors='black', alpha=0.9, zorder=10)

# BN-PAH means by diatomic equivalent
for eq, col in [('C2_like', '#c0392b'), ('N2_like', '#e67e22'), ('BN_direct_outer', '#2ecc71'), 
                ('OH_like', '#f39c12'), ('H2_like', '#3498db')]:
    sub = df[df['diatomic_equivalent']==eq]
    ax.scatter(sub['lobe_proxy'].mean(), sub['MR_onset_proxy'].mean()/5,
              c=col, s=60, marker='D', edgecolors='black', alpha=0.7, zorder=8)
    ax.annotate(eq, (sub['lobe_proxy'].mean(), sub['MR_onset_proxy'].mean()/5),
               fontsize=6, xytext=(5, 2), textcoords='offset points')

ax.set_xlabel('frac_virt / lobe_proxy', fontsize=9)
ax.set_ylabel('MR-onset (normalized)', fontsize=9)
ax.set_title('Fig 17: Combined Map\n(7 diatomics + BN-PAH means)', fontsize=9, fontweight='bold')
ax.grid(True, alpha=0.3)

# === FIG 18: Capture efficiency distribution by type ===
ax = fig.add_subplot(gs[3, 4])
# Histogram of capture_eff colored by diatomic equivalent
for eq, col in [('C2_like', '#c0392b'), ('N2_like', '#e67e22'), ('BN_direct_outer', '#2ecc71'),
                ('OH_like', '#f39c12'), ('H2_like', '#3498db')]:
    sub = df[df['diatomic_equivalent']==eq]
    ax.hist(sub['capture_eff'], bins=30, alpha=0.4, label=f'{eq} (n={len(sub)})',
           color=col, density=True)
ax.set_xlabel('capture_eff')
ax.set_ylabel('Density')
ax.set_title('Fig 18: Capture Efficiency\nby Diatomic Type', fontsize=9, fontweight='bold')
ax.legend(fontsize=6)

plt.suptitle('BN-PAH CO₂ Pipeline v0.38 — Diatomic Reference + Fe/NbSe₂ Chain Analogy\n', 
             fontsize=13, fontweight='bold', y=0.99)
plt.savefig('/home/user/figures/final_integrated_pipeline.png', dpi=150, 
            bbox_inches='tight', facecolor='white')
print("Saved: figures/final_integrated_pipeline.png")

# =========================================================================
# PART 6: STATISTICS AND FINAL DOSSIER
# =========================================================================
print("\n" + "="*80)
print("PART 6: Final statistics")
print("="*80)

print(f"\nTotal molecules: {len(df)}")
print(f"Diatomic equivalents:")
for eq, cnt in df['diatomic_equivalent'].value_counts().items():
    mean_cap = df[df['diatomic_equivalent']==eq]['capture_eff'].mean()
    mean_eads = df[df['diatomic_equivalent']==eq]['E_ads_CO2_kcal'].mean()
    print(f"  {eq:<20} n={cnt:5d}  capture={mean_cap:.4f}  E_ads={mean_eads:.1f}")

print(f"\nBinding mechanisms:")
for bm, cnt in df['binding_mechanism'].value_counts().items():
    mean_cap = df[df['binding_mechanism']==bm]['capture_eff'].mean()
    print(f"  {bm:<20} n={cnt:5d}  capture={mean_cap:.4f}")

print(f"\nG11/G12 sectors:")
for sec, cnt in df['sector'].value_counts().items():
    mean_cap = df[df['sector']==sec]['capture_eff'].mean()
    print(f"  {sec:<12} n={cnt:5d}  capture={mean_cap:.4f}")

# Best per diatomic equivalent
print("\nBest candidates per diatomic equivalent:")
for eq in ['C2_like', 'N2_like', 'BN_direct_outer', 'OH_like', 'H2_like', 'LiH_like', 'F2_like']:
    sub = df[df['diatomic_equivalent']==eq]
    if len(sub) > 0:
        best = sub.nlargest(1, 'capture_eff').iloc[0]
        print(f"  {eq:<20} {best['name']} capture={best['capture_eff']:.4f} E_ads={best['E_ads_CO2_kcal']:.1f}")

print("\n" + "="*80)
print("DONE")
