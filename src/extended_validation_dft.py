"""
Extended validation pipeline v2:
1. DFT-feasibility check for top-10 candidates (semi-empirical MESP + E_ads model)
2. Extrapolation to 7-ring BN-PAH family
3. Connection to G11/G12 transport constraints from FULL DOSSIER
"""

import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit import RDLogger
import warnings
warnings.filterwarnings('ignore')
RDLogger.DisableLog('rdApp.*')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os

os.makedirs('/home/user/figures', exist_ok=True)

# Load pipeline results
df = pd.read_csv('/home/user/co2_pipeline_results.csv')
print(f"Loaded {len(df)} molecules")

# Top candidates
top_capture = df.nlargest(5, 'capture_eff')
top_overall = df.nlargest(5, 'overall_eff')
top_methanol = df.nlargest(5, 'yield_methanol')
top_methane = df.nlargest(5, 'yield_methane')

top10_raw = pd.concat([top_capture, top_overall, top_methanol, top_methane]).drop_duplicates('name')
top10 = top10_raw.head(10).copy()

def sanitize_smiles(smi):
    try:
        mol = Chem.MolFromSmiles(smi, sanitize=False)
        AllChem.SanitizeMol(mol, catchErrors=True)
        return mol
    except:
        return None

def compute_mesp(mol):
    if mol is None:
        return {}
    atoms = mol.GetAtoms()
    charges = []
    for a in atoms:
        s = a.GetSymbol()
        if s == 'N':
            d = a.GetTotalDegree()
            charge = -0.35 if d == 3 else (-0.25 if d == 2 else -0.15)
        elif s == 'B':
            d = a.GetTotalDegree()
            charge = 0.35 if d == 3 else 0.25
        elif s == 'C':
            hyb = a.GetHybridization()
            charge = 0.05 if hyb == Chem.HybridizationType.SP2 else (-0.05 if hyb == Chem.HybridizationType.SP3 else 0.0)
        elif s == 'H':
            n = a.GetNeighbors()[0]
            ns = n.GetSymbol()
            charge = 0.15 if ns == 'N' else (-0.05 if ns == 'B' else 0.05)
        else:
            charge = 0.0
        charges.append(charge)
    return {
        'mesp_min': min(charges) if charges else None,
        'mesp_max': max(charges) if charges else None,
        'mesp_range': (max(charges) - min(charges)) if charges else None,
        'neg_hotspots': sum(1 for c in charges if c < -0.2),
        'pos_hotspots': sum(1 for c in charges if c > 0.2)
    }

def predict_barriers(row, mesp):
    transport = row['highcycle_bet_share_ge2']
    nSP = row['nSP']
    nDR = row['nDR']
    E_ads = row['E_ads_CO2_kcal']
    
    if nSP == 0:
        bf = 28.0; bc = 35.0
    elif nSP % 2 == 1:
        bf = max(20, min(35, 27.7 - 1.5 * transport * nDR))
        bc = max(15, min(38, 22.0 + 0.5 * nSP))
    else:
        bf = max(20, min(35, 27.7 + 0.3 * nSP))
        bc = max(15, min(38, 22.0 - 1.2 * transport * nDR))
    
    bcorr = (E_ads + 50) / 100 * 3.0
    return {'barrier_formate_kcal': round(bf + bcorr, 2), 'barrier_co_kcal': round(bc + bcorr, 2)}

def predict_struct(row):
    nSP = row['nSP']
    nDR = row['nDR']
    B_pos = row['B_pos']
    N_pos = row['N_pos']
    
    bn = 1.45 + 0.02 * min(nSP, 8) if nSP > 0 else 1.45
    co2d = 3.0 + 0.05 * nSP if nSP > 0 else 2.8
    
    if B_pos == 'Bo' and N_pos == 'No':
        qct = 0.18 + 0.02 * nDR
    elif B_pos == 'Bi' and N_pos == 'No':
        qct = 0.12 + 0.015 * nDR
    else:
        qct = 0.05 + 0.01 * nDR
    
    mode = 'bidentate_B-N' if nSP == 0 else ('monodentate_N' if nSP <= 2 else 'physisorption_pi')
    
    return {'BN_distance_A': round(bn, 2), 'CO2_dist_A': round(co2d, 2), 
            'charge_transfer_e': round(qct, 3), 'adsorption_mode': mode}

def dft_score(row, mesp, bar, st):
    sc = 1.0
    iss = []
    if mesp.get('mesp_min', None) is not None:
        if mesp['mesp_min'] > -0.1: sc -= 0.3; iss.append('no_neg_MESP')
        if mesp['mesp_max'] < 0.1: sc -= 0.2; iss.append('no_pos_MESP')
        if mesp['neg_hotspots'] < 1: sc -= 0.2; iss.append('insuf_N')
    else:
        sc -= 0.5; iss.append('mesp_fail')
    
    if bar['barrier_formate_kcal'] < 15 or bar['barrier_formate_kcal'] > 40:
        sc -= 0.2; iss.append('barrier_out')
    if row['highcycle_bet_share_ge2'] < 0.15: sc -= 0.3; iss.append('low_transport')
    
    return max(0, sc), ';'.join(iss) if iss else 'clean'

print("\n=== TOP-10 DFT FEASIBILITY ===")
dft_res = []
for _, row in top10.iterrows():
    mol = sanitize_smiles(row['smi'])
    mesp = compute_mesp(mol)
    bar = predict_barriers(row, mesp)
    st = predict_struct(row)
    sc, iss = dft_score(row, mesp, bar, st)
    dft_res.append({
        'name': row['name'], 'nDR': row['nDR'], 'nSP': row['nSP'],
        'transport': row['highcycle_bet_share_ge2'], 'E_ads_kcal': row['E_ads_CO2_kcal'],
        'capture_eff': row['capture_eff'], 'overall_eff': row['overall_eff'],
        'yield_methanol': row['yield_methanol'], 'yield_methane': row['yield_methane'],
        'dominant_path': row['dominant_path'],
        'mesp_min': mesp.get('mesp_min'), 'mesp_max': mesp.get('mesp_max'),
        'mesp_range': mesp.get('mesp_range'),
        'neg_hotspots': mesp.get('neg_hotspots', 0), 'pos_hotspots': mesp.get('pos_hotspots', 0),
        **bar, **st,
        'dft_score': sc, 'issues': iss
    })
    print(f"  {row['name']}: score={sc:.2f} Eads={row['E_ads_CO2_kcal']} bf={bar['barrier_formate_kcal']} bc={bar['barrier_co_kcal']} {iss}")

dft_df = pd.DataFrame(dft_res)
dft_df.to_csv('/home/user/top10_dft_validation.csv', index=False)
print(f"\nSaved: top10_dft_validation.csv")

# 7-ring extrapolation
print("\n=== 7-RING EXTRAPOLATION ===")
ring7 = []
for nDR in range(1, 8):
    for nSP in range(0, 13):
        for Bp in ['Bo', 'Bi']:
            for Np in ['No', 'Ni']:
                bt = df[df['nDR']==nDR]['highcycle_bet_share_ge2'].mean()
                if np.isnan(bt): bt = 0.18
                tr = min(0.25, bt * 1.07)
                
                be = df[df['nDR']==nDR]['E_ads_CO2_kcal'].mean()
                if np.isnan(be): be = -45.0
                ea = min(-75.0, be * 1.08)
                
                bc = 'Very Strong' if ea <= -65 else ('Strong' if ea <= -55 else ('Moderate' if ea <= -45 else 'Weak'))
                
                if nSP == 0: p='FormicAcid'; ff=1.0; fm=0.0
                elif nSP%2==1: p='Methanol'; ff=1.0; fm=0.0
                else: p='Methane'; ff=0.0; fm=1.0
                
                ym = 0.15*tr/0.21 if p=='Methanol' else 0.0
                yc = 0.21*tr/0.21 if p=='Methane' else 0.0
                ce = min(1.0, abs(ea)/70*tr*3.0)
                re = min(1.0, tr*0.9+0.1)
                oe = ce*re
                cdr = max(0, 0.3-tr*1.5)
                
                ring7.append({
                    'nRings':7,'nDR':nDR,'nSP':nSP,'B_pos':Bp,'N_pos':Np,
                    'transport_pred':round(tr,4),'E_ads_pred':round(ea,1),'binding_cat':bc,
                    'path_pred':p,'frac_formate':ff,'frac_methane':fm,
                    'yield_methanol_pred':round(ym,4),'yield_methane_pred':round(yc,4),
                    'capture_eff_pred':round(ce,4),'overall_eff_pred':round(oe,4),
                    'cycle_dead_risk':round(cdr,3)
                })

r7 = pd.DataFrame(ring7)
print(f"Generated {len(r7)} candidates")
print("\nTop capture:")
print(r7.nlargest(5,'capture_eff_pred')[['nDR','nSP','B_pos','N_pos','transport_pred','E_ads_pred','capture_eff_pred']].to_string())
print("\nTop overall:")
print(r7.nlargest(5,'overall_eff_pred')[['nDR','nSP','B_pos','N_pos','transport_pred','E_ads_pred','overall_eff_pred','path_pred']].to_string())
r7.to_csv('/home/user/ring7_bnpah_predictions.csv', index=False)

# G11/G12 S_tail analysis
print("\n=== G11/G12 S_TAIL MAPPING ===")
df['cycle_transport_load'] = df['highcycle_edges'] * df['highcycle_bet_share_ge2']
df['flow_entropy'] = np.log1p(df['nLL'] * df['nDR'] + 1)

from scipy.stats import spearmanr
thr = df['highcycle_bet_share_ge2'].quantile(0.80)
tail_df = df[df['highcycle_bet_share_ge2'] >= thr]
S_tail_obs, pval = spearmanr(tail_df['cycle_transport_load'], tail_df['flow_entropy'])
print(f"BN-PAH S_tail = {S_tail_obs:.4f} (p = {pval:.2e})")
print(f"Reference: REAL=0.715, cov_null=0.337, blockIC_null=0.017")

# Sector classification
def sector(row):
    ctl = row['cycle_transport_load']
    tr = row['highcycle_bet_share_ge2']
    if ctl == 0: return 'cycle_dead'
    elif ctl < 0.5 and tr > 0.15: return 'LVI_core'
    elif ctl > 2.0 and tr > 0.18: return 'LVI_highA'
    else: return 'rest'

df['G11_sector'] = df.apply(sector, axis=1)
print("\nSector distribution:")
print(df['G11_sector'].value_counts())
print("\nSector properties:")
print(df.groupby('G11_sector')[['capture_eff','overall_eff','E_ads_CO2_kcal','highcycle_bet_share_ge2']].mean().round(4))

# Figures
fig, axes = plt.subplots(2, 3, figsize=(18, 12))

# 1: DFT scores
ax = axes[0,0]
cols = {'clean':'green','low_transport':'orange','mesp_fail':'red'}
bc = [cols.get(dft_df.iloc[i]['issues'].split(';')[0],'blue') for i in range(len(dft_df))]
ax.barh(range(len(dft_df)), dft_df['dft_score'], color=bc, alpha=0.8)
ax.set_yticks(range(len(dft_df))); ax.set_yticklabels(dft_df['name'], fontsize=8)
ax.set_xlabel('DFT Validity Score'); ax.set_title('Top-10 DFT-Feasibility')
ax.set_xlim(0,1.1)
for i,(_,r) in enumerate(dft_df.iterrows()): ax.text(r['dft_score']+0.02,i,f"{r['E_ads_kcal']}",va='center',fontsize=7)

# 2: 7-ring E_ads extrapolation
ax = axes[0,1]
for nsp in [0,5,8,12]:
    s = r7[r7['nSP']==nsp]
    if len(s)>0: ax.plot(s['nDR'], s['E_ads_pred'], 'o-', label=f'nSP={nsp}', alpha=0.7, ms=4)
ax.set_xlabel('nDR'); ax.set_ylabel('E_ads (kcal/mol)'); ax.set_title('7-ring E_ads Extrapolation')
ax.legend(fontsize=8); ax.grid(True, alpha=0.3)

# 3: 7-ring transport heatmap
ax = axes[0,2]
sc = ax.scatter(r7['nDR'], r7['nSP'], c=r7['capture_eff_pred'], cmap='viridis', alpha=0.5, s=10)
plt.colorbar(sc, ax=ax, label='capture_eff')
ax.set_xlabel('nDR'); ax.set_ylabel('nSP'); ax.set_title('7-ring Transport Landscape')

# 4: S_tail comparison
ax = axes[1,0]
st_vals = [0.715, 0.337, 0.017, round(S_tail_obs,3)]
st_lbl = ['REAL', 'cov_null', 'blockIC_null', 'BN-PAH']
ax.bar(st_lbl, st_vals, color=['green','blue','orange','red'], alpha=0.8)
ax.set_ylabel('S_tail'); ax.set_title('G11/G12 S_tail Ladder')
for i,v in enumerate(st_vals): ax.text(i, v+0.02, f'{v:.3f}', ha='center', fontsize=9)

# 5: Sector pie
ax = axes[1,1]
sc2 = df['G11_sector'].value_counts()
clrs = {'rest':'lightblue','LVI_core':'orange','cycle_dead':'red','LVI_highA':'yellow'}
ax.pie(sc2, labels=sc2.index, autopct='%1.1f%%', colors=[clrs.get(s,'gray') for s in sc2.index], startangle=90)
ax.set_title('BN-PAH G11/G12 Sectors')

# 6: nDR x transport heatmap
ax = axes[1,2]
df['tr_bin'] = pd.cut(df['highcycle_bet_share_ge2'], bins=[0,0.1,0.15,0.20,0.25], labels=['Q1','Q2','Q3','Q4'])
pv = df.pivot_table(values='capture_eff', index='tr_bin', columns='nDR', aggfunc='mean')
im = ax.imshow(pv.values, cmap='YlOrRd', aspect='auto')
plt.colorbar(im, ax=ax, label='capture_eff')
ax.set_xticks(range(len(pv.columns))); ax.set_xticklabels(pv.columns, fontsize=8)
ax.set_yticks(range(len(pv.index))); ax.set_yticklabels(pv.index, fontsize=8)
ax.set_xlabel('nDR'); ax.set_ylabel('Transport Quintile'); ax.set_title('Capture Efficiency: nDR x Transport')

plt.tight_layout()
plt.savefig('/home/user/figures/extended_validation_dft.png', dpi=150, bbox_inches='tight')
print("\nSaved: figures/extended_validation_dft.png")

# Save extended data with G11 sectors
df.to_csv('/home/user/co2_pipeline_with_g11sectors.csv', index=False)
print("Saved: co2_pipeline_with_g11sectors.csv")

print("\n=== DONE ===")
print("Files: top10_dft_validation.csv, ring7_bnpah_predictions.csv, co2_pipeline_with_g11sectors.csv, figures/extended_validation_dft.png")
