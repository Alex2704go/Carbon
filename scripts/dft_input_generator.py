"""
Generate DFT input files for top-10 BN-PAH CO2 candidates.
ORCA (.inp) and Gaussian (.gjf) input files + batch submission scripts.
"""
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
import warnings
warnings.filterwarnings('ignore')
import os

os.makedirs('/home/user/dft_inputs/orca', exist_ok=True)
os.makedirs('/home/user/dft_inputs/gaussian', exist_ok=True)
os.makedirs('/home/user/dft_inputs/structures', exist_ok=True)

dft = pd.read_csv('/home/user/top10_dft_validation.csv')
print(f"Processing {len(dft)} candidates...")

def embed_3d(smi):
    """Embed SMILES to 3D using RDKit"""
    try:
        # Fix nonstandard atoms
        smi_fix = smi.replace('[BH]', 'B').replace('[NH]', 'N')
        mol = Chem.MolFromSmiles(smi_fix, sanitize=False)
        AllChem.SanitizeMol(mol, catchErrors=True)
        result = AllChem.EmbedMolecule(mol, useRandomCoords=True)
        if result == -1:
            return None
        AllChem.MMFFOptimizeMolecule(mol, maxIters=300)
        return mol
    except:
        return None

def get_mol_info(mol):
    """Extract atom list and coordinates"""
    if mol is None:
        return None, None
    conf = mol.GetConformer()
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    coords = [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
              for i in range(mol.GetNumAtoms())]
    return symbols, coords

def write_xyz(symbols, coords, path, comment=""):
    with open(path, 'w') as f:
        f.write(f"{len(symbols)}\n{comment}\n")
        for s, c in zip(symbols, coords):
            f.write(f"  {s:2s}  {c[0]:12.6f}  {c[1]:12.6f}  {c[2]:12.6f}\n")

def place_co2(symbols, coords, mode):
    """Add CO2 to geometry. mode: 'bidentate', 'monodentate', 'physisorption'"""
    # Find centroid and B/N positions
    cx = np.mean([c[0] for c in coords])
    cy = np.mean([c[1] for c in coords])
    cz = np.mean([c[2] for c in coords])
    
    b_pos = n_pos = None
    for s, c in zip(symbols, coords):
        if s == 'B': b_pos = c
        if s == 'N': n_pos = c
    
    if mode == 'bidentate' and b_pos and n_pos:
        c_x = (b_pos[0]+n_pos[0])/2; c_y = (b_pos[1]+n_pos[1])/2; c_z = cz+3.0
    elif mode == 'monodentate' and n_pos:
        c_x, c_y, c_z = n_pos[0], n_pos[1], cz+2.8
    else:  # physisorption
        c_x, c_y, c_z = cx, cy, cz+3.5
    
    # CO2: C-O bond = 1.16 Å, linear
    o1 = [c_x+1.16, c_y, c_z]
    o2 = [c_x-1.16, c_y, c_z]
    
    return symbols+['C','O','O'], coords+[[c_x,c_y,c_z], o1, o2]

# Process each molecule
results = []
for _, row in dft.iterrows():
    name = row['name'].replace('/','_')
    smi = row['smi']
    nSP = int(row['nSP_x'])
    nDR = int(row['nDR_x'])
    E_ads = row['E_ads_kcal']
    bf = row['barrier_formate_kcal']
    bc = row['barrier_co_kcal']
    
    # Determine modes
    if nSP == 0:
        co2_mode = 'bidentate'; ts_type = 'direct'
    elif nSP <= 2:
        co2_mode = 'monodentate'; ts_type = 'formate'
    elif nSP % 2 == 0:
        co2_mode = 'physisorption'; ts_type = 'co'
    else:
        co2_mode = 'physisorption'; ts_type = 'formate'
    
    mol = embed_3d(smi)
    
    if mol is not None:
        sym, coords = get_mol_info(mol)
        n_at = len(sym)
        
        # XYZ files
        write_xyz(sym, coords, f"/home/user/dft_inputs/structures/{name}_mol.xyz",
                  f"{name}, nDR={nDR}, nSP={nSP}")
        
        sym_ads, coords_ads = place_co2(sym, coords, co2_mode)
        write_xyz(sym_ads, coords_ads, f"/home/user/dft_inputs/structures/{name}_co2_ads.xyz",
                  f"{name}+CO2 ({co2_mode}), E_ads={E_ads} kcal/mol, bf={bf}, bc={bc}")
        
        # ORCA inputs
        inp = f"""! PBE0 def2-TZVP EnFreq Opt RI Def2/J D4
%maxcore 4000
%pal nprocs 16 end
* xyzfile 0 1 structures/{name}_mol.xyz
"""
        with open(f'/home/user/dft_inputs/orca/{name}_opt_sp.inp','w') as f: f.write(inp)
        
        ts_inp = f"""! PBE0 def2-TZVP Opt TS NumFreq RI Def2/J D4
! Predicted barrier: {bf:.1f} kcal/mol ({ts_type} path)
%maxcore 4000
%pal nprocs 16 end
* xyzfile 0 1 structures/{name}_mol.xyz
"""
        with open(f'/home/user/dft_inputs/orca/{name}_ts_{ts_type}.inp','w') as f: f.write(ts_inp)
        
        sp_inp = f"""! PBE0 def2-TZVP SP RI Def2/J D4
! CO2 adsorption energy calculation, E_ads_pred={E_ads:.1f} kcal/mol
%maxcore 4000
%pal nprocs 16 end
* xyzfile 0 1 structures/{name}_co2_ads.xyz
"""
        with open(f'/home/user/dft_inputs/orca/{name}_co2_sp.inp','w') as f: f.write(sp_inp)
        
        # Gaussian inputs
        gjf_opt = f"""%nproc=16 %mem=8GB %chk={name}.chk
# PBE0/def2tzvp opt freq

{name} geometry optimization

0 1
"""
        for s, c in zip(sym, coords):
            gjf_opt += f"  {s:2s}  {c[0]:12.6f}  {c[1]:12.6f}  {c[2]:12.6f}\n"
        gjf_opt += "\n"
        with open(f'/home/user/dft_inputs/gaussian/{name}_opt_freq.gjf','w') as f: f.write(gjf_opt)
        
        gjf_sp = f"""%nproc=16 %mem=8GB %chk={name}_co2.chk
# PBE0/def2tzvp sp

{name} + CO2 single point

0 1
"""
        for s, c in zip(sym_ads, coords_ads):
            gjf_sp += f"  {s:2s}  {c[0]:12.6f}  {c[1]:12.6f}  {c[2]:12.6f}\n"
        gjf_sp += "\n"
        with open(f'/home/user/dft_inputs/gaussian/{name}_co2_sp.gjf','w') as f: f.write(gjf_sp)
        
        results.append({'name':name,'smi':smi,'nSP':nSP,'nDR':nDR,'co2_mode':co2_mode,
                        'ts_type':ts_type,'E_ads_pred':E_ads,'bf_pred':bf,'bc_pred':bc,
                        'status':'OK','n_atoms':n_at,'n_atoms_ads':len(sym_ads),
                        'orca_opt':f'{name}_opt_sp.inp',
                        'orca_ts':f'{name}_ts_{ts_type}.inp',
                        'orca_sp':f'{name}_co2_sp.inp',
                        'gau_opt':f'{name}_opt_freq.gjf',
                        'gau_sp':f'{name}_co2_sp.gjf'})
        print(f"  {name}: OK, {n_at} atoms + CO2 ({len(sym_ads)}), {co2_mode}")
    else:
        results.append({'name':name,'smi':smi,'nSP':nSP,'nDR':nDR,'co2_mode':co2_mode,
                        'ts_type':ts_type,'E_ads_pred':E_ads,'bf_pred':bf,'bc_pred':bc,
                        'status':'FAILED','n_atoms':0,'n_atoms_ads':0,
                        'orca_opt':None,'orca_ts':None,'orca_sp':None,
                        'gau_opt':None,'gau_sp':None})
        print(f"  {name}: FAILED (RDKit embed)")

# Save summary
rdf = pd.DataFrame(results)
rdf.to_csv('/home/user/dft_inputs/dft_input_summary.csv', index=False)

# Batch scripts
ok = rdf[rdf['status']=='OK']

orca_batch = """#!/bin/bash
#SBATCH --job-name=BNPAH_DFT_ORCA
#SBATCH --nodes=1 --ntasks-per-node=16 --time=168:00:00 --mem=64GB
module load orca/6.0.0
INDIR="/home/user/dft_inputs/orca"
OUTDIR="/home/user/dft_inputs/orca/output"
mkdir -p $OUTDIR
FILES=(
"""
for _, r in ok.iterrows():
    orca_batch += f'  "{r["name"]}_opt_sp.inp"\n'
    orca_batch += f'  "{r["name"]}_co2_sp.inp"\n'
orca_batch += """)
for f in "${FILES[@]}"; do
    base="${f%.inp}"
    echo "Running $f..."
    $ORCA_ROOT/orca $INDIR/$f > $OUTDIR/${base}.out 2>&1
done
echo "ORCA batch complete."
"""
with open('/home/user/dft_inputs/run_orca_batch.sh','w') as f: f.write(orca_batch)

gau_batch = """#!/bin/bash
#SBATCH --job-name=BNPAH_DFT_Gau
#SBATCH --nodes=1 --ntasks-per-node=16 --time=168:00:00 --mem=64GB
module load gaussian/g16_c01
INDIR="/home/user/dft_inputs/gaussian"
OUTDIR="/home/user/dft_inputs/gaussian/output"
mkdir -p $OUTDIR
FILES=(
"""
for _, r in ok.iterrows():
    gau_batch += f'  "{r["name"]}_opt_freq.gjf"\n'
    gau_batch += f'  "{r["name"]}_co2_sp.gjf"\n'
gau_batch += """)
for f in "${FILES[@]}"; do
    base="${f%.gjf}"
    echo "Running $f..."
    g16 $INDIR/$f $OUTDIR/${base}.log
done
echo "Gaussian batch complete."
"""
with open('/home/user/dft_inputs/run_gaussian_batch.sh','w') as f: f.write(gau_batch)

print(f"\n=== SUMMARY ===")
print(f"  OK: {len(ok)}, FAILED: {len(rdf)-len(ok)}")
print(f"  ORCA inputs: {ok['orca_opt'].count() + ok['orca_sp'].count()}")
print(f"  Gaussian inputs: {ok['gau_opt'].count() + ok['gau_sp'].count()}")
print(f"  XYZ structures: {len(ok)*2}")
print(f"\nFiles:")
print(f"  dft_inputs/dft_input_summary.csv")
print(f"  dft_inputs/orca/*.inp")
print(f"  dft_inputs/gaussian/*.gjf")
print(f"  dft_inputs/structures/*.xyz")
print(f"  dft_inputs/run_orca_batch.sh")
print(f"  dft_inputs/run_gaussian_batch.sh")
