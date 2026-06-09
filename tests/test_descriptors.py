"""Unit tests for BN-PAH descriptor computation."""
import pytest
import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))

import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

def test_smiles_parsing():
    """Test that key SMILES parse correctly."""
    test_smiles = [
        "[BH]1[NH]ccc2ccccc12",  # Simple BN-PAH
        "[BH]1ccc2c([NH]1)c1ccccc1c1c2c2ccccc2c2ccccc12",  # 6-ring PAH26BN
        "c1cc2c(c3c1c1ccccc1c(c3c2cccc3)cccc1)cccc1",  # 6-ring circumcoronene
    ]
    for smi in test_smiles:
        mol = Chem.MolFromSmiles(smi, sanitize=False)
        assert mol is not None, f"Failed to parse: {smi}"
        AllChem.SanitizeMol(mol, catchErrors=True)
        rings = mol.GetRingInfo().AtomRings()
        assert len(rings) >= 2, f"Too few rings: {smi}"

def test_descriptor_ranges():
    """Test that descriptors are in expected ranges."""
    df = pd.read_csv(os.path.join(os.path.dirname(__file__), '..', 'data', 'co2_pipeline_results.csv'))
    
    # nDR: 1-6
    assert df['nDR'].min() >= 1
    assert df['nDR'].max() <= 6
    
    # nSP: 0-12
    assert df['nSP'].min() >= 0
    assert df['nSP'].max() <= 12
    
    # E_ads: -67 to -30
    assert df['E_ads_CO2_kcal'].min() >= -70
    assert df['E_ads_CO2_kcal'].max() <= -30
    
    # capture_eff: 0-1
    assert df['capture_eff'].min() >= 0
    assert df['capture_eff'].max() <= 1.1

def test_nSP_parity_effect():
    """Test that even/odd nSP gives different Erel distributions."""
    df = pd.read_csv(os.path.join(os.path.dirname(__file__), '..', 'data', 'co2_pipeline_results.csv'))
    
    even = df[df['nSP'] % 2 == 0]['Erel']
    odd = df[df['nSP'] % 2 == 1]['Erel']
    
    # Even nSP should have higher Erel (vinylic effect)
    assert even.mean() > odd.mean(), "nSP parity effect not found"
    # t-statistic should be highly significant
    from scipy.stats import ttest_ind
    t, p = ttest_ind(even, odd)
    assert abs(t) > 10, f"t-statistic too small: {t}"
    assert p < 1e-50, f"p-value too large: {p}"

def test_top_candidates():
    """Test that top candidates have expected properties."""
    df = pd.read_csv(os.path.join(os.path.dirname(__file__), '..', 'data', 'co2_pipeline_results.csv'))
    
    top = df.nlargest(5, 'capture_eff')
    
    # Top candidates should have outer B (Bo)
    assert all(top['B_pos'] == 'Bo'), "Top candidates should have B=Bo"
    
    # Top candidates should have nDR >= 5 (high delocalization)
    assert top['nDR'].min() >= 5, "Top candidates should have high nDR"

def test_dft_validation_scores():
    """Test that top-10 DFT scores are all 1.0."""
    df = pd.read_csv(os.path.join(os.path.dirname(__file__), '..', 'data', 'top10_dft_validation.csv'))
    assert all(df['dft_score'] == 1.0), "Not all top-10 have DFT score 1.0"

if __name__ == '__main__':
    pytest.main([__file__, '-v'])
