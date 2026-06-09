# GitHub Setup Instructions

## Prerequisites

1. GitHub account
2. Git installed
3. Zenodo account (for DOI)

## Steps to publish

### 1. Create GitHub repository

```bash
# Go to https://github.com/new
# Repository name: bnpah_co2_pipeline
# Description: Molecular graph descriptors for CO2 capture, transport, and routing
# Public: Yes
# Create repository
```

### 2. Add remote and push

```bash
cd bnpah_co2_pipeline
git remote add origin https://github.com/YOUR_USERNAME/bnpah_co2_pipeline.git
git branch -M main
git push -u origin main
```

### 3. Get Zenodo DOI

1. Go to https://zenodo.org
2. Log in with GitHub
3. Click "GitHub" tab → find `bnpah_co2_pipeline`
4. Toggle the repository ON
5. Zenodo will automatically create a badge
6. Update `CITATION.cff` and `README.md` with the DOI badge

```markdown
[![DOI](https://zenodo.org/badge/XXXXX.svg)](https://zenodo.org/XXXXX)
```

### 4. Update CITATION.cff

Edit `CITATION.cff` and replace `repository-code` URL and add the Zenodo DOI:

```yaml
repository-code: "https://github.com/YOUR_USERNAME/bnpah_co2_pipeline"
doi: "10.5281/zenodo.XXXXX"
```

### 5. Add GitHub Actions (optional)

Create `.github/workflows/test.yml`:

```yaml
name: Tests
on: [push, pull_request]
jobs:
  test:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v4
      - uses: actions/setup-python@v5
        with:
          python-version: '3.11'
      - run: pip install rdkit networkx scikit-learn pandas numpy matplotlib scipy pytest
      - run: pytest tests/
```

## Download COMPAS-4 data (required for re-run)

The COMPAS-4D_new.csv file is NOT included in the repo (too large, ~30 MB compressed).

To download:

```bash
# Option 1: Direct download from GitLab
wget https://gitlab.com/porannegroup/compas/-/raw/main/COMPAS-4/BNPBH_csvs/COMPAS-4D_new.csv
mv COMPAS-4D_new.csv data/

# Option 2: Clone the COMPAS repo
git clone https://gitlab.com/porannegroup/compas.git
cp compas/COMPAS-4/BNPBH_csvs/COMPAS-4D_new.csv data/
```

After downloading, re-run the pipeline:

```bash
python src/bnp_compas_analysis.py
python src/co2_pipeline_final.py
python src/extended_validation_dft.py
```

## Git LFS (if needed for large DFT outputs)

```bash
git lfs install
git lfs track "*.xyz"
git lfs track "*.out"
git add .gitattributes
```

## File size summary

| Directory | Size | Notes |
|:----------|-----:|:------|
| data/ | 22 MB | CSV files, COMPAS-4 results |
| figures/ | 2.2 MB | PNG figures |
| dft_inputs/ | 304 KB | ORCA/Gaussian inputs |
| ring7_structures/ | 160 KB | 7-ring isomers |
| **Total** | **33 MB** | No LFS needed |

## License

MIT License — see `LICENSE` file.
