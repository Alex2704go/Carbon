#!/bin/bash
#SBATCH --job-name=BNPAH_DFT_ORCA
#SBATCH --nodes=1 --ntasks-per-node=16 --time=168:00:00 --mem=64GB
module load orca/6.0.0
INDIR="/home/user/dft_inputs/orca"
OUTDIR="/home/user/dft_inputs/orca/output"
mkdir -p $OUTDIR
FILES=(
  "PAH61BN_0609_B1N1_opt_sp.inp"
  "PAH61BN_0609_B1N1_co2_sp.inp"
  "PAH61BN_0615_B1N1_opt_sp.inp"
  "PAH61BN_0615_B1N1_co2_sp.inp"
  "PAH61BN_0616_B1N1_opt_sp.inp"
  "PAH61BN_0616_B1N1_co2_sp.inp"
  "PAH61BN_0617_B1N1_opt_sp.inp"
  "PAH61BN_0617_B1N1_co2_sp.inp"
  "PAH61BN_0618_B1N1_opt_sp.inp"
  "PAH61BN_0618_B1N1_co2_sp.inp"
  "PAH26BN_0001_B1N1_opt_sp.inp"
  "PAH26BN_0001_B1N1_co2_sp.inp"
  "PAH26BN_0005_B1N1_opt_sp.inp"
  "PAH26BN_0005_B1N1_co2_sp.inp"
  "PAH26BN_0026_B1N1_opt_sp.inp"
  "PAH26BN_0026_B1N1_co2_sp.inp"
  "PAH26BN_0027_B1N1_opt_sp.inp"
  "PAH26BN_0027_B1N1_co2_sp.inp"
  "PAH26BN_0052_B1N1_opt_sp.inp"
  "PAH26BN_0052_B1N1_co2_sp.inp"
)
for f in "${FILES[@]}"; do
    base="${f%.inp}"
    echo "Running $f..."
    $ORCA_ROOT/orca $INDIR/$f > $OUTDIR/${base}.out 2>&1
done
echo "ORCA batch complete."
