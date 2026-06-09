#!/bin/bash
#SBATCH --job-name=BNPAH_DFT_Gau
#SBATCH --nodes=1 --ntasks-per-node=16 --time=168:00:00 --mem=64GB
module load gaussian/g16_c01
INDIR="/home/user/dft_inputs/gaussian"
OUTDIR="/home/user/dft_inputs/gaussian/output"
mkdir -p $OUTDIR
FILES=(
  "PAH61BN_0609_B1N1_opt_freq.gjf"
  "PAH61BN_0609_B1N1_co2_sp.gjf"
  "PAH61BN_0615_B1N1_opt_freq.gjf"
  "PAH61BN_0615_B1N1_co2_sp.gjf"
  "PAH61BN_0616_B1N1_opt_freq.gjf"
  "PAH61BN_0616_B1N1_co2_sp.gjf"
  "PAH61BN_0617_B1N1_opt_freq.gjf"
  "PAH61BN_0617_B1N1_co2_sp.gjf"
  "PAH61BN_0618_B1N1_opt_freq.gjf"
  "PAH61BN_0618_B1N1_co2_sp.gjf"
  "PAH26BN_0001_B1N1_opt_freq.gjf"
  "PAH26BN_0001_B1N1_co2_sp.gjf"
  "PAH26BN_0005_B1N1_opt_freq.gjf"
  "PAH26BN_0005_B1N1_co2_sp.gjf"
  "PAH26BN_0026_B1N1_opt_freq.gjf"
  "PAH26BN_0026_B1N1_co2_sp.gjf"
  "PAH26BN_0027_B1N1_opt_freq.gjf"
  "PAH26BN_0027_B1N1_co2_sp.gjf"
  "PAH26BN_0052_B1N1_opt_freq.gjf"
  "PAH26BN_0052_B1N1_co2_sp.gjf"
)
for f in "${FILES[@]}"; do
    base="${f%.gjf}"
    echo "Running $f..."
    g16 $INDIR/$f $OUTDIR/${base}.log
done
echo "Gaussian batch complete."
