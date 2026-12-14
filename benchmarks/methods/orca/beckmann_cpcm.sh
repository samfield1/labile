#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --job-name=ts-beckmann-cpcm
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --output=slurm-%j.out
# Concerted Beckmann TS of the O-chlorosulfinyl oxime in implicit CH2Cl2 (solvent is a placeholder,
# not taken from the paper). Starts from the GFN2 concerted guess; follows the N-O stretch; exact
# Hessian every 5 steps so the optimiser cannot drift along soft ion-pair modes.
set -eo pipefail
module load openmpi/4.1.6
module load orca/6.1.0
$(which orca) ts.inp > ts.out
grep -E "HURRAY|imaginary mode" ts.out | tail -3 || true
