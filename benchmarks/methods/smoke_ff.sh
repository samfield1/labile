#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --job-name=tsff-smoke
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=slurm-%x-%j.out
set -eo pipefail
cd ~/claude-jobs/tsbench
echo "== Gaussian 16"
module load gaussian/16
export GAUSS_SCRDIR=$(mktemp -d)
printf '%%nprocshared=2\n#p HF/STO-3G freq\n\nwater\n\n0 1\nO 0.0 0.0 0.117\nH 0.0 0.757 -0.469\nH 0.0 -0.757 -0.469\n\n' > g16_smoke.gjf
g16 < g16_smoke.gjf > g16_smoke.log 2>&1 || true
grep -E "Normal termination|Error termination" g16_smoke.log | tail -1; grep -m1 "Frequencies --" g16_smoke.log || true
module load python/3.11.4; unset PYTHONPATH
source ~/claude-jobs/envs/tsbench/bin/activate
export LD_LIBRARY_PATH=$(dirname $(find $VIRTUAL_ENV -name "libmpi.so.12" | head -1)):$LD_LIBRARY_PATH
python smoke_ff.py
