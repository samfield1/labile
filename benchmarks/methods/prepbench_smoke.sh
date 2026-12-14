#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --job-name=prep-smoke
#SBATCH --output=slurm-%x-%j.out
set -eo pipefail
module load python/3.11.4
unset PYTHONPATH
module load xtb/6.6.1
source ~/claude-jobs/envs/tsbench/bin/activate
export PYTHONPATH=~/claude-jobs/tsbench/labile_src
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p prep_smoke
ONLY=DA-butadiene-ethylene,DA-cp-acrolein-endo
for pv in "embed_sella auto" "embed_sella face" "qc_sella auto" "qc_sella face" "guided auto" "auto_ts auto" "perturb0.0 -" "perturb0.05 -" "perturb0.1 -" "perturb0.2 -"; do
  set -- $pv
  python prepbench.py refs.json $1 $2 prep_smoke/$1_$2.jsonl -j 2 --only $ONLY
done
