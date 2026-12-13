#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=slurm-%x-%j.out
set -eo pipefail
module load python/3.11.4
unset PYTHONPATH  # module exports its own site-packages, which shadows the venv
module load xtb/6.6.1
source ~/claude-jobs/envs/tsbench/bin/activate
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
[ -f refs.json ] || python prep_refs.py refs refs.json
python bench.py refs.json "$METHOD" "results_${METHOD}.jsonl" -j 16
