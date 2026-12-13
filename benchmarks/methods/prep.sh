#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --job-name=tsbench-prep
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=slurm-%x-%j.out
set -eo pipefail
module load python/3.11.4
unset PYTHONPATH  # module exports its own site-packages, which shadows the venv
source ~/claude-jobs/envs/tsbench/bin/activate
python prep_refs.py refs refs.json
