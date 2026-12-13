#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --job-name=eval-da
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=slurm-%x-%j.out
set -eo pipefail
cd ~/claude-jobs/tsbench
module load python/3.11.4; unset PYTHONPATH
source ~/claude-jobs/envs/tsbench/bin/activate
export LD_LIBRARY_PATH=$(dirname $(find $VIRTUAL_ENV -name "libmpi.so.12" | head -1)):$LD_LIBRARY_PATH
export OMP_NUM_THREADS=1
python eval_da.py
