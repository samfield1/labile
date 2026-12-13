#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --time=03:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=slurm-%x-%j.out
# PIPELINE, VARIANT, ONLY (optional, comma list of TS labels) come in via --export
set -eo pipefail
module load python/3.11.4
unset PYTHONPATH
module load xtb/6.6.1
source ~/claude-jobs/envs/tsbench/bin/activate
export PYTHONPATH=~/claude-jobs/tsbench/lobile_src
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p prep
python prepbench.py refs.json "$PIPELINE" "$VARIANT" "prep/${PIPELINE}_${VARIANT}${TAG}.jsonl" -j 16 ${ONLY:+--only "$ONLY"}
