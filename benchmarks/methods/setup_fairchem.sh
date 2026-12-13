#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --job-name=fairchem-setup
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=slurm-%x-%j.out
# Separate venv: fairchem pins its own torch, which must not disturb the tsbench env.
set -eo pipefail
module load python/3.11.4
unset PYTHONPATH
module load xtb/6.6.1
V=~/claude-jobs/envs/fairchem
[ -d $V ] || python -m venv $V
source $V/bin/activate
pip install -q --upgrade pip
pip install -q --index-url https://download.pytorch.org/whl/cpu torch
pip install -q fairchem-core ase sella rdkit tblite scipy
python -c "import fairchem.core, torch, sella, tblite; print('fairchem', fairchem.core.__version__, 'torch', torch.__version__)"
