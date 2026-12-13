#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --job-name=tsbench-env
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=slurm-%j.out
set -eo pipefail
module load python/3.11.4
unset PYTHONPATH  # module exports its own site-packages, which shadows the venv
rm -rf ~/claude-jobs/envs/tsbench
python3 -m venv ~/claude-jobs/envs/tsbench
source ~/claude-jobs/envs/tsbench/bin/activate
python -m pip install -q --upgrade pip
python -m pip install -q torch --index-url https://download.pytorch.org/whl/cpu
python -m pip install -q ase sella tblite rdkit mace-torch torchani aimnet
python -c "import torch, ase, sella, tblite.interface, mace, torchani, aimnet; print('env ok', torch.__version__)"
# warm the model caches once so the parallel jobs don't race on downloads
python - <<'PY'
from mace.calculators import mace_off
mace_off(model="medium", device="cpu")
import torchani; torchani.models.ANI2x()
from aimnet.calculators import AIMNet2ASE; AIMNet2ASE("aimnet2")
print("models cached")
PY
