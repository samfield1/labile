#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --job-name=tsff-setup
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=slurm-%x-%j.out
set -eo pipefail
module load python/3.11.4
unset PYTHONPATH
source ~/claude-jobs/envs/tsbench/bin/activate
python -m pip install -q lammps openmm mpich 2>&1 | tail -3 || true
export LD_LIBRARY_PATH=$(python -c "import mpich, os; print(os.path.join(os.path.dirname(mpich.__file__), 'lib'))" 2>/dev/null):$VIRTUAL_ENV/lib:$LD_LIBRARY_PATH
find $VIRTUAL_ENV -name "libmpi.so.12*" | head -3
export LD_LIBRARY_PATH=$(dirname $(find $VIRTUAL_ENV -name "libmpi.so.12" | head -1)):$LD_LIBRARY_PATH
python - <<'PY'
import lammps
L = lammps.lammps(cmdargs=["-log", "none", "-screen", "none"])
print("lammps", L.version(), "REAXFF" in L.installed_packages, [p for p in L.installed_packages if "REAX" in p or "QEQ" in p])
import openmm; print("openmm", openmm.__version__)
PY
cd ~/claude-jobs && rm -rf q2mm && git clone -q https://github.com/q2mm/q2mm.git && cd q2mm && git log --oneline -1 && ls
