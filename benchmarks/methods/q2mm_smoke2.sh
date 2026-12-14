#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --job-name=q2mm-smoke2
#SBATCH --time=00:15:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=slurm-%x-%j.out
set -eo pipefail
D=~/claude-jobs/tsbench/q2mm_smoke2; rm -rf $D; mkdir -p $D; cd $D
module load python/3.11.4; unset PYTHONPATH
~/claude-jobs/envs/tsbench/bin/python - <<'PY'
from rdkit import Chem
from rdkit.Chem import AllChem
m = Chem.AddHs(Chem.MolFromSmiles("C1CC=CCC1")); AllChem.EmbedMolecule(m, randomSeed=1); AllChem.MMFFOptimizeMolecule(m)
Chem.MolToMolFile(m, "cyclohexene.mol")
PY
module load schrodinger/2025-3
$SCHRODINGER/utilities/structconvert cyclohexene.mol cyclohexene.mae
$SCHRODINGER/run python3 ~/claude-jobs/tsbench/q2mm_fld.py $SCHRODINGER/macromodel-v14.9/data/mm3.fld ~/claude-jobs/tsbench/test_sub.fld mm3.fld
cp $SCHRODINGER/mmshare-v7.1/data/atom.typ atom.typ
$SCHRODINGER/run python3 ~/claude-jobs/q2mm/q2mm/calculate.py -d . -me cyclohexene.mae -mb cyclohexene.mae -p 2>&1 | grep -v -E "WARNING mmat|LMUTIL" | head -30
grep -i -E "error|Total Energy" cyclohexene.q2mm.log | head -3 || true
grep -n "labile smoke" cyclohexene.q2mm.mmo | head -3 || true
$SCHRODINGER/run python3 ~/claude-jobs/q2mm/q2mm/parameters.py -f mm3.fld -a 2>&1 | grep -v -E "WARNING mmat|LMUTIL" | head -8
