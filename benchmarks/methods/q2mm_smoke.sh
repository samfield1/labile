#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --job-name=q2mm-smoke
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=slurm-%x-%j.out
set -eo pipefail
module load schrodinger/2025-3
D=~/claude-jobs/tsbench/q2mm_smoke; rm -rf $D; mkdir -p $D; cd $D
cp ~/claude-jobs/q2mm/reactions/rh-hydrogenation-enamide.mae .
$SCHRODINGER/run python3 ~/claude-jobs/tsbench/q2mm_fld.py $SCHRODINGER/macromodel-v14.9/data/mm3.fld ~/claude-jobs/q2mm/forcefields/rh-hydrogenation-enamide.fld mm3.fld
cat $SCHRODINGER/mmshare-v7.1/data/atom.typ ~/claude-jobs/q2mm/forcefields/atom.typ > atom.typ  # 2025 base types + Q2MM custom metal types
# MM3* (TSFF) energy and bond lengths through MacroModel, driven by Q2MM
$SCHRODINGER/run python3 ~/claude-jobs/q2mm/q2mm/calculate.py -d . -me rh-hydrogenation-enamide.mae -mb rh-hydrogenation-enamide.mae -p 2>&1 | head -30
ls
