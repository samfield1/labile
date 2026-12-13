#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=slurm-%x-%j.out
# Gaussian 16 frequency job at a DFT TS geometry (Hessian for Q2MM): B3LYP-D3(BJ)/def2-SVP, gas.
set -eo pipefail
module load gaussian/16
export GAUSS_SCRDIR=$(mktemp -d)
cd ~/claude-jobs/tsbench/q2mm_ref
X=$NAME.xyz
{ printf '%%nprocshared=16\n%%mem=28GB\n%%chk=%s.chk\n#p B3LYP/def2SVP EmpiricalDispersion=GD3BJ freq=noraman int=ultrafine\n\n%s TS Hessian for Q2MM\n\n0 1\n' $NAME $NAME
  tail -n +3 $X | awk 'NF==4{printf "%s %.8f %.8f %.8f\n",$1,$2,$3,$4}'; printf '\n'; } > $NAME.gjf
g16 < $NAME.gjf > $NAME.log
formchk $NAME.chk $NAME.fchk
grep -E "Normal termination|Error termination" $NAME.log | tail -1
grep -m1 "Frequencies --" $NAME.log
