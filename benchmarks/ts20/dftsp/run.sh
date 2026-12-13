#!/bin/bash
#SBATCH --account=grads
#SBATCH --partition=shared
#SBATCH --job-name=ts20-r2scan
#SBATCH --time=07:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --output=slurm-%j.out
# r2SCAN-3c single points (no geometry change) on paired ts20 TSs. LIST = file of input basenames.
set -o pipefail
module load openmpi/4.1.6
module load orca/6.1.0
ORCA=$(which orca)
for n in $(cat "$LIST"); do
  [ -f "out/$n.out" ] && grep -q "FINAL SINGLE POINT ENERGY" "out/$n.out" && continue
  d=work/$n; mkdir -p "$d" out
  cp "inp/$n.inp" "$d/"
  (cd "$d" && $ORCA "$n.inp" > "$n.out" 2>&1)
  cp "$d/$n.out" out/
  grep "FINAL SINGLE POINT ENERGY" "out/$n.out" | tail -1 | sed "s|^|$n |" >> energies.txt || echo "$n FAILED" >> energies.txt
  rm -rf "$d"/*.tmp "$d"/*.gbw
done
